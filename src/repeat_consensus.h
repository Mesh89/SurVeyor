#ifndef SURVEYOR_REPEAT_CONSENSUS_H
#define SURVEYOR_REPEAT_CONSENSUS_H

// Evaluate repeat length proposals within one consensus window.
// Reads are grouped by normalized edits and compete before positional voting.
#include <algorithm>
#include <array>
#include <map>
#include <memory>
#include <set>
#include <tuple>
#include <vector>

#include "../libs/ssw_selected.h"
#include "sam_utils.h"
#include "var_utils.h"

namespace repeat_stack {

using std::string;
using std::vector;
using bases_t = vector<int8_t>;
constexpr int limit = 50;
constexpr int min_support = 3;
// Bound the search in exceptional depth or a dense cluster of alternatives.
constexpr int max_reads = 125;
constexpr int max_period = 12;
constexpr int min_repeat_span = 15;

struct edit_t {
    hts_pos_t begin, end; // zero-based, half open, no VCF padding base
    string inserted;
    bool operator<(const edit_t& o) const {
        return std::tie(begin, end, inserted) < std::tie(o.begin, o.end, o.inserted);
    }
};

struct locus_t {
    const char* ref;
    hts_pos_t length;
    int flank;
    const config_t& config;
};

// A low quality mismatch carries less information. Unknown bases have
// zero weight. SSW indexes its matrix by reference row and query column.
int8_t base(char b) {
    switch (b) {
    case 'A':
        return 0;
    case 'C':
        return 1;
    case 'G':
        return 2;
    case 'T':
        return 3;
    default:
        return 4;
    }
}

bases_t encode(const string& s) {
    bases_t b(s.size());
    std::transform(s.begin(), s.end(), b.begin(), base);
    return b;
}

struct profile_t {
    std::unique_ptr<s_profile, decltype(&init_destroy)> profile;
    explicit profile_t(const bases_t& query) : profile(nullptr, init_destroy) {
        static const auto matrix = [] {
            std::array<int8_t, 81> m{};
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) {
                    m[i * 9 + j] = i == j ? 2 : -5;
                    m[i * 9 + j + 5] = i == j ? 2 : -2;
                }
            return m;
        }();
        profile.reset(ssw_init_ref(query.data(), query.size(), matrix.data(), 9, 5, 1));
        if (!profile) throw std::bad_alloc();
    }
    int score(const bases_t& allele) const {
        auto a = ssw_align(profile.get(), allele.data(), allele.size(), 8, 2, 0, 0, 0, 0);
        if (!a) throw std::runtime_error("Failed to score an indel consensus");
        int s = a->score1;
        align_destroy(a);
        return s;
    }
};

struct read_t {
    hts_pos_t start, end, mate;
    int flags, clip;
    string name, seq;
    bases_t query;
    explicit read_t(bam1_t* r)
        : start(r->core.pos), end(bam_endpos(r)), mate(r->core.mpos), flags(r->core.flag),
          clip(get_left_clip_size(r) + get_right_clip_size(r)), name(bam_get_qname(r)), seq(get_sequence(r)), query(encode(seq)) {
        for (size_t i = 0; i < query.size(); ++i) {
            int q = bam_get_qual(r)[i];
            if (q < 6 || q == 255)
                query[i] = 4;
            else if (q < 20 && query[i] < 4)
                query[i] += 5;
        }
    }
};

struct vote_t {
    string name;
    hts_pos_t start, mate;
    int flags, score, margin;
    bases_t query;
};

struct candidate_t {
    edit_t edit;
    hts_pos_t left, right;
    vector<vote_t> votes;
    int unique_score = 0, total_score = 0;
    bool selected = false;
    candidate_t(edit_t e, hts_pos_t l, hts_pos_t r) : edit(std::move(e)), left(l), right(r) {}
};

string render(const char* ref, hts_pos_t lo, hts_pos_t hi, const edit_t& e) {
    return string(ref + lo, e.begin - lo) + e.inserted + string(ref + e.end, hi - e.end);
}

// All placements through the same repeat get a single key.
void nominate(const locus_t& locus, const string& seq, hts_pos_t x, int y, const uint32_t* cigar, int size, bool direct,
              std::map<edit_t, bool>& proposed) {
    for (int j = 0; j < size; ++j) {
        int op = bam_cigar_op(cigar[j]), n = bam_cigar_oplen(cigar[j]);
        bool ins = op == BAM_CINS;
        if ((ins || op == BAM_CDEL) && n >= locus.config.min_sv_size && n < limit && x > 0 && x + (ins ? 0 : n) <= locus.length &&
            y >= 2 && y + (ins ? n : 0) + 2 <= int(seq.size())) {
            string motif = ins ? seq.substr(y, n) : string(locus.ref + x, n);
            if (motif.find_first_not_of("ACGT") == string::npos) {
                hts_pos_t p = x;
                while (p > 0 && x - p <= locus.flank && locus.ref[p - 1] == motif.back()) {
                    --p;
                    std::rotate(motif.begin(), motif.end() - 1, motif.end());
                }
                if (p > 0 && x - p <= locus.flank && base(locus.ref[p - 1]) != 4) {
                    edit_t gap{p, p + (ins ? 0 : n), ins ? motif : ""};
                    proposed[gap] |= direct;
                }
            }
        }
        if (bam_cigar_type(op) & 1) y += n;
        if (bam_cigar_type(op) & 2) x += n;
    }
}

bool independent(const vector<vote_t>& votes, const vector<int>& margins) {
    std::map<std::pair<hts_pos_t, hts_pos_t>, int> starts;
    for (size_t i = 0; i < votes.size(); ++i) {
        if (margins[i] <= 0) continue;
        auto& score = starts[std::minmax(votes[i].start, votes[i].mate)];
        score = std::max(score, margins[i]);
    }
    if (starts.size() < min_support) return false;
    vector<int> ranked;
    for (auto& v : starts) ranked.push_back(v.second);
    std::partial_sort(ranked.begin(), ranked.begin() + min_support, ranked.end(), std::greater<int>());
    // Three independent positive votes must outweigh a single short affine gap.
    return ranked[0] + ranked[1] + ranked[2] >= 10;
}

// All lengths of a tandem run use the same window. Cache the scores for
// reference and adjacent run lengths once per read and window.
struct cached_query_t {
    profile_t profile;
    int maximum;
    std::map<bases_t, int> scores;
    explicit cached_query_t(const read_t& read)
        : profile(read.query), maximum(2 * int(read.query.size() - std::count(read.query.begin(), read.query.end(), 4))) {}
    int score(const bases_t& allele) {
        auto found = scores.find(allele);
        if (found != scores.end()) return found->second;
        int s = profile.score(allele);
        scores.emplace(allele, s);
        return s;
    }
};

struct window_t {
    hts_pos_t left = -1, right = -1;
    std::map<const read_t*, cached_query_t> profiles;
    void reset(hts_pos_t lo, hts_pos_t hi) {
        if (lo != left || hi != right) profiles.clear();
        left = lo;
        right = hi;
    }
    cached_query_t& for_read(const read_t* r) {
        auto it = profiles.find(r);
        if (it != profiles.end()) return it->second;
        return profiles.emplace(std::piecewise_construct, std::forward_as_tuple(r), std::forward_as_tuple(*r)).first->second;
    }
};

// Score one proposed gap at every read's own alignment. A supporting end must
// distinguish the length, not just span a motif shared by several lengths.
void assess(const locus_t& locus, const vector<read_t>& reads, const edit_t& gap, bool direct, window_t& cache,
            vector<candidate_t>& output) {
    // Extend the test window through every right-shifted representation.
    hts_pos_t p = gap.begin, end = gap.end, q = end;
    string unit = gap.inserted.empty() ? string(locus.ref + p, end - p) : gap.inserted;
    while (q < locus.length && q - p <= locus.flank && locus.ref[q] == unit[(q - end) % unit.size()]) ++q;
    if (q - p > locus.flank) return;
    hts_pos_t lo = std::max<hts_pos_t>(0, p - locus.flank), hi = std::min(locus.length, q + locus.flank);
    vector<const read_t*> pool;
    auto b = std::lower_bound(reads.begin(), reads.end(), lo - locus.flank, [](const read_t& r, hts_pos_t x) { return r.start < x; });
    for (; b != reads.end() && b->start < hi; ++b) {
        if (b->end + b->clip < p + 2 || b->start - b->clip > q - 2) continue;
        pool.push_back(&*b);
        if (pool.size() > max_reads) return;
    }
    if (pool.size() < min_support) return;

    size_t len = unit.size();
    unit.resize((unit + unit).find(unit, 1));
    int step = unit.size();
    vector<bases_t> rivals{encode(string(locus.ref + lo, hi - lo))};
    auto challenge = [&](const edit_t& e) { rivals.push_back(encode(render(locus.ref, lo, hi, e))); };
    if (!gap.inserted.empty()) {
        if (q > p || len > unit.size()) challenge({p, p, gap.inserted + unit});
        if (len > unit.size()) challenge({p, p, gap.inserted.substr(step)});
    } else {
        if (len > unit.size()) challenge({p, end - step, ""});
        if (end + step <= hi && unit.compare(0, step, locus.ref + end, step) == 0) challenge({p, end + step, ""});
    }

    auto alt = encode(render(locus.ref, lo, hi, gap));
    candidate_t candidate(gap, lo, hi);
    std::map<string, vote_t> by_name;
    cache.reset(lo, hi);
    int remaining = pool.size();
    for (const auto* v : pool) {
        if (int(by_name.size()) + remaining < min_support) return;
        --remaining;
        auto& query = cache.for_read(v);
        int best = query.score(rivals[0]);
        if (best == query.maximum) continue;
        int s = query.score(alt);
        if (s <= best) continue;
        for (size_t idx = 1; idx < rivals.size(); ++idx) {
            best = std::max(best, query.score(rivals[idx]));
            if (s <= best) break;
        }
        if (s <= best) continue;
        auto it = by_name.find(v->name);
        if (it == by_name.end() || s - best > it->second.margin)
            by_name[v->name] = {v->name, v->start, v->mate, v->flags, s, s - best, v->query};
    }
    if (by_name.size() < min_support) return;
    vector<int> margins;
    for (auto& t : by_name) {
        candidate.total_score += t.second.margin;
        margins.push_back(t.second.margin);
        candidate.votes.push_back(std::move(t.second));
    }
    if (!independent(candidate.votes, margins)) return;
    // A long shift interval is evidence of repeat ambiguity. For isolated
    // short gaps require either CIGAR evidence or bidirectional support.
    if (q - end < 10) {
        if (!direct) {
            int strands = 0;
            for (const auto& v : candidate.votes) strands |= v.flags & BAM_FREVERSE ? 2 : 1;
            if (len < 4 || strands != 3) return;
        }
        std::sort(margins.rbegin(), margins.rend());
        // Outside long repeats, demand an average margin of three matches.
        if (margins[0] + margins[1] + margins[2] < 18) return;
    }
    output.push_back(std::move(candidate));
}

// When alignments break inside a long repeat the CIGAR may never contain
// the true gap. Test whole repeat units between the two unique sides.
void propose_runs(const locus_t& locus, const vector<read_t>& reads, hts_pos_t lo, hts_pos_t hi, std::map<edit_t, bool>& proposals) {
    auto ref = locus.ref;
    hts_pos_t next = std::max<hts_pos_t>(1, lo);
    for (auto& r : reads) {
        if (!r.clip) continue;
        next = std::max(next, r.start - locus.flank);
        hts_pos_t stop = std::min({hi, r.end + locus.flank, locus.length - max_period});
        for (; next < stop; ++next) {
            hts_pos_t x = next;
            if (base(ref[x - 1]) == 4) continue;
            for (int u = 1; u <= max_period; ++u) {
                if (ref[x - 1] == ref[x + u - 1] || ref[x] != ref[x + u]) continue;
                hts_pos_t end = x + u;
                while (end < locus.length && end - x <= locus.flank && ref[end] == ref[end - u]) ++end;
                if (end - x < std::max(min_repeat_span, 2 * u) || end - x > locus.flank) continue;
                string unit(ref + x, u);
                if (unit.find_first_not_of("ACGT") != string::npos) continue;
                auto b = std::lower_bound(reads.begin(), reads.end(), x - 2 * locus.flank,
                                          [](const read_t& t, hts_pos_t p) { return t.start < p; });
                int n = 0, clipped = 0;
                for (; b != reads.end() && b->start < end + locus.flank && n <= max_reads; ++b) {
                    if (b->end + b->clip < x + 2 || b->start - b->clip > end - 2) continue;
                    ++n;
                    if (b->clip) ++clipped;
                }
                if (n < min_support || clipped < 2 || n > max_reads) break;
                if (u == 1) break; // Leave homopolymers to the existing paths.
                string run;
                for (int len = u; len < limit; len += u) {
                    run += unit;
                    if (len < locus.config.min_sv_size) continue;
                    proposals.emplace(edit_t{x, x, run}, false);
                    if (len <= end - x) proposals.emplace(edit_t{x, x + len, ""}, false);
                }
                break;
            }
        }
    }
}

struct competition_t {
    size_t other;
    vector<int> margins;
};

// Multiple nearby drafts may share the same three fragments. Rank first by
// evidence unique to a gap, then add a gap only if every retained neighbor
// still has three distinct fragments that strictly prefer its sequence.
void resolve(const char* ref, vector<candidate_t>& calls) {
    std::sort(calls.begin(), calls.end(), [](const candidate_t& a, const candidate_t& b) { return a.edit < b.edit; });
    vector<vector<competition_t>> competing(calls.size());
    vector<vector<size_t>> affected(calls.size());
    vector<size_t> order;
    for (size_t i = 0; i < calls.size(); ++i) {
        order.push_back(i);
        auto& c = calls[i];
        auto first =
            std::lower_bound(calls.begin(), calls.end(), c.left, [](const candidate_t& v, hts_pos_t p) { return v.edit.begin < p; });
        for (auto it = first; it != calls.end() && it->edit.begin < c.right; ++it) {
            if (&*it == &c || it->edit.end > c.right) continue;
            size_t j = it - calls.begin();
            auto rival = encode(render(ref, c.left, c.right, it->edit));
            competition_t clash{j, {}};
            for (auto& v : c.votes) clash.margins.push_back(v.score - profile_t(v.query).score(rival));
            competing[i].push_back(std::move(clash));
            affected[j].push_back(i);
        }
    }
    auto margins = [&](size_t i, bool all) {
        vector<int> result;
        for (auto& v : calls[i].votes) result.push_back(v.margin);
        for (const auto& r : competing[i])
            if (all || calls[r.other].selected)
                for (size_t j = 0; j < result.size(); ++j) result[j] = std::min(result[j], r.margins[j]);
        return result;
    };
    for (size_t i : order)
        for (int x : margins(i, true)) calls[i].unique_score += std::max(x, 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return std::tie(calls[a].unique_score, calls[a].total_score) > std::tie(calls[b].unique_score, calls[b].total_score);
    });
    for (size_t i : order) {
        if (!independent(calls[i].votes, margins(i, false))) continue;
        calls[i].selected = true;
        for (size_t j : affected[i]) {
            if (calls[j].selected && !independent(calls[j].votes, margins(j, false))) {
                calls[i].selected = false;
                break;
            }
        }
    }
    for (size_t i : order)
        if (calls[i].selected) {
            auto m = margins(i, false);
            for (size_t j = 0; j < m.size(); ++j) calls[i].votes[j].margin = m[j];
        }
}

} // namespace repeat_stack

#endif
