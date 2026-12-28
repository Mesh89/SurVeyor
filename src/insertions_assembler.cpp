#include <cstdlib>
#include <iostream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <set>
#include <map>
#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <deque>
#include <exception>
#include <functional>
#include <memory>
#include <sstream>
#include <tuple>
#include <fcntl.h>
#include <unistd.h>

#include <htslib/sam.h>
#include <htslib/kseq.h>
#include <vector>

#include "../libs/cptl_stl.h"
#include "../libs/ssw_selected.h"
#include "../libs/IntervalTree.h"
#include "dc_remapper.h"
#include "diploid_insertions.h"
#include "htslib/vcf.h"
#include "sam_utils.h"
#include "clustering_utils.h"
#include "remapping.h"
#include "de_novo_assembly.h"
#include "reference_guided_assembly.h"
#include "vcf_utils.h"
#include "clip_mate_pairs.h"

void fetch_semi_mapped_mates(std::shared_ptr<insertion_cluster_t> cluster, open_samFile_t* reader, const std::string& contig_name);

config_t config;
stats_t stats;
hp_tail_quality_model_t hp_tail_quality_model;
std::string workdir;
std::mutex mtx;
ctpl::thread_pool* spec_thread_pool = nullptr;

contig_map_t contig_map;
chr_seqs_map_t contigs;

std::ofstream assembly_failed_no_seq, assembly_failed_cycle_writer, assembly_failed_too_many_reads_writer;

struct assembly_result_t {
    std::shared_ptr<sv_t> insertion;
    bool clip_supported;
    std::tuple<int, int, size_t, size_t> processing_order;
};

std::vector<assembly_result_t> insertions;

const double BASE_ACCEPTANCE_THRESHOLD = 0.95;

enum class cluster_pair_group { real, clip_only, clip_mate };

struct pair_eval_t {
    bool success = false;
    cluster_pair_group group = cluster_pair_group::real;
    std::vector<std::shared_ptr<sv_t>> found, extra;
    std::ostringstream failed_no_seq, failed_cycle, failed_too_many_reads;
};

bool incomplete_insertion(const std::shared_ptr<sv_t>& insertion) {
    return insertion->incomplete_ins_seq();
}

void commit_pair_eval(pair_eval_t& eval, int contig_id, int component_id, size_t pair_index) {
    bool clip_mate = eval.group == cluster_pair_group::clip_mate;
    // A clip-mate pair only uses up its clusters if it assembled a complete insertion.
    if (clip_mate) eval.found.erase(std::remove_if(eval.found.begin(), eval.found.end(), incomplete_insertion), eval.found.end());
    for (auto& insertion : eval.extra) {
        if (clip_mate && incomplete_insertion(insertion)) continue;
        append_distinct_insertion_candidate(eval.found, insertion, contigs.get_seq(insertion->chr));
    }
    if (clip_mate) eval.success = !eval.found.empty();
    {
        std::lock_guard<std::mutex> lock(mtx);
        for (size_t result_index = 0; result_index < eval.found.size(); result_index++) {
            insertions.push_back({eval.found[result_index], eval.group != cluster_pair_group::real, std::make_tuple(contig_id, component_id, pair_index, result_index)});
        }
    }
    {
        std::lock_guard<std::mutex> lock(failed_assembly_mtx);
        assembly_failed_no_seq << eval.failed_no_seq.str();
        assembly_failed_cycle_writer << eval.failed_cycle.str();
        assembly_failed_too_many_reads_writer << eval.failed_too_many_reads.str();
    }
}

struct cc_v_distance_t {
    std::shared_ptr<insertion_cluster_t> c1, c2;
    int distance;

    cc_v_distance_t(std::shared_ptr<insertion_cluster_t> c1, std::shared_ptr<insertion_cluster_t> c2, int distance) : c1(c1), c2(c2), distance(distance) {}

    cluster_pair_group group() const {
        if (c1->clip_mate || c2->clip_mate) return cluster_pair_group::clip_mate;
        if (c1->clip_only || c2->clip_only) return cluster_pair_group::clip_only;
        return cluster_pair_group::real;
    }
};
bool compare_cluster_pairs(const cc_v_distance_t& ccd1, const cc_v_distance_t& ccd2) {
    // Give real pairs first use of their clusters, followed by clip-only and clip-mate pairs.
    if (ccd1.group() != ccd2.group()) return ccd1.group() < ccd2.group();
    return ccd1.distance > ccd2.distance;
}

const int JUNCTION_SPAN = 20;

// A complete de novo insertion is reported only where the reads of its assembly and the reference confirm its junction.
// - Spanned: at every position of the inserted sequence, breakpoints included, some read should agree with the junction for
//   JUNCTION_SPAN bases on both sides (mismatches at low-quality read bases are ignored). A join made through a short
//   overlap between unrelated reads has no such read. The junction is cut at the position with the least agreement
//   (weak_pos) if at least MIN_CONTRADICTING reads leave it within 20 bp of that position: they match the junction up to
//   there and then disagree at 3 or more high-quality bases among the next 20. A thinly covered position is not cut.
// - Anchored: both reference anchors need an alignment score of MIN_ANCHOR_SCORE. A contig that stops inside a long
//   insertion can have its end aligned to the reference as if it were the flank.
struct junction_confirmation_t {
    int weak_pos = -1;
    bool located = false;
    int min_margin = 0;
    bool left_anchored = true, right_anchored = true;
    bool confirmed() const { return weak_pos < 0 && left_anchored && right_anchored; }
    // Clipped reads can end inside a long insertion and leave a short-overlap join unchallenged.
    bool spanned() const { return located && min_margin >= JUNCTION_SPAN && left_anchored && right_anchored; }
};

junction_confirmation_t confirm_complete_junction(const std::string& junction, std::shared_ptr<sv_t> ins, const std::vector<assembly_read_t>& reads) {
    const int MIN_CONTRADICTING = 2, MIN_ANCHOR_SCORE = 50, MIN_OVERLAP = 30, MIN_QUAL = 20;
    junction_confirmation_t result;
    size_t ins_pos = junction.find(ins->ins_seq);
    if (ins_pos == std::string::npos) return result;
    int ins_begin = ins_pos, ins_end = ins_begin+ins->ins_seq.length(), junction_len = junction.length();

    std::vector<int> margin(junction_len+1, 0), agreeing_before; // per boundary between junction bases, best over the reads
    std::vector<std::pair<int, int> > divergences; // (junction position where a read leaves the junction, read index)
    for (int read_idx = 0; read_idx < reads.size(); read_idx++) {
        const assembly_read_t& read = reads[read_idx];
        int read_len = read.seq.length();
        if (read_len < MIN_OVERLAP) continue;

        // Best gapless local placement: the read leaves the junction at an end of it if it disagrees there.
        ungapped_aln_t local = best_ungapped_aln(read.seq.c_str(), read_len, junction.c_str(), junction_len, read_len-MIN_OVERLAP, 1, -4, read_len);
        if (local.score >= MIN_OVERLAP) {
            int offset = local.ref_begin-local.query_begin, disagreeing = 0;
            for (int i = local.query_end; i < read_len && i < local.query_end+20 && offset+i < junction_len; i++) {
                if (read.seq[i] != junction[offset+i] && read.quals[i] >= MIN_QUAL) disagreeing++;
            }
            if (disagreeing >= 3) divergences.push_back({local.ref_end, read_idx});
            disagreeing = 0;
            for (int i = local.query_begin-1; i >= 0 && i >= local.query_begin-20 && offset+i >= 0; i--) {
                if (read.seq[i] != junction[offset+i] && read.quals[i] >= MIN_QUAL) disagreeing++;
            }
            if (disagreeing >= 3) divergences.push_back({local.ref_begin, read_idx});
        }

        // Placement of the whole read: at each boundary it covers, the bases agreeing right before it and from it onwards.
        ungapped_aln_t aln = best_ungapped_aln(read.seq.c_str(), read_len, junction.c_str(), junction_len, read_len-MIN_OVERLAP);
        int len = aln.query_end-aln.query_begin;
        if (len < MIN_OVERLAP || aln.mismatches*10 > len) continue;
        auto disagrees = [&](int i) { return read.seq[aln.query_begin+i] != junction[aln.ref_begin+i] && read.quals[aln.query_begin+i] >= MIN_QUAL; };
        agreeing_before.assign(len+1, 0);
        for (int i = 0, run = 0; i < len; i++) {
            run = disagrees(i) ? 0 : run+1;
            agreeing_before[i+1] = run;
        }
        for (int i = len, run = 0; i >= 0; i--) {
            if (i < len) run = disagrees(i) ? 0 : run+1;
            margin[aln.ref_begin+i] = std::max(margin[aln.ref_begin+i], std::min(agreeing_before[i], run));
        }
    }
    int weakest = ins_begin;
    for (int pos = ins_begin; pos <= ins_end; pos++) {
        if (margin[pos] < margin[weakest]) weakest = pos;
    }
    result.located = true;
    result.min_margin = margin[weakest];
    if (result.min_margin < JUNCTION_SPAN) {
        std::set<int> contradicting;
        for (const auto& divergence : divergences) {
            if (std::abs(divergence.first-weakest) <= 20) contradicting.insert(divergence.second);
        }
        if (contradicting.size() >= MIN_CONTRADICTING) result.weak_pos = weakest;
    }

    if (!ins->left_anchor_aln || ins->left_anchor_aln->best_score < MIN_ANCHOR_SCORE) result.left_anchored = false;
    if (!ins->right_anchor_aln || ins->right_anchor_aln->best_score < MIN_ANCHOR_SCORE) result.right_anchored = false;
    return result;
}

// A complete insertion that is not confirmed is replaced by an incomplete one made of the confirmed parts: the two sides of
// the weak position, or the junction with another contig for the side that is not anchored. Of several, the one with the
// highest sum of anchor scores is taken, and junction is set to it. If there is none, the insertion is kept.
std::shared_ptr<sv_t> confirmed_de_novo_insertion(std::string& contig_name, std::shared_ptr<sv_t> ins, std::string& junction, const std::vector<std::string>& selected_contigs,
                   const std::vector<assembly_read_t>& assembly_reads, std::shared_ptr<insertion_cluster_t> r_cluster, std::shared_ptr<insertion_cluster_t> l_cluster,
                   std::unordered_map<std::string, std::string>& mateseqs, std::unordered_map<std::string, std::string>& matequals,
                   StripedSmithWaterman::Aligner& aligner_to_base, stats_t& stats) {
    if (ins == NULL || ins->incomplete_ins_seq()) return ins;
    junction_confirmation_t confirmation = confirm_complete_junction(junction, ins, assembly_reads);
    if (confirmation.confirmed()) return ins;

    std::vector<std::string> candidates;
    if (confirmation.weak_pos >= 0) {
        candidates.push_back(junction.substr(0, confirmation.weak_pos) + "-" + junction.substr(confirmation.weak_pos));
    } else {
        for (const std::string& other : selected_contigs) {
            if (other.empty() || other == junction) continue;
            if (!confirmation.right_anchored) candidates.push_back(junction + "-" + other);
            if (!confirmation.left_anchored) candidates.push_back(other + "-" + junction);
        }
    }
    std::shared_ptr<sv_t> best = NULL;
    std::string best_junction;
    int best_score = -1;
    for (const std::string& candidate : candidates) {
        std::shared_ptr<sv_t> incomplete = detect_de_novo_insertion_from_junction(contig_name, contigs, candidate, r_cluster, l_cluster, mateseqs, matequals, aligner_to_base, config, stats);
        if (incomplete == NULL || !incomplete->incomplete_ins_seq()) continue;
        int score = (incomplete->left_anchor_aln ? incomplete->left_anchor_aln->best_score : 0) + (incomplete->right_anchor_aln ? incomplete->right_anchor_aln->best_score : 0);
        if (score > best_score) {
            best = incomplete;
            best_junction = candidate;
            best_score = score;
        }
    }
    if (best == NULL) return ins;
    junction = best_junction;
    return best;
}

struct junction_support_t {
    hts_pos_t start;
    std::string ins_seq;
    int pref, anti, pref_clean, anti_clean;
};

bool has_assembly_anchors(const std::shared_ptr<sv_t>& ins) {
    for (const auto& anchor : {ins->left_anchor_aln, ins->right_anchor_aln}) {
        if (!anchor || anchor->best_score < 50 || anchor->seq_len < 50 || anchor->end-anchor->start+1 < 50) return false;
    }
    return true;
}

// Only a rejected overlapping pair can nominate a replacement. The next
// contig must supply a complementary junction, without forcing either end
// off the reference. Keep the original cluster ownership unchanged.
std::shared_ptr<sv_t> complementary_insertion(std::string& name, const std::vector<std::string>& paths,
        const std::shared_ptr<insertion_cluster_t>& rc, const std::shared_ptr<insertion_cluster_t>& lc,
        std::unordered_map<std::string, std::string>& mateseqs, std::unordered_map<std::string, std::string>& matequals,
        StripedSmithWaterman::Aligner& aligner, stats_t& stats) {
    if (paths.size() < 3 || rc->clip_only || lc->clip_only || rc->clip_mate || lc->clip_mate ||
        (!rc->clip_consensus && !lc->clip_consensus)) return nullptr;
    char* ref = contigs.get_seq(name);
    int length = contigs.get_len(name);
    StripedSmithWaterman::Filter filter;
    for (int k = 0; k < 2; ++k) {
        const auto& a = paths[k];
        const auto& b = paths[2];
        int extend = 2*(a.size()+b.size());
        int lo = std::max(0, int(std::min(rc->end, lc->start))-extend);
        int hi = std::min(length-1, int(std::max(rc->end, lc->start))+extend);
        if (lo >= hi || hi-lo > 100000) continue;
        StripedSmithWaterman::Alignment first, third;
        if (!aligner.Align(a.c_str(), ref+lo, hi-lo, filter, &first, 0) ||
            !aligner.Align(b.c_str(), ref+lo, hi-lo, filter, &third, 0)) continue;
        auto faces_right = [&](StripedSmithWaterman::Alignment& aln) {
            return is_right_clipped(aln, config.min_clip_len) && !is_left_clipped(aln, config.min_clip_len);
        };
        auto faces_left = [&](StripedSmithWaterman::Alignment& aln) {
            return is_left_clipped(aln, config.min_clip_len) && !is_right_clipped(aln, config.min_clip_len);
        };
        bool forward = faces_right(first) && faces_left(third);
        if (!forward && !(faces_right(third) && faces_left(first))) continue;
        const auto& left = forward ? a : b;
        const auto& right = forward ? b : a;
        int left_cut = lo + (forward ? first : third).ref_end + 1;
        int right_cut = lo + (forward ? third : first).ref_begin;
        // Microhomology permits several cuts. Require independent clip
        // evidence within the interval supported by both placements.
        auto supported = [&](const std::shared_ptr<consensus_t>& clip) {
            return clip && right_cut <= clip->breakpoint && clip->breakpoint <= left_cut;
        };
        if (!supported(rc->clip_consensus) && !supported(lc->clip_consensus)) continue;
        std::string junction = left + "-" + right;
        auto svs = detect_svs_from_junction(name, ref, junction, std::string(junction.size(), 'I'),
            lo, hi, lo, hi, aligner, 0, 0, stats, config, junction_remap_mode_t::assembly);
        if (svs.empty()) continue;
        auto ins = svs.front();
        if (ins->svtype() != "INS" || !ins->incomplete_ins_seq() || ins->svsize() < config.min_assembled_ins_size ||
            ins->start != ins->end || ins->start+1 < right_cut || ins->start+1 > left_cut || !has_assembly_anchors(ins) ||
            copies_opposite_reference_flank(*ins, left, right, ref, length)) continue;
        auto result = finalize_de_novo_insertion_from_junction(ins, junction, rc, lc, mateseqs, matequals, config);
        if (result) return result;
    }
    return nullptr;
}

// Insertions from assembled contigs that the primary does not use: a second allele, or the only complete allele.
// A contig is tried as assembled and after read correction. Its insertion is kept when both reference anchors are at least
// 50 bp, the reads of the assembly confirm its junction (confirm_complete_junction),
// clean reads cover the inserted sequence and 10 bp on each side at depth 2, and
// - with a complete primary: at least 2 clean reads align better to the contig than to the primary.
//   Without the cover, 3 such reads are needed and they must be at least 40% of the reads that align better to it;
// - without one: at least 2 clean reads span each breakpoint by 15 bp and at least a third of the aligned reads are clean.
//   Two contigs with an exact overlap are then also tried as one, since the insertion may be split between them.
// In fragmented assemblies (more than 20 contigs, or more than 8 without a complete primary) the cover is not trusted:
// in tandem repeats, partial contigs of a single allele have it.
// The insertions go to extra, which is appended after the pair's other insertions, so that those never depend on them.
void add_de_novo_contig_insertions(std::string& contig_name, const std::string& primary_junction, bool complete_primary, const std::vector<std::string>& selected_contigs,
                   const std::vector<assembly_read_t>& assembly_reads,
                   std::shared_ptr<insertion_cluster_t> r_cluster, std::shared_ptr<insertion_cluster_t> l_cluster,
                   std::unordered_map<std::string, std::string>& mateseqs, std::unordered_map<std::string, std::string>& matequals,
                   StripedSmithWaterman::Aligner& aligner, StripedSmithWaterman::Aligner& aligner_to_base,
                   stats_t& stats, std::vector<std::shared_ptr<sv_t>>& extra, bool gated = false, std::vector<junction_support_t>* support = nullptr, bool strict_span = false) {
    auto canonical = [](const std::string& seq) { return !seq.empty() && std::all_of(seq.begin(), seq.end(), junction_canonical_base); };
    if (complete_primary && !canonical(primary_junction)) return;
    std::vector<std::string> junctions;
    for (const std::string& contig : selected_contigs) {
        if (canonical(contig)) junctions.push_back(contig);
    }
    int n_contigs = junctions.size();
    if (n_contigs == 0 || (!complete_primary && n_contigs > 8)) return;
    if (!complete_primary) {
        for (int i = 0; i < n_contigs; i++) {
            for (int j = 0; j < n_contigs; j++) {
                if (i == j) continue;
                const std::string& left = junctions[i];
                const std::string& right = junctions[j];
                int overlap = std::min(left.length(), right.length());
                for (; overlap >= 30; overlap--) {
                    if (left.compare(left.length()-overlap, overlap, right, 0, overlap) == 0) break;
                }
                if (overlap >= 30) junctions.push_back(left+right.substr(overlap));
            }
        }
    }

    std::vector<insertion_fragment_evidence_t> fragments = collect_insertion_read_evidence(r_cluster, l_cluster, mateseqs, matequals);
    StripedSmithWaterman::Filter score_filter(false, false, 0, 0);
    std::vector<std::pair<const insertion_read_evidence_t*, int>> reads; // With the score on the primary; -1 if none.
    for (const auto& fragment : fragments) {
        for (const auto& read : fragment.reads) {
            if (read.seq.length() < 50 || read.quals.size() != read.seq.length()) continue;
            StripedSmithWaterman::Alignment alignment;
            bool aligned = complete_primary && aligner.Align(read.seq.c_str(), primary_junction.c_str(), primary_junction.length(), score_filter, &alignment, 0);
            reads.push_back({&read, aligned ? int(alignment.sw_score) : -1});
        }
    }
    std::set<std::string> examined{primary_junction};
    // Returns whether the junction has a complete insertion with both anchors.
    auto add_junction = [&](const std::string& junction) {
        if (!examined.insert(junction).second) return false;
        std::shared_ptr<sv_t> candidate = detect_de_novo_insertion_from_junction(contig_name, contigs, junction, r_cluster, l_cluster, mateseqs, matequals, aligner_to_base, config, stats);
        if (candidate == NULL || candidate->incomplete_ins_seq() || candidate->svlen() < 50) return false;
        if (!has_assembly_anchors(candidate)) return false;
        junction_confirmation_t confirmation = confirm_complete_junction(junction, candidate, assembly_reads);
        if (!confirmation.confirmed() || (strict_span && !confirmation.spanned())) return false;
        size_t ins_pos = junction.find(candidate->ins_seq);
        bool located = ins_pos != std::string::npos;
        int ins_begin = located ? ins_pos : 0, ins_end = ins_begin+candidate->ins_seq.length();
        int aligned = 0, clean = 0, preferring = 0, preferring_clean = 0, anti = 0, anti_clean = 0, left_spanning = 0, right_spanning = 0;
        std::vector<int> depth_changes(junction.length()+1, 0);
        for (const auto& read : reads) {
            junction_read_alignment_t alignment;
            if (!align_insertion_junction_read(junction, *read.first, aligner, alignment)) continue;
            aligned++;
            bool prefers = read.second >= 0 && alignment.score > read.second;
            preferring += prefers;
            bool prefers_primary = read.second >= 0 && alignment.score < read.second;
            anti += prefers_primary;
            anti_clean += prefers_primary && alignment.clean;
            if (!alignment.clean) continue;
            clean++;
            preferring_clean += prefers;
            depth_changes[alignment.ref_begin]++;
            depth_changes[alignment.ref_end]--;
            if (alignment.ref_begin <= ins_begin-15 && alignment.ref_end >= ins_begin+15) left_spanning++;
            if (alignment.ref_begin <= ins_end-15 && alignment.ref_end >= ins_end+15) right_spanning++;
        }
        int cover_begin = std::max(0, ins_begin-10), cover_end = std::min(int(junction.length()), ins_end+10);
        bool covered = located;
        for (int pos = 0, depth = 0; pos < cover_end; pos++) {
            depth += depth_changes[pos];
            if (pos >= cover_begin && depth < 2) covered = false;
        }
        bool supported;
        if (complete_primary) supported = (covered && n_contigs <= 20 && preferring_clean >= 2) || (preferring_clean >= 3 && preferring_clean*5 >= preferring*2);
        else supported = covered && left_spanning >= 2 && right_spanning >= 2 && clean*3 >= aligned;
        // Gated callers offer extra contigs from graphs the pair does not otherwise use and need stronger read support.
        if (gated && (clean*2 < aligned || (complete_primary && preferring*2 < anti))) supported = false;
        if (supported) extra.push_back(candidate);
        if (support != nullptr) support->push_back({candidate->start, candidate->ins_seq, preferring, anti, preferring_clean, anti_clean});
        return true;
    };
    for (const std::string& junction : junctions) {
        if (!add_junction(junction) && !complete_primary) continue; // Without a primary, correct only promising contigs.
        for (const auto& alternative : reconstruct_polished_insertion_junctions(junction, fragments, aligner)) add_junction(alternative.seq);
    }
}

bool find_insertion_from_cluster_pair(std::shared_ptr<insertion_cluster_t> r_cluster, std::shared_ptr<insertion_cluster_t> l_cluster,
                   int contig_id, bam_hdr_t* header, std::unordered_map<std::string, std::string>& mateseqs,
				   std::unordered_map<std::string, std::string>& matequals,
                   StripedSmithWaterman::Aligner& aligner, StripedSmithWaterman::Aligner& permissive_aligner,
                   StripedSmithWaterman::Aligner& aligner_to_base, StripedSmithWaterman::Aligner& harsh_aligner,
                   stats_t& stats, std::vector<std::shared_ptr<sv_t>>& found, std::vector<std::shared_ptr<sv_t>>& extra,
                   std::ostream& failed_no_seq, std::ostream& failed_cycle, std::ostream& failed_too_many_reads, open_samFile_t* flank_bam) {

	const int TOO_MANY_READS = stats.get_max_depth(contig_map.get_name(contig_id)) * stats.max_is / stats.read_len;
	if (count_assembly_reads(r_cluster, l_cluster) > TOO_MANY_READS) return false;

    std::string contig_name = contig_map.get_name(contig_id);
    fetch_semi_mapped_mates(r_cluster, flank_bam, contig_name);
    fetch_semi_mapped_mates(l_cluster, flank_bam, contig_name);

    std::vector<region_t> regions;

    /* == Find candidate regions for remapping == */
    std::vector<std::shared_ptr<bam1_t>> full_cluster;
    full_cluster.insert(full_cluster.end(), l_cluster->cluster->reads.begin(), l_cluster->cluster->reads.end());
    full_cluster.insert(full_cluster.end(), r_cluster->cluster->reads.begin(), r_cluster->cluster->reads.end());
    std::sort(full_cluster.begin(), full_cluster.end(), [] (std::shared_ptr<bam1_t> r1, std::shared_ptr<bam1_t> r2) {
        if (r1->core.mtid != r2->core.mtid) return r1->core.mtid < r2->core.mtid;
        else return r1->core.mpos < r2->core.mpos;
    });

    std::vector<std::shared_ptr<bam1_t>> subcluster;
    for (std::shared_ptr<bam1_t> r : full_cluster) {
        if (!subcluster.empty() && (subcluster[0]->core.mtid != r->core.mtid ||
                r->core.mpos-subcluster[0]->core.mpos > stats.max_is)) {
            std::string m_contig_name = header->target_name[subcluster[0]->core.mtid];
            regions.push_back(get_candidate_region(subcluster, m_contig_name, contig_map.get_id(m_contig_name), contigs.get_len(m_contig_name), stats.max_is, config.max_trans_size));
            subcluster.clear();
        }
        if (!is_mate_unmapped(r.get())) subcluster.push_back(r);
    }
    if (!subcluster.empty()) {
        std::string m_contig_name = header->target_name[subcluster[0]->core.mtid];
        regions.push_back(get_candidate_region(subcluster, m_contig_name, contig_map.get_id(m_contig_name), contigs.get_len(m_contig_name), stats.max_is, config.max_trans_size));
    }

    bool clip_only_pair = r_cluster->clip_only || l_cluster->clip_only;
    std::string primary_junction_seq;
    std::vector<std::string> selected_contigs;
    std::vector<assembly_read_t> assembly_reads;
    bool rejected_overlap = false;
    auto try_complementary_insertion = [&]() {
        if (!rejected_overlap || !extra.empty() || !found.empty()) return;
        auto ins = complementary_insertion(contig_name, selected_contigs, r_cluster, l_cluster, mateseqs, matequals, aligner_to_base, stats);
        if (ins) extra.push_back(ins);
    };
    auto add_alternatives = [&](const std::string& primary_junction, const std::vector<hts_pair_pos_t>* intervals, std::vector<std::shared_ptr<sv_t>>& out) {
        std::vector<insertion_fragment_evidence_t> fragments = collect_insertion_read_evidence(r_cluster, l_cluster, mateseqs, matequals);
        std::vector<reconstructed_insertion_junction_t> alternatives = reconstruct_polished_insertion_junctions(primary_junction, fragments, aligner, intervals ? *intervals : std::vector<hts_pair_pos_t>{});
        for (auto& alternative : alternatives) {
            std::shared_ptr<sv_t> candidate;
            if (intervals) {
                remap_side_t alt_ro_remap_side, alt_lo_remap_side;
                remap_reference_guided_junction(alternative.seq, r_cluster, l_cluster, alt_ro_remap_side, alt_lo_remap_side, mateseqs, matequals, aligner, harsh_aligner, config, stats);
                candidate = detect_reference_guided_insertion_from_junction(contig_name, contigs.get_seq(contig_name), contigs.get_len(contig_name), alternative.seq, r_cluster, l_cluster, alt_ro_remap_side, alt_lo_remap_side, alternative.assembled_contig_intervals, aligner, stats, config);
            } else {
                candidate = detect_de_novo_insertion_from_junction(contig_name, contigs, alternative.seq, r_cluster, l_cluster, mateseqs, matequals, aligner_to_base, config, stats);
            }
            if (candidate != NULL && alternative.tail && candidate->incomplete_ins_seq()) candidate = NULL;
            if (candidate != NULL && clip_only_pair && (candidate->incomplete_ins_seq() || !has_assembly_anchors(candidate) ||
                !confirm_complete_junction(alternative.seq, candidate, assembly_reads).spanned())) continue;
            if (candidate != NULL) append_distinct_insertion_candidate(out, candidate, contigs.get_seq(contig_name));
        }
    };
    // Clip-only pairs have stable reads on one side. Assemble them de novo and require complete insertions with
    // both anchors at least 50 bp long and a read spanning every inserted position.
    if (regions.empty() || clip_only_pair) {
		std::shared_ptr<sv_t> ins = detect_de_novo_insertion(contig_name, contigs, r_cluster, l_cluster, mateseqs, matequals, failed_no_seq, failed_cycle, failed_too_many_reads,
				aligner_to_base, harsh_aligner, config, stats, hp_tail_quality_model, flank_bam, primary_junction_seq, selected_contigs, assembly_reads, &rejected_overlap);
		ins = confirmed_de_novo_insertion(contig_name, ins, primary_junction_seq, selected_contigs, assembly_reads, r_cluster, l_cluster, mateseqs, matequals, aligner_to_base, stats);
		if (clip_only_pair && (ins == NULL || ins->incomplete_ins_seq() || !has_assembly_anchors(ins) ||
				!confirm_complete_junction(primary_junction_seq, ins, assembly_reads).spanned())) {
			ins = NULL;
			primary_junction_seq.clear();
		}
		add_de_novo_contig_insertions(contig_name, primary_junction_seq, ins != NULL && !ins->incomplete_ins_seq(), selected_contigs, assembly_reads, r_cluster, l_cluster, mateseqs, matequals, aligner, aligner_to_base, stats, extra, false, nullptr, clip_only_pair);
                
        if (ins != NULL) {
            found.push_back(ins);
            add_alternatives(primary_junction_seq, nullptr, found);
            return true;
		}
        try_complementary_insertion();
		return false;
    }

    /* == Find best candidate region == */
    auto best_and_base_region = compute_best_and_base_regions(contig_id, r_cluster, l_cluster, regions, mateseqs, contigs, 
        contig_map, aligner, permissive_aligner, aligner_to_base, config, stats);
    region_t best_region = best_and_base_region.first;
    region_t base_region = best_and_base_region.second;

    remap_side_t ro_remap_side, lo_remap_side;
    char* contig_seq = contigs.get_seq(contig_map.get_name(best_region.contig_id));
    bool is_rc;
    compute_score(best_region, contig_seq, r_cluster, l_cluster, mateseqs, &ro_remap_side, &lo_remap_side,
                  aligner, permissive_aligner, is_rc, config, stats);

    // build corrected consensus sequence and realign reads to it
    std::vector<hts_pair_pos_t> assembled_contig_intervals;
    std::vector<std::string> rga_dropped_contigs;
    std::string corrected_consensus_sequence = generate_consensus_sequences(contig_name, contigs, contig_map, r_cluster, l_cluster, ro_remap_side, lo_remap_side,
					best_region, is_rc, assembled_contig_intervals, mateseqs, matequals, aligner, harsh_aligner, config, stats, hp_tail_quality_model, &rga_dropped_contigs, flank_bam);

    /* == Try assembly == */
	int rc_accepted_reads = 0, lc_accepted_reads = 0;
	for (int i = 0; i < r_cluster->cluster->reads.size(); i++) {
        rc_accepted_reads += ro_remap_side.read_remap_infos[i].accepted;
    }
    for (int i = 0; i < l_cluster->cluster->reads.size(); i++) {
        lc_accepted_reads += lo_remap_side.read_remap_infos[i].accepted;
    }
	int tot_reads = r_cluster->cluster->reads.size() + l_cluster->cluster->reads.size();
	bool rga_route = rc_accepted_reads > 0 && lc_accepted_reads > 0 && double(rc_accepted_reads+lc_accepted_reads)/tot_reads >= 0.5;
	if (!rga_route) {
		std::shared_ptr<sv_t> ins = detect_de_novo_insertion(contig_name, contigs, r_cluster, l_cluster, mateseqs, matequals, failed_no_seq, failed_cycle, failed_too_many_reads,
				aligner_to_base, harsh_aligner, config, stats, hp_tail_quality_model, flank_bam, primary_junction_seq, selected_contigs, assembly_reads, &rejected_overlap);
		ins = confirmed_de_novo_insertion(contig_name, ins, primary_junction_seq, selected_contigs, assembly_reads, r_cluster, l_cluster, mateseqs, matequals, aligner_to_base, stats);
		add_de_novo_contig_insertions(contig_name, primary_junction_seq, ins != NULL && !ins->incomplete_ins_seq(), selected_contigs, assembly_reads, r_cluster, l_cluster, mateseqs, matequals, aligner, aligner_to_base, stats, extra);

		if (ins != NULL) {
            found.push_back(ins);
			add_alternatives(primary_junction_seq, nullptr, found);
			return true;
		}
	}

    bool success = false;
    std::shared_ptr<insertion_t> insertion = NULL;
    if (!corrected_consensus_sequence.empty()) {
        insertion = detect_reference_guided_assembly_insertion(contig_name, contigs.get_seq(contig_name), contigs.get_len(contig_name),
            corrected_consensus_sequence, r_cluster, l_cluster, ro_remap_side, lo_remap_side, best_region, is_rc, assembled_contig_intervals, aligner, stats, config);
        if (insertion != NULL) {
            found.push_back(insertion);
            add_alternatives(corrected_consensus_sequence, &assembled_contig_intervals, found);
            success = true;
        }
        // Contigs the reference-guided assembly built but did not keep (it keeps one contig per stretch of the template, so the
        // second allele of a two-allele site is dropped) are offered as gated extra insertions, judged against the
        // reference-guided junction when it gives a complete ACGT insertion. Their junctions are confirmed by the pair's reads.
        if (!rga_dropped_contigs.empty()) {
            bool rga_complete = insertion != NULL && !insertion->incomplete_ins_seq() &&
                std::all_of(corrected_consensus_sequence.begin(), corrected_consensus_sequence.end(), junction_canonical_base);
            std::vector<assembly_read_t> rga_reads;
            for (const auto& fragment : collect_insertion_read_evidence(r_cluster, l_cluster, mateseqs, matequals)) {
                for (const auto& read : fragment.reads) {
                    if (read.quals.size() == read.seq.length()) rga_reads.push_back({read.seq, read.quals});
                }
            }
            add_de_novo_contig_insertions(contig_name, rga_complete ? corrected_consensus_sequence : std::string(), rga_complete, rga_dropped_contigs, rga_reads,
                r_cluster, l_cluster, mateseqs, matequals, aligner, aligner_to_base, stats, extra, true);
        }
    }
    if (rga_route) {
        // The de novo graph can recover a second allele or sequence that differs from the template copy.
        // The extra insertion gate keeps unsupported contigs out.
        std::string dn_junction;
        std::vector<std::string> dn_contigs;
        std::vector<assembly_read_t> dn_reads;
        std::shared_ptr<sv_t> dn_ins = detect_de_novo_insertion(contig_name, contigs, r_cluster, l_cluster, mateseqs, matequals, failed_no_seq, failed_cycle, failed_too_many_reads,
            aligner_to_base, harsh_aligner, config, stats, hp_tail_quality_model, flank_bam, dn_junction, dn_contigs, dn_reads);
        dn_ins = confirmed_de_novo_insertion(contig_name, dn_ins, dn_junction, dn_contigs, dn_reads, r_cluster, l_cluster, mateseqs, matequals, aligner_to_base, stats);
        bool dn_complete = dn_ins != NULL && !dn_ins->incomplete_ins_seq();
        bool rga_ins_complete = insertion != NULL && !insertion->incomplete_ins_seq();
        bool rga_complete = rga_ins_complete &&
            std::all_of(corrected_consensus_sequence.begin(), corrected_consensus_sequence.end(), junction_canonical_base);

        std::vector<std::shared_ptr<sv_t>> d_found, d_extra;
        auto build_de_novo_records = [&]() {
            if (!d_found.empty()) return;
            add_de_novo_contig_insertions(contig_name, dn_junction, true, dn_contigs, dn_reads, r_cluster, l_cluster, mateseqs, matequals, aligner, aligner_to_base, stats, d_extra);
            d_found.push_back(dn_ins);
            add_alternatives(dn_junction, nullptr, d_found);
        };
        auto replace_with_de_novo = [&]() {
            build_de_novo_records();
            found = d_found;
            extra = d_extra;
            return true;
        };

        // Prefer a read-confirmed de novo insertion when the reference-guided assembly gives no complete insertion.
        if (dn_complete && !rga_ins_complete) return replace_with_de_novo();
        add_de_novo_contig_insertions(contig_name, rga_complete ? corrected_consensus_sequence : std::string(), rga_complete, dn_contigs, dn_reads,
            r_cluster, l_cluster, mateseqs, matequals, aligner, aligner_to_base, stats, extra, true);
    }
    if (!success) try_complementary_insertion();
    return success;
}

std::vector<std::shared_ptr<insertion_cluster_t> > cluster_reads(open_samFile_t* dc_file, int contig_id,
        const std::vector<std::shared_ptr<bam1_t>>& clip_mates = {}) {

	std::string contig_name = contig_map.get_name(contig_id);
    std::vector<std::shared_ptr<bam1_t>> reads;
    if (dc_file) {
        hts_itr_t* iter = sam_itr_querys(dc_file->idx, dc_file->header, contig_name.c_str());
        bam1_t* read = bam_init1();
        while (sam_itr_next(dc_file->file, iter, read) >= 0) reads.emplace_back(bam_dup1(read), bam_destroy1);
        sam_itr_destroy(iter);
        bam_destroy1(read);
    }
    reads.insert(reads.end(), clip_mates.begin(), clip_mates.end());
    std::unordered_set<bam1_t*> clip_mate_reads;
    for (const auto& read : clip_mates) clip_mate_reads.insert(read.get());

    std::vector<std::shared_ptr<cluster_t>> clusters;
    for (const auto& read : reads) {
        std::shared_ptr<cluster_t> cluster = std::make_shared<cluster_t>(read.get(), config.high_confidence_mapq);
        cluster->id = clusters.size();
        cluster->ra_start = cluster->la_start;
        cluster->ra_end = cluster->la_end;
        cluster->ra_rev = cluster->la_rev;

        clusters.push_back(cluster);
    }

    if (clusters.empty()) return std::vector<std::shared_ptr<insertion_cluster_t> >();

    // union-find data structure
    int n_reads = clusters.size();    
    int max_cluster_size = (stats.get_max_depth(contig_name) * stats.max_is)/stats.read_len;
    cluster_clusters(clusters, reads, stats.max_is, max_cluster_size, true);

    std::vector<std::shared_ptr<insertion_cluster_t> > read_clusters;
    for (int i = 0; i < n_reads; i++) {
        if (clusters[i] == NULL) continue;
        // Mixed clusters are discarded so the original stable clusters keep their reads.
        bool all_clip_mates = true;
        for (const auto& read : clusters[i]->reads) {
            if (!clip_mate_reads.count(read.get())) {
                all_clip_mates = false;
                break;
            }
        }
        if (!clip_mates.empty() && !all_clip_mates) continue;
        auto cluster = std::make_shared<insertion_cluster_t>(clusters[i]);
        cluster->clip_mate = !clip_mates.empty();
        read_clusters.push_back(cluster);
    }

    std::sort(read_clusters.begin(), read_clusters.end(), [](const std::shared_ptr<insertion_cluster_t> rc1, const std::shared_ptr<insertion_cluster_t> rc2) {
    	return rc1->cluster->count > rc2->cluster->count;
    });

    return read_clusters;
}

void attach_clip_consensuses(std::vector<std::shared_ptr<insertion_cluster_t>>& clusters, std::vector<std::shared_ptr<consensus_t>>& consensuses, const std::unordered_map<std::string, std::string>& mates) {
    std::sort(consensuses.begin(), consensuses.end(), [](const std::shared_ptr<consensus_t>& c1, const std::shared_ptr<consensus_t>& c2) {
        return c1->breakpoint < c2->breakpoint;
    });

    const int K = 21;
    for (const auto& cluster : clusters) {
        bool left_clipped = cluster->cluster->la_rev;
        hts_pos_t start = left_clipped ? cluster->end-stats.max_is : cluster->start;
        hts_pos_t end = left_clipped ? cluster->end : cluster->start+stats.max_is;
        auto begin = std::lower_bound(consensuses.begin(), consensuses.end(), start, [](const std::shared_ptr<consensus_t>& consensus, hts_pos_t pos) { return consensus->breakpoint < pos; });
        auto finish = std::upper_bound(begin, consensuses.end(), end, [](hts_pos_t pos, const std::shared_ptr<consensus_t>& consensus) { return pos < consensus->breakpoint; });
        if (begin == finish) continue;

        std::unordered_set<std::string> mate_kmers;
        for (const auto& read : cluster->cluster->reads) {
            auto mate = mates.find(get_mate_lookup_qname(read.get()));
            if (mate == mates.end()) continue;
            std::string sequence = mate->second;
            for (int strand = 0; strand < 2; strand++) {
                for (size_t i = 0; i+K <= sequence.size(); i++) mate_kmers.insert(sequence.substr(i, K));
                rc(sequence);
            }
        }
        auto mate_share = [&](const std::shared_ptr<consensus_t>& consensus) {
            std::string clip = consensus->clip_sequence();
            if (clip.size() < K) return 0.0;
            int shared = 0;
            for (size_t i = 0; i+K <= clip.size(); i++) shared += mate_kmers.count(clip.substr(i, K));
            return double(shared)/(clip.size()-K+1);
        };

        // Iteration is by breakpoint, so equal read counts keep the smaller breakpoint.
        auto most_reads = *begin;
        for (auto it = begin; it != finish; ++it) {
            if ((*it)->reads() > most_reads->reads()) most_reads = *it;
        }
        auto selected = most_reads;
        if (mate_share(most_reads) == 0) {
            std::shared_ptr<consensus_t> best;
            double best_share = 0;
            for (auto it = begin; it != finish; ++it) {
                const auto& candidate = *it;
                if (std::abs(candidate->breakpoint-most_reads->breakpoint) <= 5 || candidate->reads() < 0.25*most_reads->reads()) continue;
                double share = mate_share(candidate);
                if (share >= 0.5 && (!best || share > best_share || (share == best_share && candidate->reads() > best->reads()))) {
                    best = candidate;
                    best_share = share;
                }
            }
            if (best) {
                selected = best;
                // Choose support within B's fixed neighborhood, regardless of mate share.
                for (auto it = begin; it != finish; ++it) {
                    const auto& candidate = *it;
                    if (std::abs(candidate->breakpoint-best->breakpoint) <= 5 && (candidate->reads() > selected->reads() || (candidate->reads() == selected->reads() && candidate->breakpoint < selected->breakpoint))) selected = candidate;
                }
            }
        }
        cluster->add_clip_cluster(selected);
    }
}

bool is_semi_mapped(bam1_t* read) {
	if (!is_proper_pair(read, stats.min_is, stats.max_is)) return false;
	if (!is_mate_clipped(read)) return true;
	return get_mate_left_clip_size(read) < config.min_clip_len && get_mate_right_clip_size(read) < config.min_clip_len && get_mq(read) >= config.min_stable_mapq && get_mq(read) >= read->core.qual;
}

void attach_semi_mapped_read(const std::shared_ptr<insertion_cluster_t>& cluster, bam1_t* read, std::unordered_set<bam1_t*>& used) {
	if (used.count(read)) return;
	if (cluster->clip_mate) {
		// The cluster already has its seed reads in the mate sequence cache.
		auto key = get_read_key(read);
		for (const auto& stable : cluster->cluster->reads) {
			if (get_read_key(stable.get(), true) == key) return;
		}
	}
	size_t size_before = cluster->semi_mapped_reads.size();
	bam1_t* copy = bam_dup1(read);
	cluster->add_semi_mapped_reads(copy);
	if (cluster->semi_mapped_reads.size() > size_before) used.insert(read);
	else bam_destroy1(copy);
}

void add_semi_mapped_pairs(std::string clipped_fname, int contig_id, std::vector<std::shared_ptr<insertion_cluster_t> >& r_clusters, std::vector<std::shared_ptr<insertion_cluster_t> >& l_clusters,
		const std::unordered_set<consensus_t*>& loaded_consensuses = {}, const std::set<std::pair<std::string, int>>& attached_reads = {}) {

	if ((r_clusters.empty() && l_clusters.empty()) || !file_exists(clipped_fname)) return;

	std::vector<bam1_t*> l_semi_mapped_pairs, r_semi_mapped_pairs;
	std::vector<bam1_t*> l_junction_mates, r_junction_mates;
	std::multimap<hts_pos_t, std::shared_ptr<consensus_t>> lc_consensuses, rc_consensuses;
	// Reuse clipped reads for consensuses loaded by the first pass.
	std::unordered_set<consensus_t*> seen_consensuses = loaded_consensuses;
	for (auto* clusters : {&r_clusters, &l_clusters}) {
		for (auto cluster : *clusters) {
			auto consensus = cluster->clip_consensus;
			if (!consensus || !seen_consensuses.insert(consensus.get()).second) continue;
			if (consensus->left_clipped) lc_consensuses.emplace(consensus->breakpoint, consensus);
			else rc_consensuses.emplace(consensus->breakpoint, consensus);
		}
	}

	open_samFile_t* clipped_file = new open_samFile_t(clipped_fname.c_str());
	std::string contig_name = contig_map.get_name(contig_id);
	hts_itr_t* iter = sam_itr_querys(clipped_file->idx, clipped_file->header, contig_name.c_str());
	bam1_t* read = bam_init1();
	while (sam_itr_next(clipped_file->file, iter, read) >= 0) {
		// The earlier clusters keep their semi-mapped and clipped reads.
		if (!attached_reads.empty() && attached_reads.count(get_read_key(read))) continue;
		if (is_left_clipped(read, config.min_clip_len)) {
			auto end = lc_consensuses.upper_bound(read->core.pos+5);
			for (auto it = lc_consensuses.lower_bound(read->core.pos-5); it != end; ++it) {
				it->second->clipped_reads.push_back(std::shared_ptr<bam1_t>(bam_dup1(read), bam_destroy1));
			}
		}
		if (is_right_clipped(read, config.min_clip_len)) {
			hts_pos_t endpos = bam_endpos(read);
			auto end = rc_consensuses.upper_bound(endpos+5);
			for (auto it = rc_consensuses.lower_bound(endpos-5); it != end; ++it) {
				it->second->clipped_reads.push_back(std::shared_ptr<bam1_t>(bam_dup1(read), bam_destroy1));
			}
		}
		if (is_semi_mapped(read) && get_sequence(read).find("N") == std::string::npos) {
            if (read->core.flag & BAM_FMREVERSE) {
				l_semi_mapped_pairs.push_back(bam_dup1(read));
			} else {
				r_semi_mapped_pairs.push_back(bam_dup1(read));
			}
		} else if (is_proper_pair(read, stats.min_is, stats.max_is) && get_mq(read) >= config.min_stable_mapq && get_sequence(read).find("N") == std::string::npos) {
			// Retain mates clipped only on the side expected at the insertion junction.
			int left_clip = get_mate_left_clip_size(read), right_clip = get_mate_right_clip_size(read);
			if (read->core.flag & BAM_FMREVERSE) {
				if (left_clip >= config.min_clip_len && right_clip < config.min_clip_len) l_junction_mates.push_back(bam_dup1(read));
			} else {
				if (right_clip >= config.min_clip_len && left_clip < config.min_clip_len) r_junction_mates.push_back(bam_dup1(read));
			}
		}
	}
	delete clipped_file;
    hts_itr_destroy(iter);
    bam_destroy1(read);

	// Attach ordinary semi-mapped reads first, using their full mate spans.
	std::vector<Interval<bam1_t*>> r_iv, l_iv;
	for (bam1_t* r : r_semi_mapped_pairs) {
		r_iv.push_back(Interval<bam1_t*>(r->core.mpos, get_mate_endpos(r), r));
	}
	for (bam1_t* r : l_semi_mapped_pairs) {
		l_iv.push_back(Interval<bam1_t*>(r->core.mpos, get_mate_endpos(r), r));
	}
	IntervalTree<bam1_t*> r_it(r_iv), l_it(l_iv);
	std::unordered_set<bam1_t*> used_sm_reads;
	for (std::shared_ptr<insertion_cluster_t> rc : r_clusters) {
		int end = rc->end, start = end - stats.max_is;
		auto sm_reads = r_it.findContained(start, end);
		for (auto i : sm_reads) {
			attach_semi_mapped_read(rc, i.value, used_sm_reads);
		}
	}
	for (std::shared_ptr<insertion_cluster_t> rc : l_clusters) {
		int start, end;
		start = rc->start; end = start + stats.max_is;
		auto sm_reads = l_it.findContained(start, end);
		for (auto i : sm_reads) {
			attach_semi_mapped_read(rc, i.value, used_sm_reads);
		}
	}

	// Recruit clipped reads whose mates also cross the insertion junction: the mate's
	// clipped boundary must agree with the cluster's attached clip consensus breakpoint.
	// These reads supplement ordinary semi-mapped support even when their mates extend
	// outside the cluster window.
	std::multimap<hts_pos_t, bam1_t*> r_junction_mates_by_pos, l_junction_mates_by_pos;
	for (bam1_t* r : r_junction_mates) r_junction_mates_by_pos.emplace(get_mate_endpos(r), r);
	for (bam1_t* r : l_junction_mates) l_junction_mates_by_pos.emplace(r->core.mpos, r);
	for (std::shared_ptr<insertion_cluster_t> rc : r_clusters) {
		if (!rc->clip_consensus) continue;
		hts_pos_t breakpoint = rc->clip_consensus->breakpoint;
		auto end = r_junction_mates_by_pos.upper_bound(breakpoint+5);
		for (auto it = r_junction_mates_by_pos.lower_bound(breakpoint-5); it != end; ++it) {
			attach_semi_mapped_read(rc, it->second, used_sm_reads);
		}
	}
	for (std::shared_ptr<insertion_cluster_t> rc : l_clusters) {
		if (!rc->clip_consensus) continue;
		hts_pos_t breakpoint = rc->clip_consensus->breakpoint;
		auto end = l_junction_mates_by_pos.upper_bound(breakpoint+5);
		for (auto it = l_junction_mates_by_pos.lower_bound(breakpoint-5); it != end; ++it) {
			attach_semi_mapped_read(rc, it->second, used_sm_reads);
		}
	}

	// Clusters own the attached duplicates; release the temporary candidate copies.
	for (bam1_t* r : r_semi_mapped_pairs) {
		bam_destroy1(r);
	}
	for (bam1_t* r : l_semi_mapped_pairs) {
		bam_destroy1(r);
	}
	for (bam1_t* r : r_junction_mates) bam_destroy1(r);
	for (bam1_t* r : l_junction_mates) bam_destroy1(r);
}

void add_assembly_pairs(const std::vector<std::string>& pairs_fnames, int contig_id, std::vector<std::shared_ptr<insertion_cluster_t>>& r_clusters, std::vector<std::shared_ptr<insertion_cluster_t>>& l_clusters,
        std::unordered_map<std::string, std::string>& mateseqs, std::unordered_map<std::string, std::string>& matequals,
        const std::unordered_set<std::string>& attached_templates = {}) {

    if (r_clusters.empty() && l_clusters.empty()) return;

    // Freeze the original stable-read spans and priority, excluding clip and semi-mapped extensions.
    std::vector<std::shared_ptr<insertion_cluster_t>> clusters = r_clusters;
    clusters.insert(clusters.end(), l_clusters.begin(), l_clusters.end());
    std::vector<Interval<int, hts_pos_t>> spans;
    std::vector<std::unordered_set<std::string>> pair_names(clusters.size());
    for (int i = 0; i < clusters.size(); i++) {
        spans.push_back(Interval<int, hts_pos_t>(clusters[i]->cluster->la_start, clusters[i]->cluster->la_end, i));
        for (auto read : clusters[i]->cluster->reads) pair_names[i].insert(bam_get_qname(read.get()));
        for (bam1_t* read : clusters[i]->semi_mapped_reads) pair_names[i].insert(bam_get_qname(read));
    }
    IntervalTree<int, hts_pos_t> span_tree(spans);

    std::string contig_name = contig_map.get_name(contig_id);
    for (std::string pairs_fname : pairs_fnames) {
        if (!file_exists(pairs_fname)) continue;

        open_samFile_t pairs_file(pairs_fname);
        hts_itr_t* iter = sam_itr_querys(pairs_file.idx, pairs_file.header, contig_name.c_str());
        bam1_t* read = bam_init1();
        std::unordered_set<std::string> retained_mates;
        while (sam_itr_next(pairs_file.file, iter, read) >= 0) {
            if (!(read->core.flag & BAM_FPAIRED) || !is_primary(read) || (!is_samestr(read) && !is_outward(read) && !(is_long(read, stats.max_is) && std::abs(read->core.isize) > 10000)) || is_dc_pair(read) || !is_stable_end(read, config)) continue;
            // Keep templates already recruited by the real clusters with their original clusters.
            if (!attached_templates.empty() && attached_templates.count(bam_get_qname(read))) continue;
            int best = clusters.size();
            for (auto span : span_tree.findOverlapping(read->core.pos, bam_endpos(read))) {
                if (span.start <= read->core.pos && bam_endpos(read) <= span.stop && clusters[span.value]->cluster->la_rev == bam_is_rev(read)) {
                    best = std::min(best, span.value);
                }
            }
            if (best == clusters.size() || !pair_names[best].insert(bam_get_qname(read)).second) continue;
            auto cluster = clusters[best];
            cluster->add_stable_read(std::shared_ptr<bam1_t>(bam_dup1(read), bam_destroy1));
            cluster->cluster->count++;
            cluster->cluster->la_confident_count += read->core.qual >= config.high_confidence_mapq;
            cluster->cluster->ra_confident_count += get_mq(read) >= config.high_confidence_mapq;
            retained_mates.insert(get_mate_lookup_qname(read));
        }
        sam_itr_destroy(iter);

        // Load original mate sequences and qualities using the assembler's existing end-specific keys.
        iter = sam_itr_querys(pairs_file.idx, pairs_file.header, contig_name.c_str());
        while (sam_itr_next(pairs_file.file, iter, read) >= 0) {
            if (!is_primary(read)) continue;
            std::string qname = std::string(bam_get_qname(read)) + (is_first_read(read) ? "_1" : "_2");
            if (retained_mates.count(qname)) {
                mateseqs[qname] = get_sequence(read, true);
                matequals[qname] = get_qual_ascii(read, true);
            }
        }
        sam_itr_destroy(iter);
        bam_destroy1(read);
    }
}

void merge_assembly_clusters(std::vector<std::shared_ptr<insertion_cluster_t>>& clusters) {
    using read_key_t = std::pair<std::string, int>;
    auto read_key = [](bam1_t* read) {
        return std::make_pair(std::string(bam_get_qname(read)), read->core.flag & (BAM_FREAD1 | BAM_FREAD2));
    };
    struct merge_proposal_t {
        int first, second;
        read_key_t outlier_key;
    };
    std::unordered_map<consensus_t*, std::vector<int>> clusters_by_consensus;
    for (int i = 0; i < clusters.size(); i++) {
        if (clusters[i]->clip_consensus) clusters_by_consensus[clusters[i]->clip_consensus.get()].push_back(i);
    }

    // Find all proposals on the original clusters before changing memberships.
    std::vector<merge_proposal_t> proposals;
    std::vector<bool> proposed(clusters.size(), false);
    for (const auto& group : clusters_by_consensus) {
        const auto& indices = group.second;
        hts_pos_t breakpoint = group.first->breakpoint;
        for (int a = 0; a < indices.size(); a++) {
            int i = indices[a];
            for (int b = a+1; b < indices.size(); b++) {
                int j = indices[b];
                if (clusters[i]->cluster->la_rev != clusters[j]->cluster->la_rev) continue;
                bool reverse = clusters[i]->cluster->la_rev;
                hts_pos_t start = HTS_POS_MAX, end = 0, retained_start = HTS_POS_MAX, retained_end = 0;
                int wrong_side_reads = 0;
                read_key_t outlier_key;
                std::set<read_key_t> read_keys;
                for (auto cluster : {clusters[i], clusters[j]}) {
                    for (auto read : cluster->cluster->reads) {
                        read_key_t key = read_key(read.get());
                        if (!read_keys.insert(key).second) continue;
                        hts_pos_t read_start = read->core.pos, read_end = bam_endpos(read.get());
                        start = std::min(start, read_start);
                        end = std::max(end, read_end);
                        if (reverse ? read_end <= breakpoint : read_start >= breakpoint) {
                            wrong_side_reads++;
                            outlier_key = key;
                        } else {
                            retained_start = std::min(retained_start, read_start);
                            retained_end = std::max(retained_end, read_end);
                        }
                    }
                }
                if (wrong_side_reads != 1 || end-start <= stats.max_is || retained_end-retained_start > stats.max_is) continue;
                if (proposed[i] || proposed[j]) {
                    throw std::runtime_error("Overlapping insertion-cluster merge proposals at breakpoint " + std::to_string(breakpoint) + ".");
                }
                proposed[i] = proposed[j] = true;
                proposals.push_back({i, j, outlier_key});
            }
        }
    }

    for (const auto& proposal : proposals) {
        auto first = clusters[proposal.first], second = clusters[proposal.second];
        std::shared_ptr<cluster_t> stable_cluster;
        std::vector<std::shared_ptr<bam1_t>> reads;
        std::set<read_key_t> read_keys;
        for (auto cluster : {first, second}) {
            for (auto read : cluster->cluster->reads) {
                read_key_t key = read_key(read.get());
                if (key == proposal.outlier_key || !read_keys.insert(key).second) continue;
                auto single = std::make_shared<cluster_t>(read.get(), config.high_confidence_mapq);
                single->ra_start = single->la_start;
                single->ra_end = single->la_end;
                single->ra_rev = single->la_rev;
                stable_cluster = stable_cluster ? cluster_t::merge(stable_cluster, single) : single;
                reads.push_back(read);
            }
        }
        stable_cluster->id = first->cluster->id;
        stable_cluster->reads.swap(reads);
        auto merged = std::make_shared<insertion_cluster_t>(stable_cluster);
        merged->clip_mate = first->clip_mate;
        merged->add_clip_cluster(first->clip_consensus);
        for (auto cluster : {first, second}) {
            for (bam1_t* read : cluster->semi_mapped_reads) {
                if (read_keys.insert(read_key(read)).second) merged->add_semi_mapped_reads(read);
                else bam_destroy1(read);
            }
            cluster->semi_mapped_reads.clear();
            cluster->cluster->reads.clear();
        }
        clusters[proposal.first] = merged;
        clusters[proposal.second] = nullptr;
    }
    clusters.erase(std::remove(clusters.begin(), clusters.end(), nullptr), clusters.end());
}

void fetch_semi_mapped_mates(std::shared_ptr<insertion_cluster_t> cluster, open_samFile_t* reader, const std::string& contig_name) {
    std::call_once(*cluster->semi_mapped_mates_fetched, [&]() {
        using read_key_t = std::pair<std::string, int>;
        std::set<read_key_t> wanted_mates;
        std::vector<hts_pos_t> mate_positions;
        auto request_mate = [&](bam1_t* read) {
            if (read->core.mtid != read->core.tid) return;
            if (wanted_mates.insert(get_read_key(read, true)).second) mate_positions.push_back(read->core.mpos);
        };
        for (bam1_t* read : cluster->semi_mapped_reads) request_mate(read);
        if (cluster->clip_consensus) {
            // Clipped anchors still request mates when their semi-mapped copies were excluded.
            for (auto read : cluster->clip_consensus->clipped_reads) request_mate(read.get());
        }
        if (mate_positions.empty()) return;

        std::sort(mate_positions.begin(), mate_positions.end());
        std::vector<std::pair<hts_pos_t, hts_pos_t>> regions;
        for (hts_pos_t pos : mate_positions) {
            if (regions.empty() || pos-regions.back().second > 1000) regions.push_back({pos, pos});
            else regions.back().second = pos;
        }

        int tid = sam_hdr_name2tid(reader->header, contig_name.c_str());
        std::set<read_key_t> taken_keys;
        bam1_t* read = bam_init1();
        for (const auto& region : regions) {
            hts_itr_t* iter = sam_itr_queryi(reader->idx, tid, region.first, region.second+1);
            while (sam_itr_next(reader->file, iter, read) >= 0) {
                if (read->core.pos < region.first || read->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP)) continue;
                read_key_t key = get_read_key(read);
                if (!wanted_mates.count(key) || taken_keys.count(key) || get_sequence(read).find('N') != std::string::npos) continue;
                taken_keys.insert(key);
                cluster->semi_mapped_mates.push_back(bam_dup1(read));
            }
            sam_itr_destroy(iter);
        }
        bam_destroy1(read);
    });
}

int dfs(int curr_idx, std::vector<std::vector<int> >& dependencies, std::vector<int>& dfs_label, int& label) {
    dfs_label[curr_idx] = label;
    for (int next_idx : dependencies[curr_idx]) {
        if (dfs_label[next_idx] == -1) {
            dfs(next_idx, dependencies, dfs_label, label);
        }
    }
    return 0;
}

void find_insertions(int id, int contig_id, int comp_id, std::vector<cc_v_distance_t>& cc_v_distances, bam_hdr_t* hdr,
                     std::shared_ptr<std::unordered_map<std::string, std::string>> mateseqs,
                     std::shared_ptr<std::unordered_map<std::string, std::string>> matequals, bam_pool_t& flank_bam_pool) {

    if (cc_v_distances.size() < 64) {
        StripedSmithWaterman::Aligner aligner(1, 4, 6, 1, false);
        StripedSmithWaterman::Aligner permissive_aligner(2, 2, 4, 1, false);
        StripedSmithWaterman::Aligner aligner_to_base(1, 4, 6, 1, true);
        StripedSmithWaterman::Aligner harsh_aligner(1, 4, 100, 1, true);

        for (size_t i = 0; i < cc_v_distances.size(); i++) {
            cc_v_distance_t& cc_v_distance = cc_v_distances[i];
            std::shared_ptr<insertion_cluster_t> c1 = cc_v_distance.c1;
            std::shared_ptr<insertion_cluster_t> c2 = cc_v_distance.c2;
            if (c1->cluster->used || c2->cluster->used) continue;

            pair_eval_t eval;
            eval.group = cc_v_distance.group();
            spec_thread_pool->push([&](int id) {
                eval.success = find_insertion_from_cluster_pair(c1, c2, contig_id, hdr, *mateseqs.get(), *matequals.get(), aligner, permissive_aligner, aligner_to_base, harsh_aligner, stats, eval.found, eval.extra, eval.failed_no_seq, eval.failed_cycle, eval.failed_too_many_reads, flank_bam_pool.get_bam_reader(id));
            }).get();
            commit_pair_eval(eval, contig_id, comp_id, i);
            if (eval.success) {
                c1->cluster->used = true; c2->cluster->used = true;
            }
        }
    } else {
        size_t n = cc_v_distances.size(), next = 0;
        size_t max_in_flight = 2*config.threads;
        std::vector<std::unique_ptr<pair_eval_t>> evals(n);
        std::deque<std::pair<size_t, std::future<void>>> in_flight;

        auto launch = [&]() {
            while (in_flight.size() < max_in_flight && next < n) {
                // Let earlier pair evaluations finish before speculating on the clip-mate group.
                if (cc_v_distances[next].group() == cluster_pair_group::clip_mate && !in_flight.empty() &&
                    cc_v_distances[in_flight.back().first].group() != cluster_pair_group::clip_mate) break;
                size_t i = next++;
                cc_v_distance_t& cc_v_distance = cc_v_distances[i];
                if (cc_v_distance.c1->cluster->used || cc_v_distance.c2->cluster->used) continue;
                evals[i].reset(new pair_eval_t());
                evals[i]->group = cc_v_distance.group();
                // Reserve the queue entry before submitting so every task is tracked if allocation fails.
                in_flight.emplace_back(i, std::future<void>());
                in_flight.back().second = spec_thread_pool->push([&, i](int id) {
                    StripedSmithWaterman::Aligner aligner(1, 4, 6, 1, false);
                    StripedSmithWaterman::Aligner permissive_aligner(2, 2, 4, 1, false);
                    StripedSmithWaterman::Aligner aligner_to_base(1, 4, 6, 1, true);
                    StripedSmithWaterman::Aligner harsh_aligner(1, 4, 100, 1, true);
                    pair_eval_t& eval = *evals[i];
                    cc_v_distance_t& cc_v_distance = cc_v_distances[i];
                    eval.success = find_insertion_from_cluster_pair(cc_v_distance.c1, cc_v_distance.c2, contig_id, hdr, *mateseqs.get(), *matequals.get(), aligner, permissive_aligner, aligner_to_base, harsh_aligner, stats, eval.found, eval.extra, eval.failed_no_seq, eval.failed_cycle, eval.failed_too_many_reads, flank_bam_pool.get_bam_reader(id));
                });
            }
        };

        try {
            for (size_t i = 0; i < n; i++) {
                launch();
                if (in_flight.empty() || in_flight.front().first != i) continue;
                in_flight.front().second.get();
                in_flight.pop_front();
                cc_v_distance_t& cc_v_distance = cc_v_distances[i];
                if (!cc_v_distance.c1->cluster->used && !cc_v_distance.c2->cluster->used) {
                    commit_pair_eval(*evals[i], contig_id, comp_id, i);
                    if (evals[i]->success) {
                        cc_v_distance.c1->cluster->used = true; cc_v_distance.c2->cluster->used = true;
                    }
                }
                evals[i].reset();
            }
        } catch (...) {
            for (auto& pending : in_flight) {
                if (pending.second.valid()) pending.second.wait();
            }
            throw;
        }
    }
    std::unordered_set<std::shared_ptr<insertion_cluster_t> > clusters;
    for (cc_v_distance_t& cc_v_distance : cc_v_distances) {
        cc_v_distance.c1->deallocate_reads();
        cc_v_distance.c2->deallocate_reads();
        clusters.insert(cc_v_distance.c1);
        clusters.insert(cc_v_distance.c2);
    }
}

void prefetch_bam_contig(open_samFile_t* reader, const std::string& contig_name, const std::string& bam_fname) {
#ifdef POSIX_FADV_WILLNEED
    int tid = sam_hdr_name2tid(reader->header, contig_name.c_str());
    if (tid < 0) return;
    hts_itr_t* iter = sam_itr_queryi(reader->idx, tid, 0, HTS_POS_MAX);
    if (!iter) return;
    if (iter->n_off == 0) {
        sam_itr_destroy(iter);
        return;
    }
    uint64_t begin = iter->off[0].u, end = iter->off[0].v;
    for (int i = 1; i < iter->n_off; i++) {
        begin = std::min(begin, iter->off[i].u);
        end = std::max(end, iter->off[i].v);
    }
    off_t offset = begin >> 16, length = (end >> 16)-(begin >> 16)+65536;
    sam_itr_destroy(iter);
    int fd = open(bam_fname.c_str(), O_RDONLY);
    if (fd >= 0) {
        posix_fadvise(fd, offset, length, POSIX_FADV_WILLNEED);
        close(fd);
    }
#endif
}

const int CLIP_PAIR_DIST = 50, CLIP_PAIR_MIN_READS = 3, CLIP_PAIR_MIN_CLIP = 20, CLIP_PAIR_SAME_BP = 5;

bool clip_pair_qualifies(const std::shared_ptr<consensus_t>& consensus) {
    return consensus && consensus->reads() >= CLIP_PAIR_MIN_READS && consensus->clip_len >= CLIP_PAIR_MIN_CLIP;
}

void add_clip_only_clusters(const std::vector<std::shared_ptr<consensus_t>>& consensuses, const std::vector<std::shared_ptr<consensus_t>>& opposite,
                            const std::unordered_set<consensus_t*>& selected, std::vector<std::shared_ptr<insertion_cluster_t>>& clip_clusters) {
    auto partner = opposite.begin();
    auto first_nearby = consensuses.begin();
    for (auto it = consensuses.begin(); it != consensuses.end(); ++it) {
        const auto& consensus = *it;
        if (!clip_pair_qualifies(consensus) || selected.count(consensus.get())) continue;

        // Find the first qualifying, attached consensus within reach on the other side.
        hts_pos_t breakpoint = consensus->breakpoint;
        while (partner != opposite.end()) {
            if ((*partner)->breakpoint >= breakpoint-CLIP_PAIR_DIST && clip_pair_qualifies(*partner) && selected.count(partner->get())) break;
            ++partner;
        }
        if (partner == opposite.end()) break;
        if ((*partner)->breakpoint > breakpoint+CLIP_PAIR_DIST) continue;

        // At the same breakpoint, prefer an attached consensus, then more reads, then the first consensus.
        while ((*first_nearby)->breakpoint < breakpoint-CLIP_PAIR_SAME_BP) ++first_nearby;
        bool redundant = false;
        for (auto nearby = first_nearby; nearby != consensuses.end() && (*nearby)->breakpoint <= breakpoint+CLIP_PAIR_SAME_BP; ++nearby) {
            const auto& neighbor = *nearby;
            if (!clip_pair_qualifies(neighbor)) continue;
            if (selected.count(neighbor.get()) || neighbor->reads() > consensus->reads() ||
                (neighbor->reads() == consensus->reads() && nearby < it)) {
                redundant = true;
                break;
            }
        }
        if (redundant) continue;

        auto cluster = std::make_shared<cluster_t>();
        cluster->la_start = cluster->la_end = breakpoint;
        cluster->la_rev = cluster->ra_rev = consensus->left_clipped;
        cluster->count = 0;
        auto clip_cluster = std::make_shared<insertion_cluster_t>(cluster);
        clip_cluster->add_clip_cluster(consensus);
        clip_cluster->clip_only = true;
        clip_clusters.push_back(clip_cluster);
    }
}

void add_clip_only_pairs(const std::vector<std::shared_ptr<insertion_cluster_t>>& clip_clusters,
                         const std::vector<std::shared_ptr<insertion_cluster_t>>& stable_clusters, std::vector<cc_v_distance_t>& pairs) {
    if (clip_clusters.empty()) return;
    std::multimap<hts_pos_t, std::shared_ptr<insertion_cluster_t>> stable_by_breakpoint;
    for (const auto& stable_cluster : stable_clusters) {
        if (clip_pair_qualifies(stable_cluster->clip_consensus)) {
            stable_by_breakpoint.emplace(stable_cluster->clip_consensus->breakpoint, stable_cluster);
        }
    }
    for (const auto& clip_cluster : clip_clusters) {
        hts_pos_t breakpoint = clip_cluster->clip_consensus->breakpoint;
        auto begin = stable_by_breakpoint.lower_bound(breakpoint-CLIP_PAIR_DIST);
        auto end = stable_by_breakpoint.upper_bound(breakpoint+CLIP_PAIR_DIST);
        for (auto it = begin; it != end; ++it) {
            const auto& stable_cluster = it->second;
            int distance = clip_cluster->size()*stable_cluster->size();
            if (clip_cluster->cluster->la_rev) pairs.emplace_back(stable_cluster, clip_cluster, distance);
            else pairs.emplace_back(clip_cluster, stable_cluster, distance);
        }
    }
}

void add_stable_cluster_pairs(const std::vector<std::shared_ptr<insertion_cluster_t>>& r_clusters,
        const std::vector<std::shared_ptr<insertion_cluster_t>>& l_clusters, std::vector<cc_v_distance_t>& pairs) {
    if (r_clusters.empty() || l_clusters.empty()) return;
    std::multimap<hts_pos_t, std::shared_ptr<insertion_cluster_t>> l_clusters_map;
    for (const auto& l_cluster : l_clusters) l_clusters_map.emplace(l_cluster->start, l_cluster);
    for (const auto& r_cluster : r_clusters) {
        hts_pos_t cl_end = r_cluster->end;
        auto begin = l_clusters_map.lower_bound(cl_end - stats.max_is);
        auto end = l_clusters_map.upper_bound(cl_end + stats.max_is);
        for (auto it = begin; it != end; ++it) {
            const auto& l_cluster = it->second;
            pairs.emplace_back(r_cluster, l_cluster, r_cluster->size()*l_cluster->size());
        }
    }
}

// Pairs of clusters of a contig, in groups that share no cluster, and the data needed to evaluate them.
struct contig_pairs_t {
    int contig_id;
    std::vector<std::vector<cc_v_distance_t>> batches;
    std::vector<int> batch_ids;
    std::shared_ptr<bam_hdr_t> header;
    std::shared_ptr<std::unordered_map<std::string, std::string>> mateseqs, matequals;
};

contig_pairs_t find_contig_pairs(int contig_id, const std::unordered_map<std::string, contig_split_read_junctions_t>& split_read_junctions, open_samFile_t* bam_reader, const std::string& bam_fname) {

    contig_pairs_t pairs;
    pairs.contig_id = contig_id;

    std::string r_dc_fname = workdir + "/workspace/fwd-stable/" + std::to_string(contig_id) + ".noremap.bam";
    std::string l_dc_fname = workdir + "/workspace/rev-stable/" + std::to_string(contig_id) + ".noremap.bam";
    // The categorizer creates a directional BAM only when that side has stable reads.
    std::unique_ptr<open_samFile_t> r_dc_file, l_dc_file;
    if (file_exists(r_dc_fname)) r_dc_file.reset(new open_samFile_t(r_dc_fname.c_str(), true));
    if (file_exists(l_dc_fname)) l_dc_file.reset(new open_samFile_t(l_dc_fname.c_str(), true));

    std::string clip_consensus_fname = workdir + "/workspace/consensuses/" + std::to_string(contig_id) + ".txt";
    std::vector<std::shared_ptr<consensus_t>> rc_consensuses, lc_consensuses;
    if (file_exists(clip_consensus_fname)) {
        std::ifstream clipped_fin(clip_consensus_fname);
        std::string line;
        while (std::getline(clipped_fin, line)) {
            std::shared_ptr<consensus_t> consensus = std::make_shared<consensus_t>(line);
            if (consensus->is_hsr) continue;
            if (consensus->left_clipped) {
                consensus->start += consensus->lowq_prefix;
                if (consensus->breakpoint < consensus->start) {
                    consensus->breakpoint = consensus->start;
                }
                consensus->sequence = consensus->sequence.substr(consensus->lowq_prefix);
                consensus->qual = consensus->qual.substr(consensus->lowq_prefix);
                consensus->clip_len = std::max(0, consensus->clip_len - consensus->lowq_prefix);
                consensus->seq_bp_idx -= consensus->lowq_prefix;
                lc_consensuses.push_back(consensus);
            } else {
                consensus->end -= consensus->lowq_suffix;
                if (consensus->breakpoint > consensus->end) {
                    consensus->breakpoint = consensus->end;
                }
                consensus->sequence = consensus->sequence.substr(0, consensus->sequence.length()-consensus->lowq_suffix);
                consensus->qual = consensus->qual.substr(0, consensus->qual.length()-consensus->lowq_suffix);
                consensus->clip_len = std::max(0, consensus->clip_len - consensus->lowq_suffix);
                rc_consensuses.push_back(consensus);
            }
        }
    }

	std::vector<std::shared_ptr<insertion_cluster_t>> r_clusters, l_clusters;
	if (r_dc_file) r_clusters = cluster_reads(r_dc_file.get(), contig_id);
	if (l_dc_file) l_clusters = cluster_reads(l_dc_file.get(), contig_id);

    {
        std::unordered_set<std::string> retained_mate_names;
        for (const auto* clusters : {&r_clusters, &l_clusters}) {
            for (const auto& cluster : *clusters) {
                for (const auto& read : cluster->cluster->reads) retained_mate_names.insert(get_mate_lookup_qname(read.get()));
            }
        }
        std::unordered_map<std::string, std::string> mates;
        std::ifstream mates_fin(workdir + "/workspace/mateseqs/" + std::to_string(contig_id) + ".txt");
        std::string qname, sequence, quality; int mapq;
        while (mates_fin >> qname >> sequence >> quality >> mapq) {
            if (retained_mate_names.count(qname)) mates[qname] = sequence;
        }
        attach_clip_consensuses(r_clusters, rc_consensuses, mates);
        attach_clip_consensuses(l_clusters, lc_consensuses, mates);
    }

	std::string clipped_fname = workdir + "/workspace/sr/" + std::to_string(contig_id) + ".bam";
    std::string mateseqs_fname = workdir + "/workspace/mateseqs/" + std::to_string(contig_id) + ".txt";

    // A breakpoint may lack stable reads when mates map to a nearby copy on the same strand or at an unexpected
    // distance, map below the stable threshold, or span a short insertion. Its clip consensus can stand in for the
    // missing cluster. Pair it with a stable-read cluster. The split-read path handles pairs of clip consensuses.
    std::vector<std::shared_ptr<insertion_cluster_t>> r_clip_clusters, l_clip_clusters;
    {
        std::unordered_set<consensus_t*> selected;
        for (const auto* clusters : {&r_clusters, &l_clusters}) {
            for (const auto& cluster : *clusters) {
                if (cluster->clip_consensus) selected.insert(cluster->clip_consensus.get());
            }
        }
        add_clip_only_clusters(rc_consensuses, lc_consensuses, selected, r_clip_clusters);
        add_clip_only_clusters(lc_consensuses, rc_consensuses, selected, l_clip_clusters);

        // Give stable-read clusters first use of semi-mapped reads.
        auto r_all_clusters = r_clusters, l_all_clusters = l_clusters;
        r_all_clusters.insert(r_all_clusters.end(), r_clip_clusters.begin(), r_clip_clusters.end());
        l_all_clusters.insert(l_all_clusters.end(), l_clip_clusters.begin(), l_clip_clusters.end());
        add_semi_mapped_pairs(clipped_fname, contig_id, r_all_clusters, l_all_clusters);
    }

    auto mateseqs = std::make_shared<std::unordered_map<std::string, std::string> >();
    auto matequals = std::make_shared<std::unordered_map<std::string, std::string> >();
    std::string same_strand_fname = workdir + "/workspace/same-strand/" + std::to_string(contig_id) + ".bam";
    std::string outward_fname = workdir + "/workspace/outward-pairs/" + std::to_string(contig_id) + ".bam";
    std::string long_fname = workdir + "/workspace/long-pairs/" + std::to_string(contig_id) + ".bam";
    std::vector<std::string> pairs_fnames{same_strand_fname, outward_fname, long_fname};
    add_assembly_pairs(pairs_fnames, contig_id, r_clusters, l_clusters, *mateseqs, *matequals);

    // Remember earlier support before merging can remove a read from a cluster.
    std::unordered_set<consensus_t*> loaded_consensuses;
    std::set<std::pair<std::string, int>> attached_reads;
    std::unordered_set<std::string> real_templates;
    for (const auto* clusters : {&r_clusters, &l_clusters, &r_clip_clusters, &l_clip_clusters}) {
        for (const auto& cluster : *clusters) {
            for (const auto& read : cluster->cluster->reads) {
                attached_reads.insert(get_read_key(read.get()));
                real_templates.insert(bam_get_qname(read.get()));
            }
            for (bam1_t* read : cluster->semi_mapped_reads) {
                attached_reads.insert(get_read_key(read));
                if (!cluster->clip_only) real_templates.insert(bam_get_qname(read));
            }
            if (cluster->clip_consensus && loaded_consensuses.insert(cluster->clip_consensus.get()).second) {
                for (const auto& read : cluster->clip_consensus->clipped_reads) {
                    attached_reads.insert(get_read_key(read.get()));
                    if (!cluster->clip_only) real_templates.insert(bam_get_qname(read.get()));
                }
            }
        }
    }
    merge_assembly_clusters(r_clusters);
    merge_assembly_clusters(l_clusters);

    // A clipped read can carry inserted sequence even when its mate maps normally nearby. Use the clip as the
    // unstable end and its mate as the stable anchor. Their clusters stay separate and are tried after the existing
    // pairs. Skip clips explained by a split-read call, which already reports the event. Clipped evidence is noisy,
    // so these pairs report only complete insertions.
    std::vector<std::shared_ptr<insertion_cluster_t>> r_mate_clusters, l_mate_clusters;
    {
        std::string contig_name = contig_map.get_name(contig_id);
        static const contig_split_read_junctions_t no_junctions;
        auto junctions_it = split_read_junctions.find(contig_name);
        const contig_split_read_junctions_t& junctions = junctions_it == split_read_junctions.end() ? no_junctions : junctions_it->second;
        auto clip_mates = collect_clip_mate_pairs(clipped_fname, contig_name, junctions.right, junctions.left, bam_reader,
            r_dc_file.get(), l_dc_file.get(), pairs_fnames, mateseqs_fname, config, stats);
        if (!clip_mates.right.empty()) r_mate_clusters = cluster_reads(r_dc_file.get(), contig_id, clip_mates.right);
        if (!clip_mates.left.empty()) l_mate_clusters = cluster_reads(l_dc_file.get(), contig_id, clip_mates.left);
        if (!r_mate_clusters.empty() || !l_mate_clusters.empty()) {
            attach_clip_consensuses(r_mate_clusters, rc_consensuses, clip_mates.seqs);
            attach_clip_consensuses(l_mate_clusters, lc_consensuses, clip_mates.seqs);
            add_semi_mapped_pairs(clipped_fname, contig_id, r_mate_clusters, l_mate_clusters, loaded_consensuses, attached_reads);
            for (const auto* clusters : {&r_mate_clusters, &l_mate_clusters}) {
                for (const auto& cluster : *clusters) {
                    for (const auto& read : cluster->cluster->reads) {
                        std::string key = get_mate_lookup_qname(read.get());
                        mateseqs->emplace(key, std::move(clip_mates.seqs.at(key)));
                        matequals->emplace(key, std::move(clip_mates.quals.at(key)));
                    }
                }
            }
            add_assembly_pairs(pairs_fnames, contig_id, r_mate_clusters, l_mate_clusters, *mateseqs, *matequals, real_templates);
            merge_assembly_clusters(r_mate_clusters);
            merge_assembly_clusters(l_mate_clusters);
        }
    }

    std::vector<cc_v_distance_t> pq;
    add_stable_cluster_pairs(r_clusters, l_clusters, pq);
    add_clip_only_pairs(r_clip_clusters, l_clusters, pq);
    add_clip_only_pairs(l_clip_clusters, r_clusters, pq);
    // Clip-mate clusters use the stable-pair distance rule on either side.
    add_stable_cluster_pairs(r_mate_clusters, l_clusters, pq);
    add_stable_cluster_pairs(r_clusters, l_mate_clusters, pq);
    add_stable_cluster_pairs(r_mate_clusters, l_mate_clusters, pq);
    std::stable_sort(pq.begin(), pq.end(), compare_cluster_pairs);

    std::unordered_set<std::string> retained_read_names;
    for (std::shared_ptr<insertion_cluster_t> c : r_clusters) {
        for (std::shared_ptr<bam1_t> r : c->cluster->reads) {
            std::string qname = bam_get_qname(r);
            if (is_samechr(r.get())) {
                retained_read_names.insert(qname + "_1");
                retained_read_names.insert(qname + "_2");
            } else {
                retained_read_names.insert(qname);
            }
        }
    }
    for (std::shared_ptr<insertion_cluster_t> c : l_clusters) {
        for (std::shared_ptr<bam1_t> r : c->cluster->reads) {
            std::string qname = bam_get_qname(r);
            if (is_samechr(r.get())) {
                retained_read_names.insert(qname + "_1");
                retained_read_names.insert(qname + "_2");
            } else {
                retained_read_names.insert(qname);
            }
        }
    }

    std::ifstream mateseqs_fin(mateseqs_fname);
    std::string qname, seq, qual; int mapq;
    while (mateseqs_fin >> qname >> seq >> qual >> mapq) {
        if (retained_read_names.count(qname)) {
            (*mateseqs)[qname] = seq;
            (*matequals)[qname] = qual;
        }
    }
    mateseqs_fin.close();

    // create dependencies graph for pq
    std::vector<std::vector<int> > dependencies(pq.size());
    std::unordered_map<std::shared_ptr<insertion_cluster_t>, std::vector<int> > observed_pos_in_pq_for_clusters;
    for (int curr_idx = 0; curr_idx < pq.size(); curr_idx++) {
        cc_v_distance_t cc_v_distance = pq[curr_idx];
        std::shared_ptr<insertion_cluster_t> c1 = cc_v_distance.c1;
        std::shared_ptr<insertion_cluster_t> c2 = cc_v_distance.c2;
        for (int prev_idx : observed_pos_in_pq_for_clusters[c1]) {
            dependencies[curr_idx].push_back(prev_idx);
            dependencies[prev_idx].push_back(curr_idx);
        }
        for (int prev_idx : observed_pos_in_pq_for_clusters[c2]) {
            dependencies[curr_idx].push_back(prev_idx);
            dependencies[prev_idx].push_back(curr_idx);
        }
        observed_pos_in_pq_for_clusters[c1].push_back(curr_idx);
        observed_pos_in_pq_for_clusters[c2].push_back(curr_idx);
    }
    // The scheduled pairs release their clusters' reads. Release unpaired clusters here.
    for (const auto* clusters : {&r_clusters, &l_clusters, &r_clip_clusters, &l_clip_clusters, &r_mate_clusters, &l_mate_clusters}) {
        for (const auto& cluster : *clusters) {
            if (!observed_pos_in_pq_for_clusters.count(cluster)) cluster->deallocate_reads();
        }
    }
    if (pq.empty()) return pairs;

    // find connected components
    std::vector<int> dfs_labels(pq.size(), -1);
    int curr_label = 0;
    for (int i = 0; i < pq.size(); i++) {
        if (dfs_labels[i] == -1) {
            dfs(i, dependencies, dfs_labels, curr_label);
            curr_label++;
        }
    }
    
    std::vector<std::vector<cc_v_distance_t> > cc_v_distances_components(curr_label);
    for (int i = 0; i < pq.size(); i++) {
        cc_v_distance_t cc_v_distance = pq[i];
        int label = dfs_labels[i];
        cc_v_distances_components[label].push_back(cc_v_distance);
    }
    pq.clear();

    pairs.header.reset(bam_hdr_dup((l_dc_file ? l_dc_file.get() : (r_dc_file ? r_dc_file.get() : bam_reader))->header), bam_hdr_destroy);
    pairs.mateseqs = mateseqs;
    pairs.matequals = matequals;
    prefetch_bam_contig(bam_reader, contig_map.get_name(contig_id), bam_fname);

    int MIN_COMP_SIZE = 1000;
    std::vector<cc_v_distance_t> curr_batch;
    for (int comp_id = 0; comp_id < cc_v_distances_components.size(); comp_id++) {
        std::vector<cc_v_distance_t>& cc_v_distances_component = cc_v_distances_components[comp_id];
        std::stable_sort(cc_v_distances_component.begin(), cc_v_distances_component.end(), compare_cluster_pairs);

        curr_batch.insert(curr_batch.end(), cc_v_distances_component.begin(), cc_v_distances_component.end());
        if (curr_batch.size() > MIN_COMP_SIZE || comp_id == cc_v_distances_components.size()-1) {
            pairs.batches.push_back(std::move(curr_batch));
            pairs.batch_ids.push_back(comp_id);
            curr_batch.clear();
        }
    }
    return pairs;
}

bool assembly_output_order(const assembly_result_t& a, const assembly_result_t& b) {
    int chr1 = contig_map.get_id(a.insertion->chr);
    int chr2 = contig_map.get_id(b.insertion->chr);
    if (chr1 != chr2) return chr1 < chr2;
    if (sv_output_order(a.insertion, b.insertion)) return true;
    if (sv_output_order(b.insertion, a.insertion)) return false;
    // Equivalent calls can have different remap intervals. Use pair order regardless of worker completion order.
    return a.processing_order < b.processing_order;
}

std::vector<std::shared_ptr<sv_t>> select_assembled_insertions(std::vector<assembly_result_t>& results) {
    std::sort(results.begin(), results.end(), assembly_output_order);

    // Give stable-pair records priority, then keep one copy of each insertion from a clip-only or clip-mate pair.
    std::unordered_set<std::string> insertion_keys;
    for (const auto& result : results) {
        if (!result.clip_supported) insertion_keys.insert(result.insertion->unique_key());
    }

    std::vector<std::shared_ptr<sv_t>> selected;
    int a_id = 0, t_id = 0;
    for (const auto& result : results) {
        const auto& insertion = result.insertion;
        if (insertion->ins_seq.length() < config.min_assembled_ins_size) continue;
        if (result.clip_supported && !insertion_keys.insert(insertion->unique_key()).second) continue;

        if (insertion->source == "REFERENCE_GUIDED_ASSEMBLY") insertion->id = "T_INS_" + std::to_string(t_id++);
        else insertion->id = "A_INS_" + std::to_string(a_id++);
        selected.push_back(insertion);
    }
    return selected;
}

int main(int argc, char* argv[]) try {

    if (argc != 5) throw std::runtime_error("Usage: insertions_assembler <workdir> <reference> <sample> <bam>");

    workdir = std::string(argv[1]);
    std::string workspace = workdir + "/workspace";
    std::string reference_fname  = argv[2];
    std::string sample_name  = argv[3];
    std::string bam_fname = argv[4];

    std::string full_cmd_fname = workdir + "/cmd.txt";
    std::ifstream full_cmd_fin(full_cmd_fname);
    std::string full_cmd_str;
    std::getline(full_cmd_fin, full_cmd_str);

    config.parse(workdir + "/config.txt");
    stats.parse(workdir + "/stats.txt", config.per_contig_stats);
    hp_tail_quality_model = read_hp_tail_quality_model(workdir + "/hp_3p_tail_error_probabilities.txt");
    static const hp_stutter_profile_t tail_profile(workdir + "/" + HP_STUTTER_PROFILE_FILENAME);
    tail_stutter_profile = &tail_profile;
    tail_min_clip_len = config.min_clip_len;
    tail_max_seq_error = config.max_seq_error;

    contigs.read_fasta_into_map(reference_fname, true, config.threads);
    contig_map.load(workdir);

    assembly_failed_no_seq.open(workdir + "/intermediate_results/assembly_failed.no_seq.sv");
    assembly_failed_cycle_writer.open(workdir + "/intermediate_results/assembly_failed.w_cycle.sv");
    assembly_failed_too_many_reads_writer.open(workdir + "/intermediate_results/assembly_failed.too_many_reads.sv");

    bam_pool_t flank_bam_pool(config.threads, bam_fname, reference_fname);
    for (open_samFile_t* reader : flank_bam_pool.pool) hts_set_cache_size(reader->file, config.bam_reader_cache_size);
    const auto split_read_junctions = load_split_read_junctions(workdir + "/intermediate_results/sr_dp.vcf.gz", contigs, stats.read_len, config.threads);

    // The threads of spec_pool find the pairs of clusters of every contig, and evaluate them. Those of thread_pool only decide which pairs
    // to evaluate next.
    ctpl::thread_pool spec_pool(config.threads);
    spec_thread_pool = &spec_pool;
    ctpl::thread_pool thread_pool(config.threads);

    // Few long contigs are loaded at the same time, to limit the memory. The short ones keep the other threads busy.
    struct contig_queue_t {
        std::vector<int> contig_ids;
        size_t next = 0;
    };
    const hts_pos_t MIN_LONG_CONTIG_LEN = 10000000;
    contig_queue_t long_contigs, short_contigs;
    for (int contig_id = 0; contig_id < contig_map.size(); contig_id++) {
        bool is_long = contigs.get_len(contig_map.get_name(contig_id)) >= MIN_LONG_CONTIG_LEN;
        (is_long ? long_contigs : short_contigs).contig_ids.push_back(contig_id);
    }
    // Start from the longest, so that no long contig is left alone at the end.
    std::stable_sort(long_contigs.contig_ids.begin(), long_contigs.contig_ids.end(), [](int id1, int id2) {
        return contigs.get_len(contig_map.get_name(id1)) > contigs.get_len(contig_map.get_name(id2));
    });

    std::mutex progress_mtx;
    std::condition_variable progress_cv;
    int n_loaded_contigs = 0;
    std::exception_ptr error;
    auto save_error = [&]() {
        std::lock_guard<std::mutex> lock(progress_mtx);
        if (!error) error = std::current_exception();
    };
    std::function<void(contig_queue_t&)> load_next_contig = [&](contig_queue_t& queue) {
        int contig_id;
        {
            std::lock_guard<std::mutex> lock(progress_mtx);
            if (error || queue.next == queue.contig_ids.size()) return;
            contig_id = queue.contig_ids[queue.next++];
            n_loaded_contigs++;
        }
        spec_pool.push([&, contig_id](int id) {
            // Called when the pairs are found, and after every batch. The last call releases the contig.
            auto pairs = std::make_shared<contig_pairs_t>();
            auto n_pending = std::make_shared<std::atomic<int>>(1);
            auto release = [&, pairs, n_pending]() {
                if (--*n_pending > 0) return;
                load_next_contig(queue);
                std::lock_guard<std::mutex> lock(progress_mtx);
                n_loaded_contigs--;
                progress_cv.notify_one();
            };
            try {
                *pairs = find_contig_pairs(contig_id, split_read_junctions, flank_bam_pool.get_bam_reader(id), bam_fname);
                for (size_t i = 0; i < pairs->batches.size(); i++) {
                    ++*n_pending;
                    thread_pool.push([&, pairs, release, i](int id) {
                        try {
                            find_insertions(id, pairs->contig_id, pairs->batch_ids[i], pairs->batches[i], pairs->header.get(), pairs->mateseqs, pairs->matequals, flank_bam_pool);
                        } catch (...) {
                            save_error();
                        }
                        pairs->batches[i].clear();
                        release();
                    });
                }
            } catch (...) {
                save_error();
            }
            release();
        });
    };
    for (int i = 0; i < std::max(4, config.threads/4); i++) load_next_contig(long_contigs);
    for (int i = 0; i < config.threads; i++) load_next_contig(short_contigs);
    {
        std::unique_lock<std::mutex> lock(progress_mtx);
        progress_cv.wait(lock, [&]() { return n_loaded_contigs == 0; });
    }
    thread_pool.stop(true);
    spec_pool.stop(true);
    spec_thread_pool = nullptr;
    if (error) std::rethrow_exception(error);

	bcf1_t* bcf_entry = bcf_init();

	// out transurveyor insertions
	std::string out_vcf_fname = workdir + "/intermediate_results/assembled_ins.vcf.gz";
    bcf_hdr_t* out_vcf_header = generate_vcf_header(contigs, sample_name, config, full_cmd_str);
	htsFile* out_vcf_file = bcf_open(out_vcf_fname.c_str(), "wz");
	if (out_vcf_file == NULL) {
		throw std::runtime_error("Unable to open file " + out_vcf_fname + ".");
	}
	if (bcf_hdr_write(out_vcf_file, out_vcf_header) != 0) {
		throw std::runtime_error("Failed to write the VCF header to " + out_vcf_fname + ".");
	}

	for (const auto& insertion : select_assembled_insertions(insertions)) {
        sv2bcf(out_vcf_header, bcf_entry, insertion.get(), contigs.get_seq(insertion->chr));
		if (bcf_write(out_vcf_file, out_vcf_header, bcf_entry) != 0) {
			throw std::runtime_error("Failed to write to " + out_vcf_fname + ".");
		}
	}

    bcf_close(out_vcf_file);
    assembly_failed_no_seq.close();
    assembly_failed_cycle_writer.close();
    assembly_failed_too_many_reads_writer.close();
    exit_without_cleanup();
} catch (const std::exception& error) {
    std::cerr << error.what() << std::endl;
    return EXIT_FAILURE;
}
