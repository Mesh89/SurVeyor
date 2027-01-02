#include <cstdint>
#include <iostream>
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <deque>
#include <future>
#include <functional>
#include <memory>
#include <string>
#include <thread>
#include <tuple>
#include <vector>
#include <unordered_map>
#include <unordered_set>

#include "htslib/sam.h"
#include "assembly_utils.h"
#include "sam_utils.h"
#include "sw_utils.h"
#include "ungapped_alignment.h"
#include "hsr_utils.h"
#include "vcf_utils.h"
#include "utils.h"
#include "consensus.h"
#include "repeat_consensus.h"
#include "hp_mismatch_rate_thresholds.h"
#include "coarse_coverage.h"
#include "../libs/cptl_stl.h"

std::mutex mtx;
config_t config;
stats_t stats;
std::string workdir, workspace;
chr_seqs_map_t contigs;
hp_tail_quality_model_t hp_tail_quality_model;

struct read_sv_support_t {
    struct read_t {
        std::string seq, qual;
        hts_pair_pos_t span;
        std::unordered_map<std::string, std::shared_ptr<sv_t>> indels;
        bool skipped = false;

        bool spans(const sv_t& indel) const {
            return !skipped && span.beg <= indel.start && span.end > indel.end+1;
        }
    };

    int count = 0, count_hq = 0;
    std::vector<read_t> reads;

    void add_read(const sv_t& sv, bam1_t* read, const std::string& seq, const uint8_t* quals, int high_confidence_mapq) {
        count++;
        if (read->core.qual >= high_confidence_mapq) count_hq++;
        read_t observation;
        observation.span = {read->core.pos, bam_endpos(read)};
        uint32_t* cigar = bam_get_cigar(read);
        hts_pos_t ref_pos = read->core.pos;
        int query_pos = 0;
        for (int i = 0; i < read->core.n_cigar; i++) {
            int op = bam_cigar_op(cigar[i]), len = bam_cigar_oplen(cigar[i]);
            hts_pos_t ref_end = ref_pos + ((bam_cigar_type(op) & 2) ? len : 0);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                observation.seq.append(seq, query_pos, len);
                observation.qual.append(reinterpret_cast<const char*>(quals)+query_pos, len);
            } else if (op == BAM_CREF_SKIP) {
                observation.skipped = true; // A reference skip is not a candidate AUX deletion.
            } else if (op == BAM_CINS || op == BAM_CDEL) {
                bool main_indel = ref_pos == sv.start+1 && ((op == BAM_CDEL && ref_end == sv.end+1 && sv.ins_seq.empty()) || (op == BAM_CINS && sv.start == sv.end && seq.compare(query_pos, len, sv.ins_seq) == 0));
                if (!main_indel) {
                    std::shared_ptr<sv_t> indel;
                    if (op == BAM_CDEL) indel = std::make_shared<deletion_t>(sv.chr, ref_pos-1, ref_end-1, "", nullptr, nullptr, nullptr, nullptr);
                    else indel = std::make_shared<insertion_t>(sv.chr, ref_pos-1, ref_pos-1, seq.substr(query_pos, len), nullptr, nullptr, nullptr, nullptr);
                    observation.indels.emplace(indel->unique_key(false), indel);
                }
            }
            if (bam_cigar_type(op) & 1) query_pos += len;
            ref_pos = ref_end;
        }
        reads.push_back(std::move(observation));
    }

    void set_aux_variants(sv_t& sv, const char* reference, hts_pos_t contig_len) const {
        sv.aux_snps.clear();
        sv.aux_indels.clear();
        sv.junction_remap_ref_beg = sv.start;
        sv.junction_remap_ref_end = sv.end+1;
        std::unordered_map<std::string, std::pair<std::shared_ptr<sv_t>, int>> indel_support;
        for (const auto& read : reads) for (const auto& indel : read.indels) {
            if (!read.spans(*indel.second)) continue;
            auto& support = indel_support[indel.first];
            support.first = indel.second;
            support.second++;
        }
        std::unordered_set<std::string> accepted;
        for (const auto& support : indel_support) {
            const auto& indel = support.second.first;
            if (indel->start == sv.start || (indel->start < sv.end && sv.start <= indel->end)) continue;
            int spanning = std::count_if(reads.begin(), reads.end(), [&](const read_t& read) { return read.spans(*indel); });
            if (support.second.second >= 2 && 2*support.second.second > spanning) {
                accepted.insert(support.first);
                sv.aux_indels.push_back(indel);
            }
        }
        std::sort(sv.aux_indels.begin(), sv.aux_indels.end(), aux_indel_haplotype_order);
        // Different spanning denominators can give overlapping deletions separate majorities.
        for (size_t i = 1; i < sv.aux_indels.size(); i++) for (size_t j = 0; j < i; j++) {
            const auto& a = sv.aux_indels[i];
            const auto& b = sv.aux_indels[j];
            if (a->start == b->start || a->start < b->end) {
                accepted.erase(a->unique_key(false)); accepted.erase(b->unique_key(false));
            }
        }
        sv.aux_indels.erase(std::remove_if(sv.aux_indels.begin(), sv.aux_indels.end(), [&](const std::shared_ptr<sv_t>& indel) { return !accepted.count(indel->unique_key(false)); }), sv.aux_indels.end());

        // Inserted query bases were omitted in add_read; compress reference deletions here.
        std::vector<sv_t*> deletions;
        if (sv.end > sv.start) deletions.push_back(&sv);
        for (const auto& indel : sv.aux_indels) if (indel->end > indel->start) deletions.push_back(indel.get());
        std::sort(deletions.begin(), deletions.end(), [](const sv_t* a, const sv_t* b) { return a->start < b->start; });
        std::vector<std::string> seqs, quals;
        std::vector<hts_pos_t> offsets;
        for (const auto& read : reads) {
            if (read.skipped) continue;
            bool consistent = true;
            for (const auto& indel : read.indels) if (!accepted.count(indel.first)) consistent = false;
            for (const auto& indel : sv.aux_indels) if (read.spans(*indel) && !read.indels.count(indel->unique_key(false))) consistent = false;
            if (!consistent) continue;
            hts_pos_t offset = read.span.beg;
            for (const auto* del : deletions) offset -= std::max<hts_pos_t>(0, std::min(read.span.beg-del->start-1, del->end-del->start));
            std::string bases, qualities;
            size_t next_del = 0;
            hts_pos_t pos = read.span.beg, skip_end = pos;
            for (size_t i = 0; i < read.seq.size(); i++, pos++) {
                while (next_del < deletions.size() && deletions[next_del]->start < pos) {
                    auto* del = deletions[next_del++];
                    if (del == &sv || read.indels.count(del->unique_key(false))) pos = std::max(pos, del->end+1);
                    else skip_end = std::max(skip_end, del->end+1);
                }
                // A nonspanning read may start/end inside an accepted deletion.
                if (pos < skip_end) continue;
                bases += read.seq[i]; qualities += read.qual[i];
            }
            if (bases.empty()) continue;
            seqs.push_back(std::move(bases)); quals.push_back(std::move(qualities)); offsets.push_back(offset);
        }
        if (seqs.empty()) { sv.aux_indels.clear(); return; }
        for (const auto& indel : sv.aux_indels) {
            sv.junction_remap_ref_beg = std::min(sv.junction_remap_ref_beg, indel->start);
            sv.junction_remap_ref_end = std::max(sv.junction_remap_ref_end, indel->end+1);
        }
        hts_pos_t origin = *std::min_element(offsets.begin(), offsets.end());
        for (auto& offset : offsets) offset -= origin;
        std::vector<const uint8_t*> flank_quals;
        for (const auto& qual : quals) flank_quals.push_back(reinterpret_cast<const uint8_t*>(qual.data()));
        positional_consensus_t consensus = build_positional_consensus(seqs, flank_quals, offsets, true);
        std::vector<hts_pos_t> confident;
        for (hts_pos_t i = 0; i < consensus.seq.size(); i++) {
            hts_pos_t pos = origin+i;
            for (const auto* del : deletions) if (pos > del->start) pos += del->end-del->start;
            if (pos < 0 || pos >= contig_len) continue;
            if (consensus.max_base_freq[i] < 2 || !passes_aux_snp_quality(i, consensus.seq.size(), consensus.qual, 0, 0) || !is_genomic_base(reference[pos])) continue;
            confident.push_back(pos);
            if (base_to_index(consensus.seq[i]) != base_to_index(reference[pos])) {
                sv.aux_snps.push_back(snp_t(pos, consensus.seq[i]));
                sv.junction_remap_ref_beg = std::min(sv.junction_remap_ref_beg, pos);
                sv.junction_remap_ref_end = std::max(sv.junction_remap_ref_end, pos+1);
            }
        }
        // Include every reported variant, then extend only through consecutive callable columns.
        auto left = std::lower_bound(confident.begin(), confident.end(), sv.junction_remap_ref_beg);
        while (left != confident.begin() && *(left-1) == sv.junction_remap_ref_beg-1) { --left; --sv.junction_remap_ref_beg; }
        auto right = std::lower_bound(confident.begin(), confident.end(), sv.junction_remap_ref_end);
        while (right != confident.end() && *right == sv.junction_remap_ref_end) { ++right; ++sv.junction_remap_ref_end; }
    }
};

struct read_contig_t {
    std::unordered_map<std::string, read_sv_support_t> support;
    std::vector<std::shared_ptr<sv_t>> svs;
    size_t pending_windows = 0;
    bool scanned = false, finalized = false;
};
std::vector<read_contig_t> read_contigs;
std::unordered_map<std::string, coarse_coverage_track_t> coverage_tracks;
std::unordered_map<std::string, coarse_coverage_track_t> highmq_coverage_tracks;

// BAM records stay immutable and alive throughout a window's work. Cache only
// within that task, even when adjacent windows share the same BAM pointers.
struct clip_read_cache_t {
    struct read_data_t {
        std::string seq, dedup_key;
        std::vector<uint8_t> quals;
        bool has_dedup_key = false, has_quals = false;

        explicit read_data_t(bam1_t* read) : seq(get_sequence(read)) {}
    };

    std::unordered_map<const bam1_t*, read_data_t> entries;
    hp_tail_quality_table_t& quality_cache;
    char* contig_seq;
    hts_pos_t contig_len;

    explicit clip_read_cache_t(hp_tail_quality_table_t& quality_cache, char* contig_seq = nullptr, hts_pos_t contig_len = 0) : quality_cache(quality_cache), contig_seq(contig_seq), contig_len(contig_len) {}

    read_data_t& get(bam1_t* read) {
        auto entry = entries.find(read);
        if (entry == entries.end()) entry = entries.emplace(read, read_data_t(read)).first;
        return entry->second;
    }

    const std::string& sequence(bam1_t* read) {
        return get(read).seq;
    }

    const std::string& dedup_key(bam1_t* read) {
        read_data_t& data = get(read);
        if (!data.has_dedup_key) {
            data.dedup_key = std::to_string(read->core.pos) + " " + data.seq + " " + std::to_string(read->core.mpos) + " " + std::string(get_mc(read));
            data.has_dedup_key = true;
        }
        return data.dedup_key;
    }

    std::vector<uint8_t>& qualities(bam1_t* read) {
        read_data_t& data = get(read);
        if (!data.has_quals) {
            data.quals = recalibrate_clip_read_qualities(read, config, hp_tail_quality_model, quality_cache, &data.seq, contig_seq, contig_len, true);
            data.has_quals = true;
        }
        return data.quals;
    }
};

bool region_touches_excessive_coverage(const std::string& contig_name, hts_pos_t start, hts_pos_t end, const std::unordered_map<std::string, coarse_coverage_track_t>& tracks) {
    auto track = tracks.find(contig_name);
    if (track == tracks.end()) return false;
    uint64_t threshold = uint64_t(4)*stats.get_max_depth(contig_name);
    return track->second.exceeds(start, end, threshold);
}

bool cluster_touches_excessive_coverage(const std::string& contig_name, const std::deque<bam1_t*>& clipped) {
    const auto& tracks = coverage_tracks;
    auto track = tracks.find(contig_name);
    if (track == tracks.end() || clipped.empty()) return false;
    uint64_t threshold = uint64_t(20)*stats.get_max_depth(contig_name);
    for (bam1_t* read : clipped) if (track->second.exceeds(read->core.pos, bam_endpos(read), threshold)) return true;
    return false;
}

struct sync_hts_reader_t {
    std::vector<open_samFile_t*> files;
    std::vector<hts_itr_t*> iters;
    std::vector<hts_pos_t> last_positions;
    std::vector<bool> finished;
    std::vector<uint64_t> read_orders;
    int read_len;
    std::unique_ptr<bam1_t, decltype(&bam_destroy1)> scratch_read{bam_init1(), &bam_destroy1};

    struct queued_read_t {
        bam1_t* read;
        size_t stream;
        uint64_t order;
    };
    struct cmp_reads {
        bool operator()(const queued_read_t& r1, const queued_read_t& r2) {
            hts_pos_t start1 = get_unclipped_start(r1.read), start2 = get_unclipped_start(r2.read);
            if (start1 != start2) return start1 > start2;
            // Equal starts must not change order when the amount of lookahead changes.
            if (r1.stream != r2.stream) return r1.stream > r2.stream;
            return r1.order > r2.order;
        }
    };
    std::priority_queue<queued_read_t, std::vector<queued_read_t>, cmp_reads> read_queue;

    sync_hts_reader_t(std::vector<std::string> fnames, std::string region, int read_len) : read_len(read_len) {
        for (std::string fname : fnames) {
            if (!file_exists(fname)) continue;
            open_samFile_t* file = new open_samFile_t(fname);
            files.push_back(file);
            hts_itr_t* iter = sam_itr_querys(file->idx, file->header, region.c_str());
            if (!iter) throw std::runtime_error("Unable to query " + region + " in " + fname);
            iters.push_back(iter);
            last_positions.push_back(-1);
            finished.push_back(false);
            read_orders.push_back(0);
        }
        fill_reads();
    }

    void fill_reads() {
        bam1_t* read = scratch_read.get();
        for (size_t i = 0; i < files.size(); i++) {
            open_samFile_t* file = files[i];
            hts_itr_t* iter = iters[i];
            // Unread BAM positions cannot precede last_positions[i], but their
            // unclipped starts can be up to read_len bases earlier.
            while (!finished[i] && (read_queue.empty() || last_positions[i]-read_len <= get_unclipped_start(read_queue.top().read))) {
                int status = sam_itr_next(file->file, iter, read);
                if (status < -1) {
                    throw std::runtime_error("Failed to read " + std::string(file->file->fn));
                }
                if (status < 0) {
                    finished[i] = true;
                    break;
                }
                last_positions[i] = read->core.pos;
                read_queue.push({bam_dup1(read), i, read_orders[i]++});
            }
        }
    }

    bool next_read(bam1_t*& next_read) {
        if (read_queue.empty()) return false;
        next_read = read_queue.top().read;
        read_queue.pop();
        fill_reads();
        return true;
    }

    ~sync_hts_reader_t() {
        while (!read_queue.empty()) {
            bam_destroy1(read_queue.top().read);
            read_queue.pop();
        }
        for (hts_itr_t* iter : iters) {
            sam_itr_destroy(iter);
        }
        for (open_samFile_t* file : files) {
            delete file;
        }
    }
};

static int score_read_placement(const std::string& r0_seq, const std::string& r_seq, int offset, int& mismatches) {
    int first = std::max(0, offset), second = std::max(0, -offset);
    int overlap = std::min(int(r0_seq.size()) - first, int(r_seq.size()) - second);
    if (overlap < 30) {
        mismatches = 0;
        return -999;
    }
    mismatches = number_of_mismatches_fast(r0_seq.data() + first, r_seq.data() + second, overlap, INT32_MAX);
    return overlap - 5 * mismatches;
}

std::vector<hts_pos_t> get_read_start_offsets(std::deque<bam1_t*>& reads, clip_read_cache_t& read_cache) {
    std::vector<hts_pos_t> read_start_offsets;
    if (reads.empty()) return read_start_offsets;

    const std::string& r0_seq = read_cache.sequence(reads[0]);
    for (bam1_t* r : reads) {
        const std::string& r_seq = read_cache.sequence(r);
        int offset1 = get_start_offset(reads[0], r);
        auto score_offset = [&](int offset) {
            int first = std::max(0, offset), second = std::max(0, -offset);
            int overlap = std::min(int(r0_seq.size()) - first, int(r_seq.size()) - second);
            if (overlap <= 0 || (offset < 0 && overlap < int(std::min(r_seq.size(), r0_seq.size()) / 2))) {
                return INT32_MIN;
            }
            int mismatches = number_of_mismatches_fast(r0_seq.data() + first, r_seq.data() + second, overlap, INT32_MAX);
            return overlap - 5 * mismatches;
        };
        int offset1_score = score_offset(offset1);
        int end_offset;
        if (get_unclipped_end(r) >= get_unclipped_end(reads[0])) {
            end_offset = get_end_offset(reads[0], r);
        } else {
            // otherwise indels between the ends of the two reads would be ignored
            end_offset = -get_end_offset(r, reads[0]);
        }
        int offset2 = end_offset - (r->core.l_qseq - reads[0]->core.l_qseq);
        int offset2_score = score_offset(offset2);
        read_start_offsets.push_back(offset1_score >= offset2_score ? offset1 : offset2);
    }

    // Opposite clips across an indel can displace both alignment-based offsets.
    if (reads.size() >= 3 && reads.size() <= 48) {
        for (size_t i = 1; i < reads.size(); i++) {
            bam1_t* r = reads[i];
            if (!is_clipped(r, config.min_clip_len) && !is_clipped(reads.front(), config.min_clip_len)) continue;

            const std::string& r_seq = read_cache.sequence(r);
            int original_offset = read_start_offsets[i], mismatches;
            int original_score = score_read_placement(r0_seq, r_seq, original_offset, mismatches);
            if (mismatches < 5) continue;

            int best_offset = original_offset, best_score = original_score, second_best_score = -999;
            for (int offset = original_offset - 49; offset <= original_offset + 49; offset++) {
                if (offset == original_offset) continue;
                int score = score_read_placement(r0_seq, r_seq, offset, mismatches);
                if (score > best_score) {
                    second_best_score = best_score;
                    best_score = score;
                    best_offset = offset;
                } else {
                    second_best_score = std::max(second_best_score, score);
                }
            }
            if (best_score - original_score >= 10 && best_score - second_best_score >= 5 && best_score >= 25) {
                read_start_offsets[i] = best_offset;
            }
        }
    }
    make_offsets_nonnegative(read_start_offsets);
    return read_start_offsets;
}

// mismatch_score, gap_open_score and gap_extend_score must be negative
int compute_read_score(bam1_t* r, int match_score, int mismatch_score, int gap_open_score, int gap_extend_score) {
	int m_bases = 0;
	int eq_bases = 0;
	int x_bases = 0;
	int indel_bases = 0;
	int score = 0;
	uint32_t* cigar = bam_get_cigar(r);
	for (int i = 0; i < r->core.n_cigar; i++) {
		char op = bam_cigar_opchr(cigar[i]);
		int len = bam_cigar_oplen(cigar[i]);
		if (op == 'M') m_bases += len;
		else if (op == '=') eq_bases += len;
		else if (op == 'X') x_bases += len;
		else if (op == 'I' || op == 'D') {
			score += gap_open_score + (len-1)*gap_extend_score;
			indel_bases += len;
		}
	}

	int nm = get_nm(r);
	int mismatches_in_m = std::max(0, nm - indel_bases - x_bases);
	int matches = eq_bases + std::max(0, m_bases - mismatches_in_m);
	int mismatches = x_bases + mismatches_in_m;
	score += match_score*matches + mismatch_score*mismatches;
	return score;
}

// Use kmers to select reads that are likely to be part of the same haplotype
std::vector<int> select_reads_by_kmer(std::vector<std::string>& seqs, const std::vector<uint8_t*>& quals, std::vector<hts_pos_t>& read_start_offsets, size_t selection_rank = 0, std::vector<int>* runner_up_idxs = nullptr) {

    const int K = sizeof(uint32_t)*8/2; // 16-mers
    struct kmer_support_t {
        uint32_t kmer;
        int count = 0;
        std::array<int, K> qual_sums{};
        bool confident = false;

        kmer_support_t(uint32_t kmer) : kmer(kmer) {}
    };

    uint64_t nucl_bm[256] = { 0 };
	nucl_bm['A'] = nucl_bm['a'] = 0;
	nucl_bm['C'] = nucl_bm['c'] = 1;
	nucl_bm['G'] = nucl_bm['g'] = 2;
	nucl_bm['T'] = nucl_bm['t'] = 3;
	nucl_bm['N'] = 0;

    int consensus_len = 0;
    for (int i = 0; i < read_start_offsets.size(); i++) {
        if (consensus_len < read_start_offsets[i] + seqs[i].length()) {
            consensus_len = read_start_offsets[i] + seqs[i].length();
        }
    }
    std::vector<std::vector<kmer_support_t>> kmer_counts_by_pos(consensus_len);

    for (int i = 0; i < seqs.size(); i++) {
        std::string& seq = seqs[i];
        if (seq.length() < K) continue;

        uint32_t kmer = 0;
        for (int j = 0; j < seq.length(); j++) {
            kmer = ((kmer << 2) | nucl_bm[seq[j]]);

            if (j >= K-1) {
                std::vector<kmer_support_t>& kmer_counts = kmer_counts_by_pos[read_start_offsets[i]+j];
                size_t group = 0;
                while (group < kmer_counts.size() && kmer_counts[group].kmer != kmer) group++;
                if (group == kmer_counts.size()) kmer_counts.push_back(kmer_support_t(kmer));
                kmer_support_t& support = kmer_counts[group];
                support.count++;
                // Confidence is monotonic; keep counting reads after all bases reach the threshold.
                if (!support.confident) {
                    support.confident = true;
                    for (int base = 0; base < K; base++) {
                        int qual = quals[i][j-K+1+base];
                        support.qual_sums[base] += qual == 255 ? 0 : qual;
                        if (support.qual_sums[base] < 40) support.confident = false;
                    }
                }
            }
        }
    }

    // Prefer two supported groups, then confident bases in both groups, then the existing frequency ranking.
    // select the requested kmer rank at that pos as mandatory kmer
    int chosen_pos = 0;
    uint32_t chosen_kmer = 0;
    uint32_t chosen_freq1 = 0, chosen_freq2 = 0;
    bool chosen_supported = false, chosen_confident = false;
    for (int i = 0; i < kmer_counts_by_pos.size(); i++) {
        // find 1st and 2nd most frequent kmers
        std::sort(kmer_counts_by_pos[i].begin(), kmer_counts_by_pos[i].end(), [](const kmer_support_t& p1, const kmer_support_t& p2) {
            return p1.count > p2.count;
        });

        if (kmer_counts_by_pos[i].empty()) continue;
        const auto& kmers = kmer_counts_by_pos[i];
        int kmer1_freq = kmers[0].count;
        int kmer2_freq = kmers.size() <= 1 ? 1 : kmers[1].count;
        bool supported = kmers.size() > 1 && kmer1_freq >= 3 && kmer2_freq >= 3;
        bool confident = kmers.size() > 1 && kmers[0].confident && kmers[1].confident;
        if (std::make_tuple(supported, confident, kmer1_freq*kmer2_freq, kmer2_freq) >
            std::make_tuple(chosen_supported, chosen_confident, chosen_freq1*chosen_freq2, chosen_freq2)) {
            chosen_pos = i;
            chosen_freq1 = kmer1_freq;
            chosen_freq2 = kmer2_freq;
            chosen_kmer = kmers[0].kmer;
            chosen_supported = supported;
            chosen_confident = confident;
        }
    }

    if (runner_up_idxs) runner_up_idxs->clear();
    if (selection_rank > 0) {
        if (chosen_freq1 < 3) return {};
        const auto& kmers = kmer_counts_by_pos[chosen_pos];
        if (selection_rank >= kmers.size() || kmers[selection_rank].count < 3) return {};
        chosen_kmer = kmers[selection_rank].kmer;
    }

    std::vector<int> selected_idxs;
    if (chosen_freq1 < 3) { // if not enough reads to form a cluster, select all the reads
        for (int i = 0; i < seqs.size(); i++) {
            selected_idxs.push_back(i);
        }
    } else {
        const auto& kmers = kmer_counts_by_pos[chosen_pos];
        bool collect_runner_up = runner_up_idxs && kmers.size() > 1 && kmers[1].count >= 3;
        for (int i = 0; i < seqs.size(); i++) {
            std::string& seq = seqs[i];
            if (seq.length() < K) continue;

            uint32_t kmer = 0;
            int kmer_start = chosen_pos - K + 1 - read_start_offsets[i], kmer_end = chosen_pos - read_start_offsets[i];
            if (kmer_start < 0 || kmer_end >= seq.length()) continue;
            for (int j = kmer_start; j <= kmer_end; j++) {
                kmer = ((kmer << 2) | nucl_bm[seq[j]]);
            }

            if (kmer == chosen_kmer) {
                selected_idxs.push_back(i);
            }
            if (collect_runner_up && kmer == kmers[1].kmer) {
                runner_up_idxs->push_back(i);
            }
        }
    }
    return selected_idxs;
}

// Returns an acceptance mask in the same order as reads.
std::vector<bool> find_accepted_reads(std::string& consensus_seq, std::deque<bam1_t*>& reads, std::vector<hts_pos_t>& read_start_offsets, const hp_mismatch_rate_thresholds_t* hp_mismatch_rate_thresholds, clip_read_cache_t& read_cache) {

    std::vector<bool> accepted(reads.size(), false);
    std::vector<consensus_hp_region_t> hp_regions = find_consensus_hp_regions(consensus_seq);
    for (int i = 0; i < reads.size(); i++) {
        bam1_t* r = reads[i];
        hts_pos_t offset = read_start_offsets[i];
        int mm = 0;

        // filter reads with too many differences from the consensus_seq
        uint8_t* seq_array = bam_get_seq(r);
        for (int j = 0; j < r->core.l_qseq; j++) {
            if (j + offset >= consensus_seq.length()) {
                throw std::runtime_error("Consensus/read offset invariant violated in find_accepted_reads. Please report this to the developers.");
            }
            if (consensus_seq[j + offset] != get_base(seq_array, j)) {
                mm++;
            }
        }

        const std::string& read_seq = read_cache.sequence(r);
        ungapped_aln_t aln(0, r->core.l_qseq, offset, offset + r->core.l_qseq, mm, r->core.l_qseq - mm);
        if (passes_consensus_mismatch_filter(read_seq, bam_is_rev(r), consensus_seq, aln, hp_regions, hp_mismatch_rate_thresholds, config, bam_get_qual(r))) {
            // The read should either map much better to the consensus than to the reference,
            // or contain an SV-sized net indel with respect to the reference.
            int orig_score = compute_read_score(r, 1, -4, -6, -1);
            int new_score = fixed_ungapped_aln(read_seq.c_str(), read_seq.length(), consensus_seq.c_str(), consensus_seq.length(), offset, 1, -4, get_left_clip_size(r), get_right_clip_size(r)).score;
            indel_summary_t indels = get_indel_summary(r);
            bool improved_alignment = new_score - orig_score >= config.min_diff_hsr*5; // each mismatch costs 5 points
            bool has_sv_sized_indel = std::abs(indels.dels-indels.inss) >= config.min_sv_size;
            bool indel_explained = has_sv_sized_indel && new_score > orig_score;
            if (improved_alignment || indel_explained) {
                accepted[i] = true;
            }
        }
    }
    return accepted;
}

std::string build_full_consensus_seq(std::deque<bam1_t*>& clipped, bool use_kmer_selection, std::vector<bool>& accepted, int& lowq_prefix, int& lowq_suffix, 
    std::string& consensus_qual, clip_read_cache_t& read_cache,
    const hp_mismatch_rate_thresholds_t* hp_mismatch_rate_thresholds = nullptr, size_t selection_rank = 0) {

    std::vector<std::string> seqs;
    std::vector<uint8_t*> quals;
    std::vector<hts_pos_t> read_start_offsets = get_read_start_offsets(clipped, read_cache);

    for (bam1_t* r : clipped) {
        seqs.push_back(read_cache.sequence(r));
        quals.push_back(read_cache.qualities(r).data());
    }

    std::vector<int> selected_idxs, runner_up_idxs;
    if (use_kmer_selection) { // let's try partitioning the sequences according to kmer
        selected_idxs = select_reads_by_kmer(seqs, quals, read_start_offsets, selection_rank, &runner_up_idxs);
    } else {
        selected_idxs.resize(clipped.size());
        for (int i = 0; i < clipped.size(); i++) selected_idxs[i] = i;
    }

    int n_accepted = 0;
    auto build_selected_consensus = [&](const std::vector<int>& idxs, bool require_min_support) {
        n_accepted = 0;
        if (require_min_support && idxs.size() < 3) {
            accepted.assign(clipped.size(), false);
            consensus_qual.clear();
            lowq_prefix = lowq_suffix = 0;
            return std::string();
        }

        std::deque<bam1_t*> selected_clipped;
        std::vector<std::string> selected_seqs;
        std::vector<uint8_t*> selected_quals;
        std::vector<hts_pos_t> selected_read_start_offsets;
        bool select_subset = use_kmer_selection && idxs.size() >= 3;
        if (select_subset) {
            int min_offset = INT32_MAX;
            for (int i : idxs) {
                selected_seqs.push_back(seqs[i]);
                selected_quals.push_back(quals[i]);
                selected_read_start_offsets.push_back(read_start_offsets[i]);
                selected_clipped.push_back(clipped[i]);
                if (min_offset > read_start_offsets[i]) min_offset = read_start_offsets[i];
            }
            for (int i = 0; i < selected_read_start_offsets.size(); i++) {
                selected_read_start_offsets[i] -= min_offset;
            }
        } else if (!use_kmer_selection) {
            selected_clipped = clipped;
        }

        auto& consensus_seqs = select_subset ? selected_seqs : seqs;
        auto& consensus_quals = select_subset ? selected_quals : quals;
        auto& consensus_offsets = select_subset ? selected_read_start_offsets : read_start_offsets;
        std::string consensus_seq = build_full_consensus_seq(consensus_seqs, consensus_quals, consensus_offsets, lowq_prefix, lowq_suffix, consensus_qual, true);

        std::vector<bool> selected_accepted = find_accepted_reads(consensus_seq, selected_clipped, consensus_offsets, hp_mismatch_rate_thresholds, read_cache);

        accepted = std::vector<bool>(clipped.size(), false);
        for (int i = 0; i < selected_accepted.size(); i++) {
            if (selected_accepted[i]) {
                accepted[idxs[i]] = true;
                n_accepted++;
            }
        }
        return consensus_seq;
    };

    std::string consensus_seq = build_selected_consensus(selected_idxs, use_kmer_selection && selection_rank > 0);
    if (use_kmer_selection && selection_rank == 0 && n_accepted < 3) {
        // Retry only the runner-up at the same chosen position before the caller falls back to all reads.
        return build_selected_consensus(runner_up_idxs, true);
    }
    return consensus_seq;
}

void dedup_cluster(std::deque<bam1_t*>& cluster, clip_read_cache_t& read_cache) {
    std::unordered_map<std::string, bam1_t*> seen;
    for (bam1_t* r : cluster) {
        const std::string& key = read_cache.dedup_key(r);
        if (!seen.count(key) || seen[key]->core.qual < r->core.qual) {
            seen[key] = r;
        }
    }

    std::deque<bam1_t*> unique_cluster;
    for (bam1_t* r : cluster) {
        const std::string& key = read_cache.dedup_key(r);
        if (seen[key] == r) {
            unique_cluster.push_back(r);
        }
    }
    cluster.swap(unique_cluster);
}

std::set<int> construction_read_indel_lengths(const std::deque<bam1_t*>& accepted_reads) {
    std::set<int> indel_lengths;
    for (const bam1_t* r : accepted_reads) {
        const uint32_t* cigar = bam_get_cigar(r);
        for (uint32_t i = 0; i < r->core.n_cigar; i++) {
            int op = bam_cigar_op(cigar[i]), len = bam_cigar_oplen(cigar[i]);
            if (op == BAM_CINS) indel_lengths.insert(len);
            else if (op == BAM_CDEL) indel_lengths.insert(-len);
        }
    }
    return indel_lengths;
}

std::pair<hts_pos_t, hts_pos_t> choose_mate_window_bounds(const std::deque<bam1_t*>& accepted_reads, bool left_clipped, hts_pos_t start, hts_pos_t end) {
    std::vector<std::pair<hts_pos_t, hts_pos_t>> windows;
    for (bam1_t* r : accepted_reads) {
        if (!is_primary(r) || !is_samechr(r) || is_samestr(r) || is_outward(r) || is_short(r, stats.min_is)) continue;
        if (left_clipped && bam_is_rev(r) && !is_mate_left_clipped(r)) {
            windows.push_back({r->core.mpos, r->core.mpos+stats.max_is});
        } else if (!left_clipped && !bam_is_rev(r) && !is_mate_right_clipped(r)) {
            hts_pos_t mate_endpos = get_mate_endpos(r);
            windows.push_back({mate_endpos-stats.max_is, mate_endpos});
        }
    }

    std::pair<hts_pos_t, hts_pos_t> bounds{consensus_t::LOWER_BOUNDARY_NON_CALCULATED, consensus_t::UPPER_BOUNDARY_NON_CALCULATED};
    if (windows.empty()) return bounds;
    std::sort(windows.begin(), windows.end());

    auto intersection = windows[0];
    size_t cluster_size = 1, best_size = 0;
    hts_pos_t best_distance = HTS_POS_MAX;
    auto consider_cluster = [&]() {
        hts_pos_t distance = std::max(hts_pos_t(0), std::max(intersection.first-end, start-intersection.second));
        if (cluster_size > best_size || (cluster_size == best_size && distance < best_distance)) {
            bounds = intersection;
            best_size = cluster_size;
            best_distance = distance;
        } else if (cluster_size == best_size && distance == best_distance) {
            bounds = {consensus_t::UPPER_BOUNDARY_NON_CALCULATED, consensus_t::LOWER_BOUNDARY_NON_CALCULATED};
        }
    };
    for (size_t i = 1; i < windows.size(); i++) {
        // Keep a nonempty running intersection, rather than chaining overlaps.
        if (std::max(intersection.first, windows[i].first) < std::min(intersection.second, windows[i].second)) {
            intersection.first = std::max(intersection.first, windows[i].first);
            intersection.second = std::min(intersection.second, windows[i].second);
            cluster_size++;
        } else {
            consider_cluster();
            intersection = windows[i];
            cluster_size = 1;
        }
    }
    consider_cluster();
    return bounds;
}

std::vector<consensus_t*> build_full_consensus(std::string contig_name, std::deque<bam1_t*> clipped, std::deque<bool>& used, clip_read_cache_t& read_cache, const hp_mismatch_rate_thresholds_t* hp_mismatch_rate_thresholds) {

    if (clipped.size() <= 2 || clipped.size() > 20*stats.get_max_depth(contig_name)) {
        return {};
    }
    if (cluster_touches_excessive_coverage(contig_name, clipped)) return {};

    std::deque<bam1_t*> orig_clipped = clipped;

    std::sort(clipped.begin(), clipped.end(), [](bam1_t* r1, bam1_t* r2) {
        return get_unclipped_start(r1) < get_unclipped_start(r2);
    });
    if (get_unclipped_start(clipped[0]) < 0) return {}; // exclude clusters made of reads that are clipped due to hitting the beginning of the chromosome

    dedup_cluster(clipped, read_cache);

    std::unordered_set<bam1_t*> used_reads; // reads used to build a consensus

    char* contig_seq = contigs.get_seq(contig_name);
    hts_pos_t contig_len = contigs.get_len(contig_name);

    std::vector<consensus_t*> consensuses;
    while (clipped.size() >= 3) {
        std::vector<bool> accepted;
        int lowq_prefix, lowq_suffix;
        std::string consensus_qual;
        std::string consensus_seq = build_full_consensus_seq(clipped, true, accepted, lowq_prefix, lowq_suffix, consensus_qual, read_cache, hp_mismatch_rate_thresholds);

        int accepted_reads_n = std::count(accepted.begin(), accepted.end(), true);
        if (accepted_reads_n < 3) {
            consensus_seq = build_full_consensus_seq(clipped, false, accepted, lowq_prefix, lowq_suffix, consensus_qual, read_cache, hp_mismatch_rate_thresholds);
        }

        std::deque<bam1_t*> accepted_reads, rejected_reads;
        for (size_t i = 0; i < clipped.size(); i++) {
            if (accepted[i]) accepted_reads.push_back(clipped[i]);
            else rejected_reads.push_back(clipped[i]);
        }

        if (accepted_reads.size() < 3) {
            // there are noisy regions where reads are clipped due to noisy tails, and they "drown" correct HSRs
            // from creating a meaningful consensus. If possible, try removing them
            const auto old_size = clipped.size();
            clipped.erase(std::remove_if(clipped.begin(), clipped.end(), [](bam1_t* r) {
                return is_left_clipped(r, config.min_clip_len) || is_right_clipped(r, config.min_clip_len);
            }), clipped.end());
            if (clipped.size() == old_size) {
                break; // if no clipped read can be removed, give up on this cluster
            } else {
                continue; // skip clipped.swap(rejected_reads) in this case
            }
        }

        // rebuild consensus sequence using only accepted reads
        consensus_seq = build_full_consensus_seq(accepted_reads, false, accepted, lowq_prefix, lowq_suffix, consensus_qual, read_cache, hp_mismatch_rate_thresholds);

        hts_pos_t start = get_unclipped_start(accepted_reads[0]), end = 0;
        for (bam1_t* r : accepted_reads) end = std::max(end, get_unclipped_end(r));
        std::string highq_consensus_seq = consensus_seq.substr(lowq_prefix, consensus_seq.length()-lowq_prefix-lowq_suffix);
        consensus_ref_classification_t ref_classification = classify_consensus_against_ref(contig_seq, contig_len, start, end, highq_consensus_seq, config);
        if (ref_classification == consensus_ref_classification_t::ALIGNS_WELL) {
            clipped.swap(rejected_reads);
            continue;
        }
        bool left_clipped = ref_classification == consensus_ref_classification_t::LEFT;

        hts_pos_t breakpoint = left_clipped ? INT32_MAX : 0; // the current HTS_POS_MAX does not compile on some compilers
        auto mate_window = choose_mate_window_bounds(accepted_reads, left_clipped, start, end);
        hts_pos_t other_bp_lower_boundary = mate_window.first;
        hts_pos_t other_bp_upper_boundary = mate_window.second;
        int fwd_clipped = 0, rev_clipped = 0;
        uint8_t max_mapq = 0;
        for (bam1_t* r : accepted_reads) {
            if (bam_is_rev(r)) rev_clipped++;
            else fwd_clipped++;

            max_mapq = std::max(max_mapq, r->core.qual);
        }

        if (other_bp_lower_boundary >= other_bp_upper_boundary) {
            clipped.swap(rejected_reads);
            continue;
        }

        // Calculate breakpoint as the most supported clipped position among accepted reads
        // if ties, choose smallest for left-clipped, largest for right-clipped
        // if no support, set breakpoint to start (left-clipped) or end (right-clipped)
        std::unordered_map<hts_pos_t, int> start_counts, end_counts;
        for (bam1_t* r : accepted_reads) {
            if (get_left_clip_size(r) >= config.min_clip_len) start_counts[r->core.pos]++;
            if (get_right_clip_size(r) >= config.min_clip_len) end_counts[bam_endpos(r)]++;
        }
        bool is_hsr = true;
        if (left_clipped) {
            // breakpoint is the most common r->start among accepted reads. If ties, choose the smallest
            int max_count = 0;
            for (auto& p : start_counts) {
                if (p.second > max_count || (p.second == max_count && p.first < breakpoint)) {
                    max_count = p.second;
                    breakpoint = p.first;
                }
            }
            if (!max_count) {
                breakpoint = start;
            } else if (max_count >= 3) {
                is_hsr = false;
            }
        } else {
            // breakpoint is the most common r->end among accepted reads. If ties, choose the largest
            int max_count = 0;
            for (auto& p : end_counts) {
                if (p.second > max_count || (p.second == max_count && p.first > breakpoint)) {
                    max_count = p.second;
                    breakpoint = p.first;
                }
            }
            if (!max_count) {
                breakpoint = end;
            } else if (max_count >= 3) {
                is_hsr = false;
            }
        }
        
        int seq_bp_idx = -1, clip_len = 0;
        if (!is_hsr) {
            // Use the same sequence placements as the final accepted-read consensus.
            std::vector<hts_pos_t> read_start_offsets = get_read_start_offsets(accepted_reads, read_cache);
            std::unordered_map<int, int> seq_bp_counts;
            for (size_t i = 0; i < accepted_reads.size(); i++) {
                bam1_t* r = accepted_reads[i];
                if (left_clipped && is_left_clipped(r, config.min_clip_len) && r->core.pos == breakpoint) {
                    seq_bp_counts[read_start_offsets[i] + get_left_clip_size(r)]++;
                } else if (!left_clipped && is_right_clipped(r, config.min_clip_len) && bam_endpos(r) == breakpoint) {
                    seq_bp_counts[read_start_offsets[i] + r->core.l_qseq - get_right_clip_size(r)]++;
                }
            }
            int max_count = 0;
            for (auto& p : seq_bp_counts) {
                if (p.second > max_count || (p.second == max_count && (left_clipped ? p.first < seq_bp_idx : p.first > seq_bp_idx))) {
                    max_count = p.second;
                    seq_bp_idx = p.first;
                }
            }
            clip_len = left_clipped ? seq_bp_idx : (int) consensus_seq.length() - seq_bp_idx;
        }

        consensus_t* consensus = new consensus_t(left_clipped, start, breakpoint, end, consensus_seq,
            consensus_qual, fwd_clipped, rev_clipped, clip_len, max_mapq, lowq_prefix, lowq_suffix);
        consensus->other_bp_lower_boundary = other_bp_lower_boundary;
        consensus->other_bp_upper_boundary = other_bp_upper_boundary;
        consensus->is_hsr = is_hsr;
        consensus->seq_bp_idx = seq_bp_idx;
        consensus->cigar_indel_lengths = construction_read_indel_lengths(accepted_reads);
        consensuses.push_back(consensus);
        for (bam1_t* r : accepted_reads) used_reads.insert(r);
        clipped.swap(rejected_reads);
    }

    for (size_t i = 0; i < used.size(); i++) {
        if (used_reads.count(orig_clipped[i])) {
            used[i] = true;
        }
    }

    return consensuses;
}

void route_consensuses(const std::vector<consensus_t*>& consensuses,
                       std::vector<consensus_t*>& lc_consensuses, std::vector<consensus_t*>& rc_consensuses) {
    for (consensus_t* consensus : consensuses) {
        if (consensus->left_clipped) lc_consensuses.push_back(consensus);
        else rc_consensuses.push_back(consensus);
    }
}

void process_unused_read(int contig_id, bam1_t* read, const std::string& contig_name, clip_read_cache_t* read_cache = nullptr) {
    std::string decoded_seq;
    if (!read_cache) decoded_seq = get_sequence(read);
    const std::string& read_seq = read_cache ? read_cache->sequence(read) : decoded_seq;
    std::vector<std::shared_ptr<sv_t>> svs = detect_svs_from_aln(read, contig_name, read_seq, get_qual_ascii(read), nullptr, 0, 0, stats, config);
    if (svs.empty()) return;
    thread_local hp_tail_quality_table_t quality_cache;
    std::vector<uint8_t> recalibrated_quals;
    if (!read_cache) recalibrated_quals = recalibrate_clip_read_qualities(read, config, hp_tail_quality_model, quality_cache, &read_seq, contigs.get_seq(contig_name), contigs.get_len(contig_name), true);
    const auto& quals = read_cache ? read_cache->qualities(read) : recalibrated_quals;
    for (auto& sv : svs) {
        std::string key = sv->unique_key(false);
        read_sv_support_t prepared;
        prepared.add_read(*sv, read, read_seq, quals.data(), config.high_confidence_mapq);
        std::lock_guard<std::mutex> lock(mtx);
        auto& support = read_contigs[contig_id].support[key];
        support.count += prepared.count;
        support.count_hq += prepared.count_hq;
        support.reads.push_back(std::move(prepared.reads.back()));
    }
}

bool reads_belong_to_same_cluster(bam1_t* r1, bam1_t* r2) {
    return overlap(get_unclipped_start(r1), get_unclipped_end(r1), get_unclipped_start(r2), get_unclipped_end(r2)) >= std::min(r1->core.l_qseq, r2->core.l_qseq)/2;
}

struct clip_read_t {
    bam1_t* read;
    // Adjacent windows share read-only BAM records and only ever set this flag.
    std::atomic<bool> used_for_consensus{false};
    // The reader holds one use until eviction/EOF, preventing finalization before
    // all windows containing this read have been submitted. Each window adds one.
    std::atomic<size_t> remaining_uses{1};

    explicit clip_read_t(bam1_t* read) : read(read) {}
    ~clip_read_t() { bam_destroy1(read); }

    void finish_use(int contig_id, const std::string& contig_name, clip_read_cache_t* read_cache = nullptr) {
        // The last user sees all consensus-usage flags, regardless of completion order.
        if (remaining_uses.fetch_sub(1) == 1 && !used_for_consensus) process_unused_read(contig_id, read, contig_name, read_cache);
    }
};

struct consensus_window_t {
    int contig_id;
    std::string contig_name;
    hts_pos_t end;
    std::vector<std::shared_ptr<clip_read_t>> reads;
    size_t initial_cluster_size = 0, retired_reads = 0;
    size_t window_id = 0;
    size_t cluster_read_visits = 0;
    bool last_window = false;
    std::vector<std::unique_ptr<consensus_t>> consensuses;
    // Separate until ordinary stacks finish consolidation, so a new repeat
    // length cannot overwrite the existing allele or consume its READ evidence.
    std::map<repeat_stack::edit_t, std::unique_ptr<consensus_t>> repeat_consensuses;

    consensus_window_t(int contig_id, std::string contig_name, hts_pos_t end) : contig_id(contig_id), contig_name(contig_name), end(end) {}
};

namespace repeat_stack {

// Keep only the continuous, ungapped part of this read that crosses the
// entire shift interval. It supplies an offset, never bases from the guide.
struct block_t {
    int x, y, size;
};
block_t spanning_block(const vote_t& vote, const bases_t& target, int left, int right) {
    profile_t query(vote.query);
    std::unique_ptr<s_align, decltype(&align_destroy)> aln(
        ssw_align(query.profile.get(), target.data(), target.size(), 8, 2, 1, 0, 0, 0), align_destroy);
    if (!aln || aln->score1 != vote.score || aln->ref_begin1 < 0 || aln->read_begin1 < 0) return {};
    int x = aln->ref_begin1, y = aln->read_begin1;
    for (int i = 0; i < aln->cigarLen; ++i) {
        int op = bam_cigar_op(aln->cigar[i]), n = bam_cigar_oplen(aln->cigar[i]);
        if (op == BAM_CMATCH && x < left && x + n > right) return {x, y, n};
        if (bam_cigar_type(op) & 1) y += n;
        if (bam_cigar_type(op) & 2) x += n;
    }
    return {};
}

using members_t = std::map<std::tuple<string, int, hts_pos_t, hts_pos_t>, bam1_t*>;

std::unique_ptr<consensus_t> stack(const locus_t& locus, const candidate_t& group, const members_t& records,
                                   const consensus_window_t& window, clip_read_cache_t& read_cache) {
    string guide = render(locus.ref, group.left, group.right, group.edit);
    auto target = encode(guide);
    // The tested interval spans every equivalent placement of this gap.
    int left = group.edit.begin - group.left, right = int(guide.size()) - locus.flank;
    if (left < locus.flank || group.right == locus.length || right <= left) return {};
    vector<int> margins(group.votes.size());
    std::deque<bam1_t*> members;
    vector<string> seqs;
    vector<const uint8_t*> quals;
    vector<hts_pos_t> offsets;
    int first = left, fw = 0, rv = 0, mapq = 0;
    for (size_t i = 0; i < group.votes.size(); ++i) {
        const auto& v = group.votes[i];
        if (v.margin <= 0) continue;
        auto part = spanning_block(v, target, left, right);
        if (!part.size) continue;
        auto* b = records.at({v.name, v.flags, v.start, v.mate});
        margins[i] = v.margin;
        seqs.push_back(get_sequence(b).substr(part.y, part.size));
        quals.push_back(read_cache.qualities(b).data() + part.y);
        offsets.push_back(part.x);
        first = std::min(first, part.x);
        members.push_back(b);
        if (bam_is_rev(b)) ++rv;
        else ++fw;
        mapq = std::max(mapq, int(b->core.qual));
    }
    if (!independent(group.votes, margins)) return {};
    // The guide has no vote. In particular a gap or an N in a read cannot
    // be filled from the tested haplotype.
    for (auto& pos : offsets) pos -= first;
    auto con = build_positional_consensus(seqs, quals, offsets, true);
    int begin = left - first, end_shift = right - first;
    if (con.seq.compare(begin, right - left, guide, left, right - left) != 0) return {};
    if (*std::min_element(con.coverage.begin() + begin, con.coverage.begin() + end_shift) < min_support) return {};
    int n = con.seq.size(), lo = 0, hi = n;
    while (lo < n && con.coverage[lo] < 2) ++lo;
    while (hi > lo && con.coverage[hi - 1] < 2) --hi;
    int border = locus.config.min_clip_len;
    if (begin - lo < border || hi - end_shift < border) return {};

    // Do not build a second copy of a sequence already resolved by this window.
    string probe = con.seq.substr(begin - border, right - left + 2 * border);
    for (const auto& old : window.consensuses) {
        if (old->start <= group.edit.begin && old->end >= group.edit.end && old->sequence.find(probe) != string::npos) return {};
    }
    hts_pos_t start = group.left + first, end = group.right - (int(guide.size()) - first - n);
    auto side = classify_consensus_against_ref(contigs.get_seq(window.contig_name), locus.length, start, end,
                                               con.seq.substr(lo, hi - lo), locus.config);
    if (side == consensus_ref_classification_t::ALIGNS_WELL) return {};
    bool lc = side == consensus_ref_classification_t::LEFT;
    auto bounds = choose_mate_window_bounds(members, lc, start, end);
    if (bounds.first >= bounds.second) return {};
    // Both anchors are present. This is an internal discrepancy, even if
    // individual alignments ended with a soft clip.
    std::unique_ptr<consensus_t> result(new consensus_t(lc, start, lc ? start : end, end, con.seq, con.qual,
                                                        fw, rv, 0, mapq, lo, n - hi));
    result->is_hsr = true;
    result->other_bp_lower_boundary = bounds.first;
    result->other_bp_upper_boundary = bounds.second;
    result->cigar_indel_lengths = construction_read_indel_lengths(members);
    return result;
}

void build(consensus_window_t& window, clip_read_cache_t& read_cache) {
    if (config.min_sv_size >= limit || window.reads.size() < min_support) return;
    locus_t locus{contigs.get_seq(window.contig_name), contigs.get_len(window.contig_name), stats.read_len + config.min_clip_len, config};
    // Use the same reads the ordinary builder admitted, including clipped
    // ends. A CIGAR gap or two clips in a tandem run can suggest a length.
    // Only an independent three-fragment vote can form a stack.
    members_t records;
    vector<read_t> reads;
    std::map<edit_t, bool> proposals;
    for (const auto& r : window.reads) {
        auto* b = r->read;
        if (b->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP | BAM_FDUP | BAM_FQCFAIL)) continue;
        if (b->core.qual < config.min_stable_mapq || b->core.qual == 255 || b->core.l_qseq < 30 || b->core.l_qseq > locus.flank ||
            std::strcmp(bam_get_qname(b), "*") == 0) continue;
        auto key = std::make_tuple(bam_get_qname(b), int(b->core.flag), b->core.pos, b->core.mpos);
        if (!records.emplace(key, b).second) continue;
        reads.emplace_back(b);
        nominate(locus, reads.back().seq, b->core.pos, 0, bam_get_cigar(b), b->core.n_cigar, true, proposals);
    }
    if (reads.size() < min_support) return;
    std::sort(reads.begin(), reads.end(), [](const read_t& a, const read_t& b) {
        return std::tie(a.start, a.name, a.flags) < std::tie(b.start, b.name, b.flags);
    });
    propose_runs(locus, reads, 0, locus.length, proposals);
    // Only ambiguous placements need the second alignment. Require at
    // least one anchor length of identical right-shifts.
    vector<candidate_t> groups;
    window_t cache;
    int n = std::max(1, int(config.min_clip_len));
    for (const auto& kv : proposals) {
        const auto& e = kv.first;
        if (e.end + n > locus.length || region_touches_excessive_coverage(window.contig_name, e.begin, e.end + n, coverage_tracks)) continue;
        string unit = e.inserted.empty() ? string(locus.ref + e.begin, e.end - e.begin) : e.inserted;
        // Apply the same scope to direct CIGAR gaps and inferred repeat lengths.
        if (unit.find_first_not_of(unit.front()) == string::npos) continue;
        int shift = 0;
        while (shift < n && locus.ref[e.end + shift] == unit[shift % unit.size()]) ++shift;
        if (shift == n) assess(locus, reads, e, kv.second, cache, groups);
    }
    resolve(locus.ref, groups);
    for (const auto& g : groups) {
        if (!g.selected) continue;
        auto con = stack(locus, g, records, window, read_cache);
        if (!con) continue;
        window.repeat_consensuses.emplace(g.edit, std::move(con));
    }
}
} // namespace repeat_stack

std::shared_ptr<consensus_window_t> build_consensuses(int id, std::shared_ptr<consensus_window_t> window, const hp_mismatch_rate_thresholds_t* hp_mismatch_rate_thresholds) {
    // The sample model is immutable; only calibration-bin lookups outlive this window.
    thread_local hp_tail_quality_table_t quality_cache;
    clip_read_cache_t read_cache(quality_cache, contigs.get_seq(window->contig_name), contigs.get_len(window->contig_name));
    std::deque<bam1_t*> cluster;
    std::deque<bool> used_for_consensus;

    for (size_t i = 0; i < window->reads.size(); i++) {
        bam1_t* read = window->reads[i]->read;
        // The initial cluster is the exact active window left by the preceding task.
        if (i >= window->initial_cluster_size) {
            if (cluster.size() >= 3 && !reads_belong_to_same_cluster(cluster.front(), read)) { // candidate cluster complete
                std::vector<consensus_t*> consensuses = build_full_consensus(window->contig_name, cluster, used_for_consensus, read_cache, hp_mismatch_rate_thresholds);
                for (consensus_t* consensus : consensuses) window->consensuses.emplace_back(consensus);
            }
            while (!cluster.empty() && !reads_belong_to_same_cluster(cluster.front(), read)) {
                if (used_for_consensus.front()) window->reads[window->retired_reads]->used_for_consensus = true;
                window->retired_reads++;
                cluster.pop_front();
                used_for_consensus.pop_front();
            }
        }
        cluster.push_back(read);
        used_for_consensus.push_back(false);
    }

    // Other tasks stop after evicting their last owned cluster; the surviving cluster
    // belongs to the next window and must not be flushed at this artificial boundary.
    if (window->last_window && cluster.size() >= 3) {
        std::vector<consensus_t*> consensuses = build_full_consensus(window->contig_name, cluster, used_for_consensus, read_cache, hp_mismatch_rate_thresholds);
        for (consensus_t* consensus : consensuses) window->consensuses.emplace_back(consensus);
    }
    for (size_t i = 0; i < used_for_consensus.size(); i++) {
        if (used_for_consensus[i]) window->reads[window->retired_reads+i]->used_for_consensus = true;
    }
    // This retry reads the same immutable BAM records. Only the ordinary
    // clustering pass owns the used_for_consensus flags.
    repeat_stack::build(*window, read_cache);
    for (auto& read : window->reads) read->finish_use(window->contig_id, window->contig_name, &read_cache);
    // Completed windows retain only consensus results, not BAM records or read slots.
    std::vector<std::shared_ptr<clip_read_t>>().swap(window->reads);
    return window;
}

void write_consensuses(std::string contig_name, std::string clip_fname,
                       std::vector<consensus_t*>& lc_consensuses, std::vector<consensus_t*>& rc_consensuses,
                       std::vector<consensus_t*>& repeats) {
    std::ofstream clip_fout(clip_fname);

    filter_fully_contained(rc_consensuses);
    filter_fully_contained(lc_consensuses);

    merge_overlapping_clusters(rc_consensuses, stats.read_len/2);
    merge_overlapping_clusters(lc_consensuses, stats.read_len/2);

    filter_poly_g_tail_consensuses(rc_consensuses, contigs.get_seq(contig_name), contigs.get_len(contig_name), config);
    filter_poly_g_tail_consensuses(lc_consensuses, contigs.get_seq(contig_name), contigs.get_len(contig_name), config);

    // Give the ordinary stacks priority at the same per-side ploidy cap.
    filter_poly_g_tail_consensuses(repeats, contigs.get_seq(contig_name), contigs.get_len(contig_name), config);
    std::vector<consensus_t*> extra_left, extra_right;
    route_consensuses(repeats, extra_left, extra_right);
    enforce_max_ploidy(rc_consensuses, 8, extra_right);
    enforce_max_ploidy(lc_consensuses, 8, extra_left);

    if (lc_consensuses.empty() && rc_consensuses.empty()) return;

    std::vector<consensus_t*> all_consensuses;
    all_consensuses.insert(all_consensuses.end(), lc_consensuses.begin(), lc_consensuses.end());
    all_consensuses.insert(all_consensuses.end(), rc_consensuses.begin(), rc_consensuses.end());
    
    std::vector<std::string> consensus_strs;
    for (consensus_t* consensus : all_consensuses) {
        consensus_strs.push_back(consensus->to_string());
        delete consensus;
    }
    std::sort(consensus_strs.begin(), consensus_strs.end());
    for (const std::string& consensus_str : consensus_strs) {
        clip_fout << consensus_str << std::endl;
    }
    clip_fout.close();
}

// Both scanning and contig post-processing can finish last. Claim finalization under
// the support mutex, then build calls and release all evidence outside the lock.
void finish_read_contig(int contig_id, size_t completed_windows, bool scanned) {
    std::unordered_map<std::string, read_sv_support_t> supports;
    {
        std::lock_guard<std::mutex> lock(mtx);
        auto& contig = read_contigs[contig_id];
        contig.pending_windows -= completed_windows;
        contig.scanned |= scanned;
        if (!contig.scanned || contig.pending_windows || contig.finalized) return;
        contig.finalized = true;
        supports.swap(contig.support);
    }
    for (const auto& sv_support : supports) {
        const std::string& sv_str = sv_support.first;
        const read_sv_support_t& support = sv_support.second;
        if (support.count >= 2) { // SV detected by at least 2 reads
            std::string chr, insseq, svtype;
            hts_pos_t start, end;
            size_t pos1 = sv_str.find(':');
            size_t pos2 = sv_str.find(':', pos1+1);
            size_t pos3 = sv_str.find(':', pos2+1);
            size_t pos4 = sv_str.find(':', pos3+1);
            chr = sv_str.substr(0, pos1);
            start = std::stol(sv_str.substr(pos1+1, pos2-pos1-1));
            end = std::stol(sv_str.substr(pos2+1, pos3-pos2-1));
            svtype = sv_str.substr(pos3+1, pos4-pos3-1);
            insseq = sv_str.substr(pos4+1);

            // In high total coverage, require two HQ reads and reject high HQ coverage.
            if (region_touches_excessive_coverage(chr, start, end+1, coverage_tracks)) {
                if (region_touches_excessive_coverage(chr, start, end+1, highmq_coverage_tracks) || support.count_hq < 2) continue;
            }

            if (svtype == "DEL") {
                std::shared_ptr<deletion_t> del = std::make_shared<deletion_t>(chr, start, end, "", nullptr, nullptr, nullptr, nullptr);
                del->source = "READ";
                support.set_aux_variants(*del, contigs.get_seq(chr), contigs.get_len(chr));
                read_contigs[contig_id].svs.push_back(del);
            } else if (svtype == "INS") {
                std::shared_ptr<insertion_t> ins = std::make_shared<insertion_t>(chr, start, end, insseq, nullptr, nullptr, nullptr, nullptr);
                ins->source = "READ";
                support.set_aux_variants(*ins, contigs.get_seq(chr), contigs.get_len(chr));
                read_contigs[contig_id].svs.push_back(ins);
            }
        }
    }
}

int main(int argc, char* argv[]) {
    if (argc != 4) {
        std::cerr << "Usage: clip_consensus_builder <workdir> <reference.fa> <sample>\n";
        return 1;
    }
    workdir = argv[1];
    workspace = workdir + "/workspace";

    std::string reference_fname = argv[2];
    std::string sample_name = argv[3];

    contig_map_t contig_map(workdir);
    read_contigs.resize(contig_map.size());
    config.parse(workdir + "/config.txt");
    stats.parse(workdir + "/stats.txt", config.per_contig_stats);

    contigs.read_fasta_into_map(reference_fname, true, config.threads);
    for (size_t contig_id = 0; contig_id < contig_map.size(); contig_id++) {
        std::string contig_name = contig_map.get_name(contig_id);
        coverage_tracks.emplace(contig_name, read_coarse_coverage(workspace + "/coverage/" + std::to_string(contig_id) + ".bin", contigs.get_len(contig_name), config.coverage_window_size));
        highmq_coverage_tracks.emplace(contig_name, read_coarse_coverage(workspace + "/coverage/" + std::to_string(contig_id) + ".highmq.bin", contigs.get_len(contig_name), config.coverage_window_size));
    }
    hp_tail_quality_model = read_hp_tail_quality_model(workdir + "/hp_3p_tail_error_probabilities.txt");

    hp_mismatch_rate_thresholds_t hp_mismatch_rate_thresholds(workdir);

    const hts_pos_t window_size = 100000;
    const size_t max_cluster_read_visits = 20000;
    const int consensus_workers = config.threads > 1 ? config.threads - 1 : 1;
    const size_t max_pending = 2*size_t(consensus_workers);
    struct contig_windows_t {
        std::vector<std::shared_ptr<consensus_window_t>> windows;
        size_t completed = 0;
        bool all_submitted = false;
    };
    std::vector<contig_windows_t> contig_windows(contig_map.size());
    std::mutex work_mutex;
    std::condition_variable work_cv;
    std::deque<std::shared_ptr<consensus_window_t>> ready_windows, completed_windows;
    std::deque<std::future<void>> postprocessing_futures;
    std::atomic<bool> cancelled{false};
    bool scan_done = false;
    std::exception_ptr failure;
    auto report_failure = [&](std::exception_ptr error) {
        {
            std::lock_guard<std::mutex> lock(work_mutex);
            if (!failure) failure = error;
            cancelled = true;
        }
        work_cv.notify_all();
    };
    size_t pending = 0;
    // Destroy the pool before the queues and failure callback, including on exceptions.
    ctpl::thread_pool thread_pool(consensus_workers);
    auto collect_next = [&]() {
        std::unique_lock<std::mutex> lock(work_mutex);
        work_cv.wait(lock, [&]() { return failure || !completed_windows.empty(); });
        if (failure) std::rethrow_exception(failure);
        std::shared_ptr<consensus_window_t> window = std::move(completed_windows.front());
        completed_windows.pop_front();
        lock.unlock();
        pending--;

        contig_windows_t& results = contig_windows[window->contig_id];
        results.windows[window->window_id] = window;
        results.completed++;
        if (!results.all_submitted || results.completed != results.windows.size()) return;

        if (postprocessing_futures.size() == 2) {
            postprocessing_futures.front().get();
            postprocessing_futures.pop_front();
        }
        // Every window on this contig has finished. Restore the original order for
        // consensus postprocessing; unused reads were handled by their last user.
        std::vector<consensus_t*> lc_consensuses, rc_consensuses, repeats;
        std::map<repeat_stack::edit_t, std::unique_ptr<consensus_t>> best_repeat;
        for (auto& result : results.windows) {
            for (auto& consensus : result->consensuses) {
                if (consensus->left_clipped) lc_consensuses.push_back(consensus.release());
                else rc_consensuses.push_back(consensus.release());
            }
            // The active cluster straddles scheduling boundaries. Keep the
            // strongest stack per shift-normalized edit, in scan order on ties.
            for (auto& entry : result->repeat_consensuses) {
                auto& best = best_repeat[entry.first];
                if (!best || entry.second->reads() > best->reads()) best = std::move(entry.second);
            }
            result.reset();
        }
        for (auto& entry : best_repeat) repeats.push_back(entry.second.release());
        int contig_id = window->contig_id;
        size_t window_count = results.windows.size();
        postprocessing_futures.push_back(thread_pool.push([&, contig_id, window_count](int id, std::string contig_name, std::string clip_fname,
                       std::vector<consensus_t*>& lc_consensuses, std::vector<consensus_t*>& rc_consensuses,
                       std::vector<consensus_t*>& repeats) {
            try {
                write_consensuses(contig_name, clip_fname, lc_consensuses, rc_consensuses, repeats);
                finish_read_contig(contig_id, window_count, false);
            } catch (...) {
                report_failure(std::current_exception());
                throw;
            }
        }, window->contig_name, workspace + "/consensuses/" + std::to_string(window->contig_id) + ".txt",
           std::move(lc_consensuses), std::move(rc_consensuses), std::move(repeats)));
        results.windows.clear();
    };
    auto submit_window = [&](std::shared_ptr<consensus_window_t> window) {
        contig_windows_t& results = contig_windows[window->contig_id];
        window->window_id = results.windows.size();
        results.windows.push_back(nullptr);
        if (window->last_window) results.all_submitted = true;
        // Completed results have separate storage and do not block new work behind
        // a slow earlier window. Bound only work awaiting completion collection.
        if (pending >= max_pending) collect_next();
        pending++;
        thread_pool.push([&, window](int id) {
            try {
                build_consensuses(id, window, &hp_mismatch_rate_thresholds);
                {
                    std::lock_guard<std::mutex> lock(work_mutex);
                    completed_windows.push_back(window);
                }
                work_cv.notify_all();
            } catch (...) {
                report_failure(std::current_exception());
            }
        });
    };
    auto scan_windows = [&](const std::function<bool(std::shared_ptr<consensus_window_t>)>& emit_window) {
        auto emit_counted_window = [&](std::shared_ptr<consensus_window_t> window) {
            {
                std::lock_guard<std::mutex> lock(mtx);
                read_contigs[window->contig_id].pending_windows++;
            }
            return emit_window(std::move(window));
        };
        for (size_t contig_id = 0; contig_id < contig_map.size(); contig_id++) {
            if (cancelled) return;
            std::string contig_name = contig_map.get_name(contig_id);
            std::string sr_bam_fname = workspace + "/sr/" + std::to_string(contig_id) + ".bam";
            std::string hsr_bam_fname = workspace + "/hsr/" + std::to_string(contig_id) + ".bam";
            sync_hts_reader_t sync_reader({sr_bam_fname, hsr_bam_fname}, contig_name, stats.read_len);
            std::shared_ptr<consensus_window_t> window = std::make_shared<consensus_window_t>(contig_id, contig_name, window_size);
            std::deque<std::shared_ptr<clip_read_t>> active_reads;
            bam1_t* read = nullptr;
            while (sync_reader.next_read(read)) {
                std::shared_ptr<clip_read_t> owned_read = std::make_shared<clip_read_t>(read);
                if (cancelled) return;
                if (is_left_clipped(read, config.min_clip_len) && is_right_clipped(read, config.min_clip_len)) continue;
                if (!is_clipped(read, config.min_clip_len) && !is_hidden_split_read(read, config)) continue;

                window->reads.push_back(owned_read);
                owned_read->remaining_uses++;
                if (active_reads.size() >= 3 && !reads_belong_to_same_cluster(active_reads.front()->read, read)) {
                    window->cluster_read_visits += active_reads.size();
                }
                while (!active_reads.empty() && !reads_belong_to_same_cluster(active_reads.front()->read, read)) {
                    active_reads.front()->finish_use(contig_id, contig_name);
                    active_reads.pop_front();
                }
                active_reads.push_back(owned_read);
                hts_pos_t cluster_start = get_unclipped_start(active_reads.front()->read);
                if (cluster_start >= window->end || window->cluster_read_visits >= max_cluster_read_visits) {
                    // Include the triggering read so the worker completes its final cluster,
                    // even beyond either scheduling limit. Carry the surviving cluster intact.
                    if (window->reads.size() > active_reads.size()) {
                        if (!emit_counted_window(window)) return;
                    } else {
                        for (auto& window_read : window->reads) window_read->finish_use(contig_id, contig_name);
                    }
                    // A new window resets the work counter while retaining the 100 kb grid.
                    window = std::make_shared<consensus_window_t>(contig_id, contig_name, (cluster_start/window_size+1)*window_size);
                    window->reads.assign(active_reads.begin(), active_reads.end());
                    for (auto& active_read : active_reads) active_read->remaining_uses++;
                    window->initial_cluster_size = active_reads.size();
                }
            }
            window->last_window = true;
            if (!emit_counted_window(window)) return;
            for (auto& active_read : active_reads) active_read->finish_use(contig_id, contig_name);
            finish_read_contig(contig_id, 0, true);
        }
    };
    std::thread scanner;
    try {
        if (config.threads > 1) {
            scanner = std::thread([&]() {
                try {
                    scan_windows([&](std::shared_ptr<consensus_window_t> window) {
                        std::unique_lock<std::mutex> lock(work_mutex);
                        work_cv.wait(lock, [&]() { return cancelled || ready_windows.size() < max_pending; });
                        if (cancelled) return false;
                        ready_windows.push_back(std::move(window));
                        lock.unlock();
                        work_cv.notify_all();
                        return true;
                    });
                } catch (...) {
                    report_failure(std::current_exception());
                }
                {
                    std::lock_guard<std::mutex> lock(work_mutex);
                    scan_done = true;
                }
                work_cv.notify_all();
            });
            while (true) {
                if (pending >= max_pending) {
                    collect_next();
                    continue;
                }
                std::unique_lock<std::mutex> lock(work_mutex);
                work_cv.wait(lock, [&]() { return failure || scan_done || !ready_windows.empty() || !completed_windows.empty(); });
                if (failure) std::rethrow_exception(failure);
                if (!completed_windows.empty()) {
                    lock.unlock();
                    collect_next();
                    continue;
                }
                if (ready_windows.empty()) break; // Scanning has finished and every window was submitted.
                auto window = std::move(ready_windows.front());
                ready_windows.pop_front();
                lock.unlock();
                work_cv.notify_all();
                submit_window(window);
            }
        } else {
            // Preserve inline scanning and the single consensus worker for low thread counts.
            scan_windows([&](std::shared_ptr<consensus_window_t> window) {
                if (cancelled) return false;
                submit_window(window);
                return true;
            });
        }
        while (pending) collect_next();
    } catch (...) {
        report_failure(std::current_exception());
    }
    if (scanner.joinable()) scanner.join();
    while (!postprocessing_futures.empty()) {
        try {
            postprocessing_futures.front().get();
        } catch (...) {
            report_failure(std::current_exception());
        }
        postprocessing_futures.pop_front();
    }
    thread_pool.stop(true);
    if (failure) std::rethrow_exception(failure);

    std::string full_cmd_fname = workdir + "/cmd.txt";
	std::ifstream full_cmd_fin(full_cmd_fname);
	std::string full_cmd_str;
	std::getline(full_cmd_fin, full_cmd_str);
    
    bcf_hdr_t* sv_vcf_header = generate_vcf_header(contigs, sample_name, config, full_cmd_str);
    std::string sv_vcf_fname = workdir + "/intermediate_results/read_svs.vcf.gz";
    htsFile* sv_vcf_fout = hts_open(sv_vcf_fname.c_str(), "wz");
    if (bcf_hdr_write(sv_vcf_fout, sv_vcf_header) != 0) {
        throw std::runtime_error("Failed to write to " + sv_vcf_fname + ".");
    }

    bcf1_t* sv_vcf_record = bcf_init();
    for (const std::string& contig_name : contigs.ordered_contigs) {
        auto contig_id = contig_map.name_to_id.find(contig_name);
        if (contig_id == contig_map.name_to_id.end()) continue;
        std::vector<std::shared_ptr<sv_t>>& svs = read_contigs[contig_id->second].svs;
        std::sort(svs.begin(), svs.end(), sv_output_order);
        for (const auto& sv : svs) {
            sv2bcf(sv_vcf_header, sv_vcf_record, sv.get(), contigs.get_seq(sv->chr));
            if (bcf_write(sv_vcf_fout, sv_vcf_header, sv_vcf_record) != 0) {
                throw std::runtime_error("Failed to write to " + sv_vcf_fname + ".");
            }
        }
    }

    bcf_close(sv_vcf_fout);
    bcf_destroy(sv_vcf_record);
    bcf_hdr_destroy(sv_vcf_header);
    return 0;
}
