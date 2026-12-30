#ifndef GENOTYPE_H
#define GENOTYPE_H

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

#include "htslib/bgzf.h"
#include "htslib/sam.h"
#include "../libs/ssw_selected.h"
#include "extend_1sr_consensus.h"
#include "region_read_cache.h"
#include "sam_utils.h"
#include "original_bam_score.h"
#include "types.h"
#include "var_utils.h"
#include "vcf_utils.h"

struct hp_mismatch_rate_thresholds_t;
struct hp_stutter_profile_t;
struct hp_stutter_run_t;

void annotate_hp_stutter(open_samFile_t* bam_file, const std::string& contig_name, char* contig_seq, hts_pos_t contig_len, const std::vector<const hp_stutter_run_t*>& runs, const hp_stutter_profile_t& profile, const config_t& config, const stats_t& stats);

constexpr double MIN_EPR = 0.05;
constexpr double CALL_EPR = 0.5;
constexpr hts_pos_t GENOTYPE_CONSENSUS_EXTENSION = 500;

inline void count_exact_junction_reads(sv_t* sv, open_samFile_t* bam_file, char* contig_seq, hts_pos_t contig_len, hts_pos_t start, hts_pos_t end, std::string left, std::string right) {
    sv->sample_info.alt_junction_reads = sv->sample_info.ref_junction_reads = sv_t::sample_info_t::NOT_COMPUTED;
    hts_pos_t longest_allele_len = std::max(hts_pos_t(sv->ins_seq.length()), end-start);
    if (longest_allele_len+24 >= 140 || left.length() < 12 || right.length() < 12 || start < 12 || end+12 > contig_len) return;

    to_uppercase(&left[0]);
    to_uppercase(&right[0]);
    std::string inserted = sv->ins_seq;
    to_uppercase(&inserted[0]);
    if (inserted.find_first_not_of("ACGT") != std::string::npos) return;
    std::string ref_allele(contig_seq+start, end-start);
    to_uppercase(&ref_allele[0]);
    hts_pos_t ref_start = std::max(hts_pos_t(0), start-hts_pos_t(left.length()));
    hts_pos_t ref_end = std::min(contig_len, end+hts_pos_t(right.length()));
    std::string ref_context(contig_seq+ref_start, ref_end-ref_start);
    to_uppercase(&ref_context[0]);
    std::string aux_ref_context = left+ref_allele+right, alt_context = left+inserted+right;

    for (hts_pos_t k = 12; longest_allele_len+2*k < 140 && k <= left.length() && k <= right.length() && start-k >= 0 && end+k <= contig_len; k += 4) {
        std::string alt = left.substr(left.length()-k)+inserted+right.substr(0, k);
        std::string ref(contig_seq+start-k, end-start+2*k);
        to_uppercase(&ref[0]);
        std::string aux_ref = left.substr(left.length()-k)+ref_allele+right.substr(0, k);
        if (ref_context.find(alt) != std::string::npos || aux_ref_context.find(alt) != std::string::npos || alt_context.find(ref) != std::string::npos || alt_context.find(aux_ref) != std::string::npos) continue;

        sv->sample_info.alt_junction_reads = sv->sample_info.ref_junction_reads = 0;
        std::stringstream region;
        region << sv->chr << ":" << std::max(hts_pos_t(1), start) << "-" << end+1;
        region_read_itr_t iter = query_read_region(bam_file, region.str());
        bam1_t* read = bam_init1();
        while (next_region_read(iter, read) >= 0) {
            if (is_unmapped(read) || !is_primary(read) || (read->core.flag & BAM_FDUP)) continue;
            std::string seq = get_sequence(read);
            if (seq.find(alt) != std::string::npos) sv->sample_info.alt_junction_reads++;
            else if (seq.find(ref) != std::string::npos || seq.find(aux_ref) != std::string::npos) sv->sample_info.ref_junction_reads++;
        }
        bam_destroy1(read);
        return;
    }
}

struct alignment_targets_t {
    char* alt_seq = NULL;
    int alt_len = 0;
    std::vector<allele_base_mapping_t> alt_ref_map;
    std::vector<char*> ref_seqs;
    std::vector<int> ref_lens;
    std::vector<hts_pos_t> ref_starts;
    std::vector<char*> aux_ref_seqs;
    std::vector<int> aux_ref_lens;
    std::vector<std::vector<allele_base_mapping_t>> aux_ref_maps;
    std::vector<allele_edit_t> edits;

    // The left flank is alt_seq[0:left_flank_end], while the right flank starts at right_flank_start.
    int left_flank_end = 0, right_flank_start = 0;
    int right_flank_end_offset = 1;
    bool has_left_split = true, has_right_split = true;

    char* left_independent_ref_seq = NULL;
    char* right_independent_ref_seq = NULL;
    int left_independent_ref_len = 0, right_independent_ref_len = 0;
};

inline void append_allele_edits(std::vector<allele_edit_t>& destination, const std::vector<allele_edit_t>& source, int source_begin, int source_end, int destination_begin) {
    for (allele_edit_t edit : source) {
        bool included = edit.alt_begin < edit.alt_end ? source_begin <= edit.alt_begin && edit.alt_end <= source_end : source_begin < edit.alt_begin && edit.alt_begin < source_end;
        if (!included) continue;
        edit.alt_begin += destination_begin-source_begin;
        edit.alt_end += destination_begin-source_begin;
        destination.push_back(edit);
    }
}

inline bool alignment_spans_interval(const StripedSmithWaterman::Alignment& alignment, int begin, int end) {
    return alignment.sw_score > 0 && begin < end && alignment.ref_begin <= begin && alignment.ref_end >= end-1;
}

inline bool alignment_aligns_interval(const StripedSmithWaterman::Alignment& alignment, int begin, int end) {
    if (!alignment_spans_interval(alignment, begin, end)) return false;
    int ref_pos = alignment.ref_begin, covered_until = begin;
    for (uint32_t encoded_op : alignment.cigar) {
        int op = bam_cigar_op(encoded_op), len = bam_cigar_oplen(encoded_op);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            int overlap_begin = std::max(ref_pos, begin), overlap_end = std::min(ref_pos+len, end);
            if (overlap_begin < overlap_end) {
                if (overlap_begin > covered_until) return false;
                covered_until = std::max(covered_until, overlap_end);
            }
        }
        if (bam_cigar_type(op)&2) ref_pos += len;
        if (covered_until >= end) return true;
    }
    return false;
}

inline bool alignment_crosses_breakpoint(const StripedSmithWaterman::Alignment& alignment, int breakpoint) {
    return alignment.sw_score > 0 && alignment.ref_begin < breakpoint && alignment.ref_end >= breakpoint;
}

inline int consensus_alignment_score(const StripedSmithWaterman::Alignment& alignment) {
    if (alignment.sw_score <= 0) return 0;
    return alignment.query_end - alignment.query_begin + 1 - alignment.mismatches;
}

inline int alignment_edit_distance(const StripedSmithWaterman::Alignment& alignment) {
    int distance = 0;
    for (uint32_t encoded_op : alignment.cigar) {
        int op = bam_cigar_op(encoded_op);
        if (op == BAM_CDIFF || op == BAM_CINS || op == BAM_CDEL) distance += bam_cigar_oplen(encoded_op);
    }
    return distance;
}

struct alignment_difference_t {
    hts_pos_t ref_begin, ref_end; // Zero-based, half-open; equal for an insertion.
    std::string ins_seq; // Consensus bases in reference orientation; empty for a deletion.

    alignment_difference_t(hts_pos_t ref_begin, hts_pos_t ref_end, const std::string& ins_seq) : ref_begin(ref_begin), ref_end(ref_end), ins_seq(ins_seq) {}

    bool operator<(const alignment_difference_t& other) const { return std::tie(ref_begin, ref_end, ins_seq) < std::tie(other.ref_begin, other.ref_end, other.ins_seq); }
};

inline std::vector<alignment_difference_t> extract_alignment_differences(const std::string& consensus_seq, const StripedSmithWaterman::Alignment& alignment, const std::vector<allele_base_mapping_t>& mapping) {
    std::vector<alignment_difference_t> differences;
    if (alignment.sw_score <= 0 || alignment.ref_begin < 0 || alignment.query_begin < 0 || mapping.empty()) return differences;
    int ref_pos = alignment.ref_begin, query_pos = alignment.query_begin;
    // The aligner reports =/X operations. query_begin already accounts for leading soft clipping.
    for (uint32_t encoded_op : alignment.cigar) {
        int op = bam_cigar_op(encoded_op), len = bam_cigar_oplen(encoded_op);
        if (op == BAM_CSOFT_CLIP) continue;
        if (op == BAM_CDIFF) {
            for (int i = 0; i < len && ref_pos+i < mapping.size(); i++) {
                const allele_base_mapping_t& base = mapping[ref_pos+i];
                if (base.pos < 0) continue;
                std::string alt_base = consensus_seq.substr(query_pos+i, 1);
                if (base.reverse) rc(alt_base);
                differences.push_back({base.pos, base.pos+1, alt_base});
            }
        } else if (op == BAM_CINS && ref_pos > 0 && ref_pos < mapping.size()) {
            const allele_base_mapping_t& left = mapping[ref_pos-1];
            const allele_base_mapping_t& right = mapping[ref_pos];
            // Both sides must identify the same reference boundary, outside inserted sequence.
            if (left.pos >= 0 && right.pos >= 0 && left.reverse == right.reverse && right.pos == left.pos+(left.reverse ? -1 : 1)) {
                hts_pos_t pos = std::min(left.pos, right.pos)+1;
                std::string ins_seq = consensus_seq.substr(query_pos, len);
                if (left.reverse) rc(ins_seq);
                differences.push_back({pos, pos, ins_seq});
            }
        } else if (op == BAM_CDEL && ref_pos < mapping.size() && len <= mapping.size()-ref_pos) {
            const allele_base_mapping_t& first = mapping[ref_pos];
            bool contiguous = first.pos >= 0;
            for (int i = 1; i < len && contiguous; i++) {
                const allele_base_mapping_t& base = mapping[ref_pos+i];
                contiguous = base.pos >= 0 && base.reverse == first.reverse && base.pos == first.pos+(first.reverse ? -i : i);
            }
            if (contiguous) {
                hts_pos_t last_pos = mapping[ref_pos+len-1].pos;
                differences.push_back({std::min(first.pos, last_pos), std::max(first.pos, last_pos)+1, ""});
            }
        }
        if (bam_cigar_type(op)&1) query_pos += len;
        if (bam_cigar_type(op)&2) ref_pos += len;
    }
    return differences;
}

inline bool alignment_spans_reference_edit(const StripedSmithWaterman::Alignment& alignment, const std::vector<allele_base_mapping_t>& mapping, const allele_edit_t& edit) {
    if (alignment.sw_score <= 0 || alignment.ref_begin < 0) return false;
    bool left = false, right = false;
    int ref_pos = alignment.ref_begin;
    for (uint32_t encoded_op : alignment.cigar) {
        int op = bam_cigar_op(encoded_op), len = bam_cigar_oplen(encoded_op);
        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            for (int i = 0; i < len && ref_pos+i < mapping.size(); i++) {
                hts_pos_t pos = mapping[ref_pos+i].pos;
                if (pos < 0) continue;
                left |= pos < edit.ref_begin;
                right |= pos >= edit.ref_end;
                if (left && right) return true;
            }
        }
        if (bam_cigar_type(op)&2) ref_pos += len;
    }
    return false;
}

inline std::pair<int, int> shared_flanking_clipping(const StripedSmithWaterman::Alignment& alt, const std::vector<allele_base_mapping_t>& alt_map, const StripedSmithWaterman::Alignment& aux, const std::vector<allele_base_mapping_t>& aux_map, const std::vector<allele_edit_t>& edits) {
    if (alt.sw_score <= 0 || aux.sw_score <= 0 || alt.cigar.size() < 2 || aux.cigar.size() < 2) return {0, 0};
    if (alt.ref_begin < 0 || aux.ref_begin < 0 || alt.ref_end < alt.ref_begin || aux.ref_end < aux.ref_begin || alt.ref_end >= alt_map.size() || aux.ref_end >= aux_map.size()) return {0, 0};
    int clips[] = {0, 0};
    for (int end = 0; end < 2; end++) {
        int alt_idx = end ? alt.cigar.size()-1 : 0, aux_idx = end ? aux.cigar.size()-1 : 0;
        if (bam_cigar_op(alt.cigar[alt_idx]) != BAM_CSOFT_CLIP || bam_cigar_op(aux.cigar[aux_idx]) != BAM_CSOFT_CLIP) continue;
        int len = bam_cigar_oplen(alt.cigar[alt_idx]);
        if (len != bam_cigar_oplen(aux.cigar[aux_idx]) || (end ? alt.query_end != aux.query_end : alt.query_begin != aux.query_begin)) continue;
        int alt_op = bam_cigar_op(alt.cigar[alt_idx+(end ? -1 : 1)]), aux_op = bam_cigar_op(aux.cigar[aux_idx+(end ? -1 : 1)]);
        // The base next to the clip must consume both query and target (M, = or X).
        if (!(bam_cigar_type(alt_op)&1) || !(bam_cigar_type(alt_op)&2) || !(bam_cigar_type(aux_op)&1) || !(bam_cigar_type(aux_op)&2)) continue;
        int alt_pos = end ? alt.ref_end : alt.ref_begin, aux_pos = end ? aux.ref_end : aux.ref_begin;
        const allele_base_mapping_t& alt_base = alt_map[alt_pos];
        const allele_base_mapping_t& aux_base = aux_map[aux_pos];
        if (alt_base.pos < 0 || alt_base.pos != aux_base.pos || alt_base.reverse != aux_base.reverse) continue;
        bool outside = true;
        for (const allele_edit_t& edit : edits) {
            if (edit.main_edit && ((edit.alt_begin <= alt_pos && alt_pos < edit.alt_end) || (edit.ref_begin <= alt_base.pos && alt_base.pos < edit.ref_end))) outside = false;
        }
        if (outside) clips[end] = len;
    }
    if (clips[0] == 0 && clips[1] == 0) return {0, 0};
    bool main_edit = false;
    // Partial main alleles have no full main edit, or cannot align both flanks of its ALT interval.
    for (const allele_edit_t& edit : edits) {
        if (!edit.main_edit) continue;
        main_edit = true;
        if (!alignment_crosses_breakpoint(alt, edit.alt_begin) || !alignment_crosses_breakpoint(alt, edit.alt_end)) return {0, 0};
        if (edit.alt_begin < edit.alt_end && !alignment_aligns_interval(alt, edit.alt_begin, edit.alt_end)) return {0, 0};
        if (!alignment_spans_reference_edit(aux, aux_map, edit)) return {0, 0};
    }
    if (!main_edit) return {0, 0};
    return {clips[0], clips[1]};
}

inline int expected_alt_gain(const StripedSmithWaterman::Alignment& alt_alignment, const alignment_targets_t& targets, StripedSmithWaterman::Aligner& aligner) {
    if (targets.alt_seq == NULL || alt_alignment.sw_score <= 0 || alt_alignment.ref_begin < 0 || alt_alignment.ref_end < alt_alignment.ref_begin || alt_alignment.ref_end >= targets.alt_len) return bcf_int32_missing;
    bool has_main_edit = false;
    for (const allele_edit_t& edit : targets.edits) {
        if (!edit.main_edit) continue;
        has_main_edit = true;
        if (edit.alt_begin < 0 || edit.alt_end < edit.alt_begin || !alignment_crosses_breakpoint(alt_alignment, edit.alt_begin) || !alignment_crosses_breakpoint(alt_alignment, edit.alt_end)) return bcf_int32_missing;
    }
    if (!has_main_edit) return bcf_int32_missing;

    // Use the covered ALT template, including target bases opposite gaps in the consensus alignment.
    std::string alt_template(targets.alt_seq+alt_alignment.ref_begin, alt_alignment.ref_end-alt_alignment.ref_begin+1);
    StripedSmithWaterman::Filter with_pos_and_cigar(true, true, 0, 32767);
    int best_aux_score = bcf_int32_missing;
    for (int i = 0; i < targets.aux_ref_seqs.size() && i < targets.aux_ref_lens.size(); i++) {
        if (targets.aux_ref_seqs[i] == NULL || targets.aux_ref_lens[i] <= 0) continue;
        StripedSmithWaterman::Alignment alignment;
        alignment.Clear();
        if (!aligner.AlignConsensus(alt_template.c_str(), targets.aux_ref_seqs[i], targets.aux_ref_lens[i], with_pos_and_cigar, &alignment, 0)) return bcf_int32_missing;
        best_aux_score = std::max(best_aux_score, consensus_alignment_score(alignment));
    }
    return best_aux_score == bcf_int32_missing ? bcf_int32_missing : int(alt_template.length())-best_aux_score;
}

inline consensus_alignment_metrics_t score_consensus_alignment(const std::string& consensus_seq, const alignment_targets_t& targets, StripedSmithWaterman::Aligner& aligner) {
    consensus_alignment_metrics_t metrics;
    metrics.length = consensus_seq.length();

    if (consensus_seq.empty() || targets.alt_seq == NULL || targets.alt_len <= 0) return metrics;

    StripedSmithWaterman::Filter with_pos_and_cigar(true, true, 0, 32767);
    StripedSmithWaterman::Filter score_only(false, false, 0, 32767);

    StripedSmithWaterman::Alignment alt_alignment;
    alt_alignment.Clear();
    aligner.AlignConsensus(consensus_seq.c_str(), targets.alt_seq, targets.alt_len, with_pos_and_cigar, &alt_alignment, 0);
    metrics.alt_score = consensus_alignment_score(alt_alignment);
    metrics.alt_ref_begin = alt_alignment.ref_begin;
    metrics.alt_ref_end = alt_alignment.ref_end;

    if (alt_alignment.sw_score > 0 && alt_alignment.ref_begin >= 0 && alt_alignment.ref_end >= alt_alignment.ref_begin) {
        std::string aligned_alt_seq(targets.alt_seq+alt_alignment.ref_begin, alt_alignment.ref_end-alt_alignment.ref_begin+1);
        int best_local_score = -1, best_local_edit_distance = 0;
        for (int i = 0; i < targets.ref_seqs.size() && i < targets.ref_lens.size(); i++) {
            if (targets.ref_seqs[i] == NULL || targets.ref_lens[i] <= 0) continue;
            StripedSmithWaterman::Alignment local_ref_alignment;
            local_ref_alignment.Clear();
            aligner.AlignConsensus(aligned_alt_seq.c_str(), targets.ref_seqs[i], targets.ref_lens[i], with_pos_and_cigar, &local_ref_alignment, 0);
            int local_edit_distance = alignment_edit_distance(local_ref_alignment);
            if (local_ref_alignment.sw_score > best_local_score || (local_ref_alignment.sw_score == best_local_score && local_edit_distance < best_local_edit_distance)) {
                best_local_score = local_ref_alignment.sw_score;
                best_local_edit_distance = local_edit_distance;
            }
        }
        if (best_local_score >= 0) metrics.local_alt_ref_edit_distance = best_local_edit_distance;
    }

    StripedSmithWaterman::Alignment best_ref_alignment;
    best_ref_alignment.Clear();
    int best_ref_idx = -1;
    for (int i = 0; i < targets.ref_seqs.size() && i < targets.ref_lens.size(); i++) {
        if (targets.ref_seqs[i] == NULL || targets.ref_lens[i] <= 0) continue;
        StripedSmithWaterman::Alignment ref_alignment;
        ref_alignment.Clear();
        aligner.AlignConsensus(consensus_seq.c_str(), targets.ref_seqs[i], targets.ref_lens[i], with_pos_and_cigar, &ref_alignment, 0);
        int ref_score = consensus_alignment_score(ref_alignment);
        if (best_ref_idx == -1 || ref_score > metrics.ref_score) {
            metrics.ref_score = ref_score;
            best_ref_alignment = ref_alignment;
            best_ref_idx = i;
        }
    }

    std::set<alignment_difference_t> aux_differences;
    int left_clip = 0, right_clip = 0;
    for (int i = 0; i < targets.aux_ref_seqs.size() && i < targets.aux_ref_lens.size(); i++) {
        if (targets.aux_ref_seqs[i] == NULL || targets.aux_ref_lens[i] <= 0) continue;
        StripedSmithWaterman::Alignment aux_ref_alignment;
        aux_ref_alignment.Clear();
        aligner.AlignConsensus(consensus_seq.c_str(), targets.aux_ref_seqs[i], targets.aux_ref_lens[i], with_pos_and_cigar, &aux_ref_alignment, 0);
        metrics.aux_ref_score = std::max(metrics.aux_ref_score, consensus_alignment_score(aux_ref_alignment));
        if (i < targets.aux_ref_maps.size()) {
            std::vector<alignment_difference_t> differences = extract_alignment_differences(consensus_seq, aux_ref_alignment, targets.aux_ref_maps[i]);
            aux_differences.insert(differences.begin(), differences.end());
            auto clips = shared_flanking_clipping(alt_alignment, targets.alt_ref_map, aux_ref_alignment, targets.aux_ref_maps[i], targets.edits);
            left_clip = std::max(left_clip, clips.first);
            right_clip = std::max(right_clip, clips.second);
        }
    }
    for (const alignment_difference_t& difference : extract_alignment_differences(consensus_seq, alt_alignment, targets.alt_ref_map)) {
        // Erase matched differences so each reference-coordinate difference contributes only once.
        if (aux_differences.erase(difference)) metrics.inferred_missing_aux += std::max(difference.ref_end-difference.ref_begin, hts_pos_t(difference.ins_seq.length()));
    }
    metrics.inferred_missing_aux += left_clip+right_clip;

    if (best_ref_idx >= 0 && best_ref_idx < targets.ref_starts.size()) {
        hts_pos_t ref_start = targets.ref_starts[best_ref_idx];
        for (const allele_edit_t& edit : targets.edits) {
            int ref_begin = edit.ref_begin-ref_start, ref_end = edit.ref_end-ref_start;
            bool alt_covered, ref_covered;
            if (edit.kind == allele_edit_kind_t::SNP) {
                alt_covered = alignment_aligns_interval(alt_alignment, edit.alt_begin, edit.alt_end);
                ref_covered = alignment_aligns_interval(best_ref_alignment, ref_begin, ref_end);
            } else {
                alt_covered = edit.alt_begin < edit.alt_end ? alignment_aligns_interval(alt_alignment, edit.alt_begin, edit.alt_end) : alignment_crosses_breakpoint(alt_alignment, edit.alt_begin);
                ref_covered = edit.ref_begin < edit.ref_end ? alignment_spans_interval(best_ref_alignment, ref_begin, ref_end) : alignment_crosses_breakpoint(best_ref_alignment, ref_begin);
            }
            if (alt_covered && ref_covered) {
                metrics.covered_edit_distance += edit.distance;
                if (edit.main_edit) metrics.main_edit_covered = true;
            }
        }
    }

    int left_ref_len = targets.has_left_split ? std::max(0, targets.left_flank_end-alt_alignment.ref_begin) : 0;
    int right_ref_len = targets.has_right_split ? std::max(0, alt_alignment.ref_end+targets.right_flank_end_offset-targets.right_flank_start) : 0;
    auto left = targets.has_left_split ? find_aln_prefix_score(alt_alignment.cigar, left_ref_len, 1, -4, -6, -1, true) : std::make_pair(0, 0);
    auto right = targets.has_right_split ? find_aln_suffix_score(alt_alignment.cigar, right_ref_len, 1, -4, -6, -1, true) : std::make_pair(0, 0);
    metrics.split_ref_lengths = {{left_ref_len, right_ref_len}};
    metrics.split_sizes = {{left.second, right.second}};
    metrics.split_scores = {{left.first, right.first}};

    if (left.second > 0 && targets.left_independent_ref_seq != NULL && targets.left_independent_ref_len > 0) {
        StripedSmithWaterman::Alignment alignment;
        alignment.Clear();
        const std::string query = consensus_seq.substr(0, left.second);
        aligner.Align(query.c_str(), targets.left_independent_ref_seq, targets.left_independent_ref_len, score_only, &alignment, 0);
        metrics.independent_ref_scores[0] = alignment.sw_score;
    }

    if (right.second > 0 && targets.right_independent_ref_seq != NULL && targets.right_independent_ref_len > 0) {
        StripedSmithWaterman::Alignment alignment;
        alignment.Clear();
        const std::string query = consensus_seq.substr(consensus_seq.length()-right.second);
        aligner.Align(query.c_str(), targets.right_independent_ref_seq, targets.right_independent_ref_len, score_only, &alignment, 0);
        metrics.independent_ref_scores[1] = alignment.sw_score;
    }

    metrics.expected_alt_gain = expected_alt_gain(alt_alignment, targets, aligner);
    return metrics;
}

// query and reference must be NUL-terminated. strstr uses the terminator to
// bound its search; reference_len is still used to validate that the returned
// match lies within the requested reference interval.
inline StripedSmithWaterman::Alignment align_fast(StripedSmithWaterman::Aligner& aligner, const char* query, const char* reference, int reference_len, 
    const StripedSmithWaterman::Filter& filter, bool require_exact_match = false) {

    StripedSmithWaterman::Alignment alignment;
    alignment.Clear();

    if (query == nullptr || reference == nullptr || reference_len <= 0) {
        return alignment;
    }

    const int query_len = std::strlen(query);
    if (query_len > 0 && query_len <= reference_len &&
            std::strspn(query, "ACGT") == static_cast<size_t>(query_len)) {
        const char* match = std::strstr(reference, query);
        if (match != nullptr && match - reference + query_len <= reference_len) {
            const int ref_begin = match - reference;
            alignment.sw_score = query_len; // Genotyping aligners use match_score = 1.
            alignment.sw_score_next_best = 0;
            alignment.ref_end = ref_begin + query_len - 1;
            alignment.query_end = query_len - 1;
            alignment.ref_end_next_best = -1;
            alignment.mismatches = 0;

            if (filter.report_begin_position || filter.report_cigar) {
                alignment.ref_begin = ref_begin;
                alignment.query_begin = 0;
            } else {
                alignment.ref_begin = -1;
                alignment.query_begin = -1;
            }

            if (filter.report_cigar && alignment.sw_score >= filter.score_filter &&
                    query_len - 1 <= filter.distance_filter) {
                alignment.cigar.push_back(bam_cigar_gen(query_len, BAM_CEQUAL));
                alignment.cigar_string = std::to_string(query_len) + "=";
            }
            return alignment;
        }
    }

    if (!require_exact_match) {
        aligner.Align(query, reference, reference_len, filter, &alignment, 0);
    }
    return alignment;
}

std::string remove_svid_dup_suffix(const std::string& sv_id) {
    if (sv_id.size() > 4 && sv_id.substr(sv_id.size()-4) == "_DUP") {
        return sv_id.substr(0, sv_id.size()-4);
    }
    return sv_id;
}

inline bool mapped_interchrom_pair(const bam1_t* b) {
    return (b->core.flag & BAM_FPAIRED) && !(b->core.flag & (BAM_FUNMAP | BAM_FMUNMAP))
        && b->core.tid >= 0 && b->core.mtid >= 0 && b->core.tid != b->core.mtid;
}

struct bp_support_read_t {
    std::string read_name;
    int64_t mapq, mate_mapq;
    std::string seq;
    bool mate_is_reverse, mate_on_other_contig;
    hts_pos_t mate_pos;
    hts_pos_t mate_endpos;
    bool is_first_in_pair;

    bp_support_read_t() : mapq(0), mate_mapq(0), mate_is_reverse(false), mate_on_other_contig(false), mate_pos(-1), mate_endpos(-1), is_first_in_pair(false) {}

    explicit bp_support_read_t(bam1_t* read) :
        read_name(bam_get_qname(read)),
        mapq(read->core.qual),
        mate_mapq(get_mq(read)),
        seq(get_sequence(read)),
        mate_is_reverse(mapped_interchrom_pair(read) ? !bam_is_rev(read) : bam_is_mrev(read)),
        mate_on_other_contig(mapped_interchrom_pair(read)),
        mate_pos(read->core.mpos),
        mate_endpos(get_mate_endpos(read)),
        is_first_in_pair(is_first_read(read))
     {}
};


std::string read_name_with_suffix(const bp_support_read_t& read) {
    return read.read_name + (read.is_first_in_pair ? "/1" : "/2");
}
std::string read_name_with_suffix(bam1_t* read) {
    return std::string(bam_get_qname(read)) + ((is_first_read(read)) ? "/1" : "/2");
}

// Compressed text file to which many threads add lines.
class evidence_file_t {
    static const size_t MAX_PENDING_BYTES = 1<<20;
    std::string fname, pending;
    std::mutex pending_mtx, file_mtx;

    void append(const std::string& lines) {
        std::lock_guard<std::mutex> lock(file_mtx);
        BGZF* file = bgzf_open(fname.c_str(), "a1");
        if (!file) throw std::runtime_error("Unable to open file " + fname + ".");
        bool written = bgzf_write(file, lines.data(), lines.length()) == ssize_t(lines.length());
        if (bgzf_close(file) != 0 || !written) throw std::runtime_error("Failed to write " + fname + ".");
    }

public:
    explicit evidence_file_t(const std::string& fname) : fname(fname) {}

    void add(const std::string& lines) {
        std::string full;
        {
            std::lock_guard<std::mutex> lock(pending_mtx);
            pending += lines;
            if (pending.length() < MAX_PENDING_BYTES) return;
            full.swap(pending);
        }
        append(full);
    }

    void close() {
        if (!pending.empty()) append(pending);
        pending.clear();
    }
};

// Reads a compressed text file as a stream.
class evidence_istream_t : private std::streambuf, public std::istream {
    std::string fname;
    std::unique_ptr<BGZF, int(*)(BGZF*)> file;
    std::vector<char> buffer;

    int underflow() override {
        ssize_t len = bgzf_read(file.get(), buffer.data(), buffer.size());
        if (len < 0) throw std::runtime_error("Failed to read " + fname + ".");
        if (len == 0) return EOF;
        setg(buffer.data(), buffer.data(), buffer.data()+len);
        return (unsigned char) buffer[0];
    }

public:
    explicit evidence_istream_t(const std::string& fname) : std::istream(static_cast<std::streambuf*>(this)), fname(fname), file(bgzf_open(fname.c_str(), "r"), &bgzf_close), buffer(1<<16) {
        if (!file) throw std::runtime_error("Unable to open file " + fname + ".");
        exceptions(std::ios::badbit); // Let the errors of underflow through.
    }
};

struct evidence_logger_t {

    std::string alt_reads_association_dir;
    const contig_map_t& contig_map;
    std::unordered_map<std::string, std::unique_ptr<evidence_file_t>> files;
    std::mutex mtx;

    evidence_logger_t(const std::string& alt_reads_association_dir, const contig_map_t& contig_map) : alt_reads_association_dir(alt_reads_association_dir), contig_map(contig_map) {}

    evidence_file_t& get_reads_association_file(const std::string& chr, const std::string& suffix) {
        // Use contig numbers because contig names may contain characters forbidden in filenames.
        std::string fname = alt_reads_association_dir + "/" + std::to_string(contig_map.name_to_id.at(chr)) + suffix + ".txt.gz";
        std::lock_guard<std::mutex> lock(mtx);
        std::unique_ptr<evidence_file_t>& file = files[fname];
        if (!file) file.reset(new evidence_file_t(fname));
        return *file;
    }

    void close() {
        for (auto& file : files) file.second->close();
    }

    void log_reads_associations(const std::string& chr, std::string sv_id, int bp_n, std::vector<std::shared_ptr<bam1_t>>& reads, std::vector<int>& scores, std::vector<int>& positions, int alt_idx = -1) {
        if (reads.empty()) return;
        std::ostringstream alt_reads_to_sv_associations;
        for (size_t i = 0; i < reads.size(); i++) {
            alt_reads_to_sv_associations << sv_id << " " << bp_n << " " << read_name_with_suffix(reads[i].get()) << " " << scores[i] << " " << positions[i] << " " << alt_idx << '\n';
        }
        get_reads_association_file(chr, ".alt").add(alt_reads_to_sv_associations.str());
    }
    void log_reads_associations(const std::string& chr, std::string sv_id, int bp_n, std::vector<bp_support_read_t>& reads, std::vector<int>& scores, std::vector<int>& positions, int alt_idx = -1) {
        if (reads.empty()) return;
        std::ostringstream alt_reads_to_sv_associations;
        for (size_t i = 0; i < reads.size(); i++) {
            alt_reads_to_sv_associations << sv_id << " " << bp_n << " " << read_name_with_suffix(reads[i]) << " " << scores[i] << " " << positions[i] << " " << alt_idx << '\n';
        }
        get_reads_association_file(chr, ".alt").add(alt_reads_to_sv_associations.str());
    }

    void log_ref_reads_associations(const std::string& chr, const std::string& sv_id, int bp_n, const std::vector<std::shared_ptr<bam1_t>>& reads) {
        if (reads.empty()) return;
        std::ostringstream ref_reads_to_sv_associations;
        for (const std::shared_ptr<bam1_t>& read : reads) ref_reads_to_sv_associations << read_name_with_suffix(read.get()) << " " << sv_id << " " << bp_n << '\n';
        get_reads_association_file(chr, ".ref").add(ref_reads_to_sv_associations.str());
    }

    void log_ref_reads_associations(const std::string& chr, const std::string& sv_id, int bp_n, const std::vector<bp_support_read_t>& reads) {
        if (reads.empty()) return;
        std::ostringstream ref_reads_to_sv_associations;
        for (const bp_support_read_t& read : reads) ref_reads_to_sv_associations << read_name_with_suffix(read) << " " << sv_id << " " << bp_n << '\n';
        get_reads_association_file(chr, ".ref").add(ref_reads_to_sv_associations.str());
    }

    void log_er_reads_associations(const std::string& chr, const std::string& sv_id, const std::vector<std::string>& read_names) {
        if (read_names.empty()) return;
        std::ostringstream er_reads_to_sv_associations;
        for (const std::string& read_name : read_names) er_reads_to_sv_associations << read_name << " " << sv_id << '\n';
        get_reads_association_file(chr, ".er").add(er_reads_to_sv_associations.str());
    }

    evidence_logger_t(const evidence_logger_t&) = delete;
    evidence_logger_t& operator=(const evidence_logger_t&) = delete;
};

enum class evidence_mode_t {
    CACHED,
    REASSIGN
};

inline bool reassigns_evidence(evidence_mode_t evidence_mode) {
    return evidence_mode == evidence_mode_t::REASSIGN;
}

inline int read_assignment_draw(int seed, const std::string& chr, const std::string& read_name, int total_U) {
    // FNV-1a-64 over the seed modulo 2^64, then each string's byte length and
    // bytes (including the mate suffix). Integers use eight little-endian bytes;
    // length prefixes keep chromosome/read boundaries unambiguous.
    uint64_t state = 14695981039346656037ULL;
    auto hash_uint64 = [&](uint64_t value) {
        for (int i = 0; i < 8; i++) {
            state = (state ^ (value & 0xff)) * 1099511628211ULL;
            value >>= 8;
        }
    };
    hash_uint64(static_cast<uint64_t>(seed));
    for (const std::string* part : {&chr, &read_name}) {
        hash_uint64(part->size());
        for (unsigned char byte : *part) state = (state ^ byte) * 1099511628211ULL;
    }

    // SplitMix64, with all arithmetic modulo 2^64. Reject the first 2^64 %
    // total_U values so the accepted range has equal counts of every residue.
    // total_U is positive here; retries advance only this read's local state.
    uint64_t bound = total_U, threshold = -bound % bound, draw;
    do {
        state += 0x9e3779b97f4a7c15ULL;
        draw = state;
        draw = (draw ^ (draw >> 30)) * 0xbf58476d1ce4e5b9ULL;
        draw = (draw ^ (draw >> 27)) * 0x94d049bb133111ebULL;
        draw ^= draw >> 31;
    } while (draw < threshold);
    return static_cast<int>(draw % bound) + 1;
}

inline bool reported_alleles_overlap(const sv_t* a, const sv_t* b) {
    if (a->chr != b->chr) return false;
    hts_pos_t shared_beg = std::max(a->start, b->start), shared_end = std::min(a->end, b->end);
    // A span shares bases across a positive interval. An insertion occupies one interbase point.
    return shared_beg < shared_end || (shared_beg == shared_end && (a->start == a->end || b->start == b->end));
}

inline bool same_resolved_reported_edit(sv_t* a, sv_t* b) {
    // Compare the reported fields of unique_key(false) for indels.
    if (a->imprecise || b->imprecise || a->chr != b->chr || a->start != b->start || a->end != b->end) return false;
    if (a->ins_seq != b->ins_seq || a->incomplete_ins_seq()) return false;
    const std::string type = a->svtype();
    return type == b->svtype() && (type != "INS" || !a->ins_seq.empty());
}

struct evidence_map_t {
    struct read_alt_association_t {
        sv_t* sv;
        int bp;
        int pos;
        int alt_idx;
        int score;
        bool cached_owner = true;
        bool eligible = true; // Eligibility to disqualify REF support before ownership selection.
        bool in_winning_tier = false;

        read_alt_association_t(sv_t* sv, int bp, int pos, int alt_idx, int score) : sv(sv), bp(bp), pos(pos), alt_idx(alt_idx), score(score) {}
    };

    struct read_alt_associations_t {
        std::vector<read_alt_association_t> associations;
        int max_score = std::numeric_limits<int>::min();
        bool consistent = false;
        bool hq = false;
        bool exact = false;
    };

    struct read_ref_association_t {
        sv_t* sv;
        int bp;

        read_ref_association_t(sv_t* sv, int bp) : sv(sv), bp(bp) {}
    };

    struct read_assignment_t {
        int hpid;
        // Singleton HPIDs derive their sole VID from vid_idxs_by_hpid. Multi-VID
        // HPIDs reference one shared, interned winning set.
        uint32_t vid_set_idx;

        read_assignment_t() : hpid(0), vid_set_idx(std::numeric_limits<uint32_t>::max()) {}
        read_assignment_t(int hpid, uint32_t vid_set_idx) : hpid(hpid), vid_set_idx(vid_set_idx) {}
    };

    std::unordered_map<std::string, read_assignment_t> read_assignments;
    // Cached pass-1 sharing bookkeeping stays separate so owner annotations
    // preserve the existing ALT/REF membership rules.
    std::unordered_map<std::string, std::vector<read_assignment_t>> read_sharing_owners;
    std::unordered_map<std::string, read_alt_associations_t> read_alt_associations;
    std::unordered_map<std::string, std::vector<read_ref_association_t>> read_ref_associations;
    std::unordered_map<std::string, std::vector<sv_t*>> read_er_associations;
    std::unordered_map<std::string, uint32_t> sv_id_to_idx;
    std::vector<std::string> sv_id_by_idx;
    std::unordered_map<int, std::vector<uint32_t>> vid_idxs_by_hpid;
    std::vector<std::vector<uint32_t>> interned_vid_sets;

    std::mutex other_read_support_mtx;

    evidence_map_t() {}

    void load(const std::string& chr, const std::string& alt_reads_association_fname, const std::string& ref_reads_association_fname, const std::string& er_reads_association_fname, const std::vector<sv_t*>& svs, config_t& config, bool resolve_assignments, const std::function<void(evidence_map_t&)>& validate_aux_contexts = {}) {
        read_assignments.clear();
        read_sharing_owners.clear();
        read_alt_associations.clear();
        read_ref_associations.clear();
        read_er_associations.clear();
        sv_id_to_idx.clear();
        sv_id_by_idx.clear();
        vid_idxs_by_hpid.clear();
        interned_vid_sets.clear();
        std::unordered_map<std::string, float> sv_epr_map;
        std::unordered_map<std::string, int> sv_hpid_map;
        std::unordered_map<int, std::unordered_map<std::string, float>> hpid_atom_epr_map;
        std::unordered_map<int, float> hpid_mean_epr_map;
        std::unordered_map<std::string, sv_t*> sv_by_exact_id;
        for (sv_t* sv : svs) {
            sv->sample_info.reset_other_read_support();
            sv_by_exact_id[sv->id] = sv;
            std::string id = remove_svid_dup_suffix(sv->id);
            sv_hpid_map[id] = sv->hpid;
            if (resolve_assignments) {
                sv_epr_map[id] = sv->sample_info.epr;
                auto& atom_eprs = hpid_atom_epr_map[sv->hpid];
                atom_eprs[id] = std::max(atom_eprs[id], sv->sample_info.epr);
            }
        }
        for (const auto& entry : hpid_atom_epr_map) {
            float total_epr = 0;
            for (const auto& atom : entry.second) total_epr += atom.second;
            hpid_mean_epr_map[entry.first] = total_epr/entry.second.size();
        }

        for (const auto& entry : sv_hpid_map) {
            uint32_t vid_idx = sv_id_by_idx.size();
            sv_id_to_idx.emplace(entry.first, vid_idx);
            sv_id_by_idx.push_back(entry.first);
            vid_idxs_by_hpid[entry.second].push_back(vid_idx);
        }
        for (auto& entry : vid_idxs_by_hpid) std::sort(entry.second.begin(), entry.second.end());

        std::map<std::vector<uint32_t>, uint32_t> vid_set_to_idx;
        auto intern_vid_set = [&](std::vector<uint32_t> vid_idxs) {
            std::sort(vid_idxs.begin(), vid_idxs.end());
            vid_idxs.erase(std::unique(vid_idxs.begin(), vid_idxs.end()), vid_idxs.end());
            auto existing = vid_set_to_idx.find(vid_idxs);
            if (existing != vid_set_to_idx.end()) return existing->second;
            uint32_t set_idx = interned_vid_sets.size();
            interned_vid_sets.push_back(vid_idxs);
            vid_set_to_idx.emplace(std::move(vid_idxs), set_idx);
            return set_idx;
        };

        std::string sv_id, read_name;
        int bp, score, pos, alt_idx;

        if (!ref_reads_association_fname.empty()) {
            evidence_istream_t ref_reads_association_fin(ref_reads_association_fname);
            while (ref_reads_association_fin >> read_name >> sv_id >> bp) read_ref_associations[read_name].push_back(read_ref_association_t(sv_by_exact_id.at(sv_id), bp));
        }

        if (!er_reads_association_fname.empty()) {
            evidence_istream_t er_reads_association_fin(er_reads_association_fname);
            while (er_reads_association_fin >> read_name >> sv_id) read_er_associations[read_name].push_back(sv_by_exact_id.at(sv_id));
        }

        if (alt_reads_association_fname.empty()) return;
        evidence_istream_t alt_reads_association_fin(alt_reads_association_fname);

        struct best_assoc_t {
            bool passes_min_epr;
            int score;
            bool unique;
            int hpid;
            std::vector<int> hpids;

            best_assoc_t() : passes_min_epr(false), score(0), unique(true), hpid(0), hpids() {}
            best_assoc_t(bool passes_min_epr, int score, int hpid) :
                passes_min_epr(passes_min_epr), score(score), unique(true), hpid(hpid), hpids{hpid} {}
        };

        // fields are: whether the best association passes MIN_EPR, score of
        // the best association found within that EPR class, whether the
        // association is unique or not, hpid of that association, and all hpids
        // with that best EPR class and score
        // note that unique means that there is a single best association to a HPID
        std::unordered_map<std::string, best_assoc_t> read_to_best_assoc_map;

        // ALT rows are grouped by exact SV ID; resolve the shared fields once per group.
        std::string last_sv_id;
        sv_t* last_sv = NULL;
        bool passes_min_epr = false;
        int hpid = 0;

        // For each read, find the best association. Furthermore, flag reads that have a "best" association to multiple SVs
        while (alt_reads_association_fin >> sv_id >> bp >> read_name >> score >> pos >> alt_idx) {
            if (sv_id != last_sv_id) {
                last_sv_id = sv_id;
                last_sv = sv_by_exact_id.at(sv_id);
                if (resolve_assignments) {
                    std::string id = remove_svid_dup_suffix(sv_id);
                    passes_min_epr = sv_epr_map[id] >= MIN_EPR;
                    hpid = sv_hpid_map[id];
                }
            }
            read_alt_associations_t& read_associations = read_alt_associations[read_name];
            read_associations.associations.push_back(read_alt_association_t(last_sv, bp, pos, alt_idx, score));
            if (score > read_associations.max_score) read_associations.max_score = score;
            if (!resolve_assignments) continue;
            read_associations.associations.back().eligible = passes_min_epr;
            if (!read_to_best_assoc_map.count(read_name)) {
                read_to_best_assoc_map[read_name] = best_assoc_t(passes_min_epr, score, hpid);
            } else {
                best_assoc_t& curr_best_assoc = read_to_best_assoc_map[read_name];
                if (passes_min_epr > curr_best_assoc.passes_min_epr || 
                    (passes_min_epr == curr_best_assoc.passes_min_epr && score > curr_best_assoc.score)) {
                    curr_best_assoc.passes_min_epr = passes_min_epr;
                    curr_best_assoc.score = score;
                    curr_best_assoc.hpid = hpid;
                    curr_best_assoc.unique = true;
                    curr_best_assoc.hpids.clear();
                    curr_best_assoc.hpids.push_back(hpid);
                } else if (passes_min_epr == curr_best_assoc.passes_min_epr && score == curr_best_assoc.score && hpid != curr_best_assoc.hpid) {
                    curr_best_assoc.unique = false;
                    if (std::find(curr_best_assoc.hpids.begin(), curr_best_assoc.hpids.end(), hpid) == curr_best_assoc.hpids.end()) curr_best_assoc.hpids.push_back(hpid);
                }
            }
        }

        // Pass-1 sharing owners are all haplotypes tied at the surviving global maximum ALT score, independently of EPR.
        // They retain their ALT memberships and can jointly contribute sharing evidence to losing haplotypes.
        if (!resolve_assignments) {
            // The removable AUX validator only excludes contexts; ordinary ownership selects the remaining score ties.
            if (validate_aux_contexts) validate_aux_contexts(*this);
            for (auto& entry : read_alt_associations) {
                entry.second.max_score = std::numeric_limits<int>::min();
                for (const read_alt_association_t& association : entry.second.associations) {
                    if (association.cached_owner) entry.second.max_score = std::max(entry.second.max_score, association.score);
                }
                std::map<int, std::vector<uint32_t>> winning_vid_idxs_by_hpid;
                for (read_alt_association_t& association : entry.second.associations) {
                    association.eligible = association.cached_owner;
                    association.cached_owner = association.cached_owner && association.score == entry.second.max_score;
                    if (!association.cached_owner) continue;
                    association.in_winning_tier = true;
                    winning_vid_idxs_by_hpid[association.sv->hpid].push_back(sv_id_to_idx.at(remove_svid_dup_suffix(association.sv->id)));
                }
                for (auto& owner : winning_vid_idxs_by_hpid) {
                    // Keep only each owner's winning VIDs, excluding its lower-scoring variants.
                    uint32_t vid_set_idx = std::numeric_limits<uint32_t>::max();
                    if (vid_idxs_by_hpid.at(owner.first).size() > 1) vid_set_idx = intern_vid_set(std::move(owner.second));
                    read_sharing_owners[entry.first].push_back(read_assignment_t(owner.first, vid_set_idx));
                }
            }
            count_raw_other_read_support();
            return;
        }

        // Now, for each SV, we calculate U, the number of reads with a unique best
        // association to that SV.
        // Then, we assign reads as follows:
        // - we assign each read with a unique best association to that SV
        // - when a read has multiple equally good best associations, we keep the best two
        //   by whether they pass MIN_EPR, whether they were called in pass 1, U, then mean atom EPR.
        //   If the candidates agree on both EPR thresholds, we draw in proportion to U,
        //   treating U below 3 as zero and using mean atom EPR when both are zero.
        // The pass-1 call priority keeps ambiguous reads with accepted haplotypes.

        using sv_with_bp_t = std::pair<std::string, int>;
        std::unordered_map<int, int> hpid_to_U_map;
        for (const auto& kv : read_to_best_assoc_map) {
            const best_assoc_t& best_assoc = kv.second;
            if (best_assoc.unique) {
                hpid_to_U_map[best_assoc.hpid] += 1;
            }
        }
        std::unordered_map<std::string, std::vector<sv_with_bp_t>> read_to_multiple_svs; // only for reads with multiple best associations
        // Only multi-VID HPIDs need a temporary per-read VID collection. For a
        // singleton HPID the VID is derived from the HPID without per-read storage.
        std::unordered_map<std::string, std::vector<uint32_t>> unique_read_vid_idxs;
        for (auto& read_associations : read_alt_associations) {
            const std::string& read_name = read_associations.first;
            const best_assoc_t& best_assoc = read_to_best_assoc_map.at(read_name);
            for (read_alt_association_t& association : read_associations.second.associations) {
                sv_id = remove_svid_dup_suffix(association.sv->id);
                association.in_winning_tier = association.eligible == best_assoc.passes_min_epr && association.score == best_assoc.score;
                if (association.in_winning_tier) {
                    if (best_assoc.unique) {
                        int hpid = sv_hpid_map[sv_id];
                        read_assignments[read_name] = read_assignment_t(hpid, std::numeric_limits<uint32_t>::max());
                        if (vid_idxs_by_hpid[hpid].size() > 1) {
                            unique_read_vid_idxs[read_name].push_back(sv_id_to_idx.at(sv_id));
                        }
                    } else {
                        read_to_multiple_svs[read_name].push_back({sv_id, association.bp});
                    }
                }
            }
        }
        for (auto& entry : unique_read_vid_idxs) {
            read_assignments[entry.first].vid_set_idx = intern_vid_set(std::move(entry.second));
        }
        unique_read_vid_idxs.clear();

        // Now, assign non-uniquely assigned reads
        std::vector<std::string> read_names_with_multiple_svs;
        read_names_with_multiple_svs.reserve(read_to_multiple_svs.size());
        for (const auto& kv : read_to_multiple_svs) {
            read_names_with_multiple_svs.push_back(kv.first);
        }
        std::sort(read_names_with_multiple_svs.begin(), read_names_with_multiple_svs.end());
        for (const std::string& read_name : read_names_with_multiple_svs) {
            std::vector<sv_with_bp_t>& sv_w_bps = read_to_multiple_svs[read_name];
            std::sort(sv_w_bps.begin(), sv_w_bps.end());
            // Find top two SVs, prioritizing those that pass MIN_EPR, then pass-1 calls, then U, then mean atom EPR.
            std::vector<std::pair<std::tuple<bool, bool, int, float>, sv_with_bp_t>> sv_U_vec;
            for (const auto& sv_w_bp : sv_w_bps) {
                int hpid = sv_hpid_map[sv_w_bp.first];
                int U = hpid_to_U_map[hpid];
                float epr = sv_epr_map[sv_w_bp.first];
                bool passes_min_epr = epr >= MIN_EPR;
                bool called_in_pass1 = epr >= CALL_EPR;
                float ranking_epr = hpid_mean_epr_map[hpid];
                sv_U_vec.push_back({{passes_min_epr, called_in_pass1, U, ranking_epr}, sv_w_bp});
            }
            std::sort(sv_U_vec.begin(), sv_U_vec.end(), std::greater<std::pair<std::tuple<bool, bool, int, float>, sv_with_bp_t>>());
            sv_with_bp_t sv1 = sv_U_vec[0].second;

            // pick best SV that has a different HPID than sv1 (if any)
            size_t sv2_idx = 1;
            while (sv2_idx < sv_U_vec.size() && sv_hpid_map[sv_U_vec[sv2_idx].second.first] == sv_hpid_map[sv1.first]) {
                sv2_idx++;
            }
            int assigned_hpid;
            if (sv2_idx == sv_U_vec.size()) {
                assigned_hpid = sv_hpid_map[sv1.first];
            } else {
                sv_with_bp_t sv2 = sv_U_vec[sv2_idx].second;

                int U1 = std::get<2>(sv_U_vec[0].first);
                int U2 = std::get<2>(sv_U_vec[sv2_idx].first);
                bool sv1_passes_min_epr = std::get<0>(sv_U_vec[0].first);
                bool sv2_passes_min_epr = std::get<0>(sv_U_vec[sv2_idx].first);
                bool sv1_called_in_pass1 = std::get<1>(sv_U_vec[0].first);
                bool sv2_called_in_pass1 = std::get<1>(sv_U_vec[sv2_idx].first);

                if (U1 < 3) U1 = 0; // we require a minimum number of 3 uniquely assigned reads
                if (U2 < 3) U2 = 0; // we require a minimum number of 3 uniquely assigned reads
                int total_U = U1 + U2;
                if (sv1_passes_min_epr != sv2_passes_min_epr || sv1_called_in_pass1 != sv2_called_in_pass1) {
                    assigned_hpid = sv_hpid_map[sv1.first];
                } else if (total_U == 0) {
                    // both sides have no usable unique reads, so the higher mean atom pass-1 EPR wins
                    float e1 = std::get<3>(sv_U_vec[0].first);
                    float e2 = std::get<3>(sv_U_vec[sv2_idx].first);
                    assigned_hpid = e2 > e1 ? sv_hpid_map[sv2.first] : sv_hpid_map[sv1.first];
                } else {
                    int r = read_assignment_draw(config.seed, chr, read_name, total_U);
                    if (r <= U1) {
                        assigned_hpid = sv_hpid_map[sv1.first];
                    } else {
                        assigned_hpid = sv_hpid_map[sv2.first];
                    }
                }
            }

            uint32_t assigned_vid_set_idx = std::numeric_limits<uint32_t>::max();
            std::vector<uint32_t> assigned_vid_idxs;
            for (const auto& sv_w_bp : sv_w_bps) {
                if (sv_hpid_map[sv_w_bp.first] == assigned_hpid) {
                    assigned_vid_idxs.push_back(sv_id_to_idx.at(sv_w_bp.first));
                }
            }
            if (vid_idxs_by_hpid[assigned_hpid].size() > 1) {
                assigned_vid_set_idx = intern_vid_set(std::move(assigned_vid_idxs));
            }
            read_assignments[read_name] = read_assignment_t(assigned_hpid, assigned_vid_set_idx);
        }
        count_raw_other_read_support();
    }

    const std::vector<uint32_t>* get_assigned_vid_idxs(const read_assignment_t& assignment) const {
        if (assignment.vid_set_idx == std::numeric_limits<uint32_t>::max()) {
            auto hpid_vids_it = vid_idxs_by_hpid.find(assignment.hpid);
            return hpid_vids_it == vid_idxs_by_hpid.end() ? NULL : &hpid_vids_it->second;
        }
        return &interned_vid_sets[assignment.vid_set_idx];
    }

    const std::vector<uint32_t>* get_assigned_vid_idxs(const std::string& read_name) const {
        auto assignment_it = read_assignments.find(read_name);
        return assignment_it == read_assignments.end() ? NULL : get_assigned_vid_idxs(assignment_it->second);
    }

    bool is_read_assigned_to_different_sv(bam1_t* read, sv_t* sv) {
        std::string read_name = read_name_with_suffix(read);
        auto assignment_it = read_assignments.find(read_name);
        return assignment_it != read_assignments.end() && assignment_it->second.hpid != sv->hpid;
    }

    // Check assignment for reads represented without their original BAM record, preserving the /1 or /2 suffix in the lookup key.
    bool is_read_assigned_to_different_sv(const bp_support_read_t& read, sv_t* sv) {
        std::string read_name = read_name_with_suffix(read);
        auto assignment_it = read_assignments.find(read_name);
        return assignment_it != read_assignments.end() && assignment_it->second.hpid != sv->hpid;
    }

    bool is_read_assigned_to_this_sv(const bp_support_read_t& read, sv_t* sv) {
        std::string read_name = read_name_with_suffix(read);
        auto assignment_it = read_assignments.find(read_name);
        return assignment_it != read_assignments.end() && assignment_it->second.hpid == sv->hpid;
    }

    const std::vector<read_alt_association_t>& get_read_alt_associations(const std::string& read_name) const {
        static const std::vector<read_alt_association_t> no_associations;
        auto association_it = read_alt_associations.find(read_name);
        return association_it == read_alt_associations.end() ? no_associations : association_it->second.associations;
    }

    const std::vector<read_alt_association_t>& get_read_alt_associations(bam1_t* read) const {
        return get_read_alt_associations(read_name_with_suffix(read));
    }

    const std::vector<read_alt_association_t>& get_read_alt_associations(const bp_support_read_t& read) const {
        return get_read_alt_associations(read_name_with_suffix(read));
    }

    const std::vector<read_ref_association_t>& get_read_ref_associations(const std::string& read_name) const {
        static const std::vector<read_ref_association_t> no_associations;
        auto association_it = read_ref_associations.find(read_name);
        return association_it == read_ref_associations.end() ? no_associations : association_it->second;
    }

    const std::vector<read_ref_association_t>& get_read_ref_associations(bam1_t* read) const {
        return get_read_ref_associations(read_name_with_suffix(read));
    }

    const std::vector<read_ref_association_t>& get_read_ref_associations(const bp_support_read_t& read) const {
        return get_read_ref_associations(read_name_with_suffix(read));
    }

    bool qualifies_for_rr(const std::vector<read_alt_association_t>& alt_associations, const sv_t* sv) const {
        for (const read_alt_association_t& association : alt_associations) {
            const sv_t* alt_sv = association.sv;
            if (association.eligible && alt_sv->hpid != sv->hpid && reported_alleles_overlap(sv, alt_sv)) return false;
        }
        return true;
    }

    bool is_read_ref(const std::string& read_name, sv_t* sv, int bp) const {
        for (const read_ref_association_t& association : get_read_ref_associations(read_name)) {
            if (association.sv == sv && association.bp == bp) return qualifies_for_rr(get_read_alt_associations(read_name), sv);
        }
        return false;
    }

    bool is_read_ref(bam1_t* read, sv_t* sv, int bp) const {
        return is_read_ref(read_name_with_suffix(read), sv, bp);
    }

    bool is_read_ref(const bp_support_read_t& read, sv_t* sv, int bp) const {
        return is_read_ref(read_name_with_suffix(read), sv, bp);
    }

    bool is_read_er(const std::string& read_name, sv_t* sv) const {
        auto association_it = read_er_associations.find(read_name);
        if (association_it == read_er_associations.end()) return false;
        return std::find(association_it->second.begin(), association_it->second.end(), sv) != association_it->second.end();
    }

    bool is_read_er(bam1_t* read, sv_t* sv) const {
        return is_read_er(read_name_with_suffix(read), sv);
    }

    bool is_read_er(const bp_support_read_t& read, sv_t* sv) const {
        return is_read_er(read_name_with_suffix(read), sv);
    }

    bool is_read_alt_association(const std::string& read_name, const read_alt_association_t& association) const {
        auto assignment_it = read_assignments.find(read_name);
        if (assignment_it != read_assignments.end()) {
            if (assignment_it->second.hpid != association.sv->hpid) return false;
            auto vid_it = sv_id_to_idx.find(remove_svid_dup_suffix(association.sv->id));
            const std::vector<uint32_t>* assigned_vid_idxs = get_assigned_vid_idxs(read_name);
            return vid_it != sv_id_to_idx.end() && assigned_vid_idxs && std::binary_search(assigned_vid_idxs->begin(), assigned_vid_idxs->end(), vid_it->second);
        }
        auto associations_it = read_alt_associations.find(read_name);
        return associations_it != read_alt_associations.end() && association.cached_owner;
    }

    bool is_read_alt(const std::string& read_name, sv_t* sv) const {
        for (const read_alt_association_t& association : get_read_alt_associations(read_name)) {
            if (association.sv == sv && is_read_alt_association(read_name, association)) return true;
        }
        return false;
    }

    bool is_read_alt(bam1_t* read, sv_t* sv) const {
        return is_read_alt(read_name_with_suffix(read), sv);
    }

    bool is_read_alt(const bp_support_read_t& read, sv_t* sv) const {
        return is_read_alt(read_name_with_suffix(read), sv);
    }

    int get_read_alt_pos(const std::string& read_name, sv_t* sv, int bp) const {
        for (const read_alt_association_t& association : get_read_alt_associations(read_name)) {
            if (association.sv == sv && association.bp == bp && is_read_alt_association(read_name, association)) return association.pos;
        }
        return -1;
    }

    int get_read_alt_pos(bam1_t* read, sv_t* sv, int bp) const {
        return get_read_alt_pos(read_name_with_suffix(read), sv, bp);
    }

    int get_read_alt_pos(const bp_support_read_t& read, sv_t* sv, int bp) const {
        return get_read_alt_pos(read_name_with_suffix(read), sv, bp);
    }

    const std::string& get_sv_id(uint32_t vid_idx) const {
        return sv_id_by_idx[vid_idx];
    }

    std::pair<const read_assignment_t*, size_t> get_read_owners(const std::string& read_name) const {
        auto assignment_it = read_assignments.find(read_name);
        if (assignment_it != read_assignments.end()) return {&assignment_it->second, 1};
        auto sharing_it = read_sharing_owners.find(read_name);
        if (sharing_it == read_sharing_owners.end()) return {NULL, 0};
        return {sharing_it->second.data(), sharing_it->second.size()};
    }

    bool owns_hpid(const std::pair<const read_assignment_t*, size_t>& owners, int hpid) const {
        for (size_t i = 0; i < owners.second; i++) if (owners.first[i].hpid == hpid) return true;
        return false;
    }

    void record_assigned_alt_read(sv_t* assigned_sv, const std::string& read_name, bool consistent, bool hq, bool exact) {
        if (!consistent || !owns_hpid(get_read_owners(read_name), assigned_sv->hpid)) return;
        std::lock_guard<std::mutex> lock(other_read_support_mtx);
        read_alt_associations_t& read = read_alt_associations.at(read_name);
        read.consistent = true;
        read.hq |= hq;
        read.exact |= exact;
    }

    void record_assigned_alt_read(sv_t* assigned_sv, bam1_t* read, bool consistent, bool hq, bool exact) {
        record_assigned_alt_read(assigned_sv, read_name_with_suffix(read), consistent, hq, exact);
    }

    void record_assigned_alt_read(sv_t* assigned_sv, const bp_support_read_t& read, bool consistent, bool hq, bool exact) {
        record_assigned_alt_read(assigned_sv, read_name_with_suffix(read), consistent, hq, exact);
    }

    using other_read_targets_t = std::map<std::pair<sv_t*, int>, bool>;

    other_read_targets_t get_other_read_targets(const std::string& read_name, const std::vector<read_alt_association_t>& associations, const std::pair<const read_assignment_t*, size_t>& owners) const {
        other_read_targets_t targets;
        for (const read_alt_association_t& association : associations) {
            if (association.bp >= 1 && association.bp <= 2 && !owns_hpid(owners, association.sv->hpid)) targets.emplace(std::make_pair(association.sv, association.bp), false);
        }
        for (const read_ref_association_t& association : get_read_ref_associations(read_name)) {
            if (owns_hpid(owners, association.sv->hpid)) continue;
            auto target = targets.emplace(std::make_pair(association.sv, association.bp), false).first;
            target->second = qualifies_for_rr(associations, association.sv);
        }
        return targets;
    }

    void count_raw_other_read_support() const {
        std::vector<sv_t*> winners;
        for (const auto& entry : read_alt_associations) {
            auto owners = get_read_owners(entry.first);
            if (owners.second == 0) continue;
            auto targets = get_other_read_targets(entry.first, entry.second.associations, owners);
            if (targets.empty()) continue;
            winners.clear();
            for (const read_alt_association_t& association : entry.second.associations) {
                if (association.in_winning_tier && owns_hpid(owners, association.sv->hpid)) winners.push_back(association.sv);
            }
            for (const auto& target : targets) {
                sv_t* target_sv = target.first.first;
                sv_t::sample_info_t& sample = target_sv->sample_info;
                if (sample.too_deep) continue;
                bool first_bp = target.first.second == 1;
                (first_bp ? sample.oar_bp1_reads : sample.oar_bp2_reads)++;
                bool overlapping = false, identical = false;
                for (sv_t* winner : winners) {
                    if (!reported_alleles_overlap(target_sv, winner)) continue;
                    overlapping = true;
                    if (!same_resolved_reported_edit(target_sv, winner)) continue;
                    identical = true;
                    break;
                }
                if (overlapping) (first_bp ? sample.oar_bp1_overlapping_reads : sample.oar_bp2_overlapping_reads)++;
                if (identical) (first_bp ? sample.oar_bp1_identical_reads : sample.oar_bp2_identical_reads)++;
                if (target.second) (first_bp ? sample.orr_bp1_reads : sample.orr_bp2_reads)++;
                auto& oar_by_hpid = first_bp ? sample.oar_bp1_reads_by_hpid : sample.oar_bp2_reads_by_hpid;
                auto& oar_by_vid = first_bp ? sample.oar_bp1_reads_by_vid : sample.oar_bp2_reads_by_vid;
                auto& orr_by_hpid = first_bp ? sample.orr_bp1_reads_by_hpid : sample.orr_bp2_reads_by_hpid;
                auto& orr_by_vid = first_bp ? sample.orr_bp1_reads_by_vid : sample.orr_bp2_reads_by_vid;
                for (size_t i = 0; i < owners.second; i++) {
                    const read_assignment_t& owner = owners.first[i];
                    oar_by_hpid[owner.hpid]++;
                    if (target.second) orr_by_hpid[owner.hpid]++;
                    for (uint32_t vid_idx : *get_assigned_vid_idxs(owner)) {
                        const std::string& vid = get_sv_id(vid_idx);
                        oar_by_vid[vid]++;
                        if (target.second) orr_by_vid[vid]++;
                    }
                }
            }
        }
    }

    // Finish the quality subsets once all owners have been classified.
    void finalize_other_read_support(const std::vector<sv_t*>& svs) const {
        for (sv_t* sv : svs) if (sv->sample_info.too_deep) sv->sample_info.reset_other_read_support();
        for (const auto& entry : read_alt_associations) {
            const read_alt_associations_t& read = entry.second;
            if (!read.consistent) continue;
            auto owners = get_read_owners(entry.first);
            for (const auto& target : get_other_read_targets(entry.first, read.associations, owners)) {
                sv_t::sample_info_t& sample = target.first.first->sample_info;
                if (sample.too_deep) continue;
                bool first_bp = target.first.second == 1;
                (first_bp ? sample.oar_bp1_consistent_reads : sample.oar_bp2_consistent_reads)++;
                (first_bp ? sample.oar_bp1_consistent_hq_reads : sample.oar_bp2_consistent_hq_reads) += read.hq;
                (first_bp ? sample.oar_bp1_exact_reads : sample.oar_bp2_exact_reads) += read.exact;
                if (target.second) {
                    (first_bp ? sample.orr_bp1_consistent_reads : sample.orr_bp2_consistent_reads)++;
                    (first_bp ? sample.orr_bp1_consistent_hq_reads : sample.orr_bp2_consistent_hq_reads) += read.hq;
                    (first_bp ? sample.orr_bp1_exact_reads : sample.orr_bp2_exact_reads) += read.exact;
                }
            }
        }
    }

};

std::vector<std::string> gen_consensus_seqs(std::string ref_seq, std::vector<std::string>& seqs, const std::vector<const uint8_t*>& quals, const std::vector<hts_pos_t>& read_start_offsets, const std::vector<bool>& read_is_reverse, const hp_mismatch_rate_thresholds_t* hp_mismatch_rate_thresholds, const std::vector<const uint8_t*>& original_quals = {});
std::vector<bool> gen_consensus_and_classify_seqs(std::string ref_seq, std::vector<std::shared_ptr<bam1_t>>& reads,
    std::vector<bool> revcomp_read, std::string& consensus_seq, double& avg_score, double& stddev_score, std::vector<bool>& is_exact_read,
    const hp_mismatch_rate_thresholds_t* hp_mismatch_rate_thresholds, std::string* untrimmed_consensus_seq = nullptr);

void set_bp_consensus_info(sv_t::bp_reads_info_t& bp_reads_info, std::vector<bp_support_read_t>& reads,
    std::vector<bool>& is_consistent_read, std::vector<bool>& is_exact_read,
    double consistent_avg_score, double consistent_stddev_score);

void set_bp_consensus_info(sv_t::bp_reads_info_t& bp_reads_info, std::vector<std::shared_ptr<bam1_t>>& reads,
    std::vector<bool>& is_consistent_read, std::vector<bool>& is_exact_read,
    double consistent_avg_score, double consistent_stddev_score);

std::pair<ext_mate_map_t*, evidence_map_t*> acquire_chromosome_data(int contig_id);
const std::unordered_map<std::string, int64_t>& get_mate_nms(int contig_id, bool outward);
void release_chromosome_data(int contig_id);

IntervalTree<ext_read_t*> get_candidate_reads_for_extension_itree(std::string contig_name, hts_pos_t contig_len, std::vector<hts_pair_pos_t> target_ivals, open_samFile_t* bam_file,
                                                                  std::vector<ext_read_t*>& candidate_reads_for_extension);


// Given a sequence alt_seq, a series of sequences ref_seqs and a read length read_len,
// return all the positions in alt_seq where a read of length read_len that is not present 
// in any of the ref_seqs starts.
std::vector<hts_pos_t> get_diff_reads_expected_positions(std::vector<char*>& ref_seqs, std::vector<hts_pos_t>& ref_lens, char* alt_seq, hts_pos_t alt_len, int read_len) {
    std::vector<hts_pos_t> positions;
    if (read_len > alt_len || read_len <= 0) {
        return positions;
    }
    for (hts_pos_t i = 0; i <= alt_len - read_len; i++) {
        char* read_begin = alt_seq + i;
        char* read_end = read_begin + read_len;
        bool found_in_ref = false;
        for (size_t j = 0; j < ref_seqs.size(); j++) {
            char* ref_begin = ref_seqs[j];
            char* ref_end = ref_begin + ref_lens[j];
            auto it = std::search(ref_begin, ref_end, read_begin, read_end);
            if (it != ref_end) {
                found_in_ref = true;
                break;
            }
        }
        if (!found_in_ref) {
            positions.push_back(i);
        }
    }
    return positions;
}

// Return the span covered by all distinguishable reads on the ALT allele.
// Positions are read starts, so the rightmost read contributes read_len bases.
int get_max_feasible_alt_len(const std::vector<hts_pos_t>& distinguishable_positions, int read_len) {
    if (distinguishable_positions.empty() || read_len <= 0) {
        return sv_t::sample_info_t::NOT_COMPUTED;
    }
    auto bounds = std::minmax_element(distinguishable_positions.begin(), distinguishable_positions.end());
    return *bounds.second - *bounds.first + read_len;
}

std::vector<int> get_consistent_reads_start_positions(const std::vector<bool>& is_consistent_read,
    std::vector<int>& start_positions) {
    std::vector<int> consistent_positions;
    if (is_consistent_read.size() != start_positions.size()) {
        throw std::runtime_error("Read consistency and start-position vector size mismatch.");
    }
    for (int i = 0; i < is_consistent_read.size(); i++) {
        if (is_consistent_read[i]) {
            consistent_positions.push_back(start_positions[i]);
        }
    }
    return consistent_positions;
}

// Given a vector of observed positions (with duplicates allowed) and the number of distinct valid positions
// observable, compute the occupancy ratio as the number of distinct observed positions divided 
// by expected number of observed positions under uniform distribution of observations across valid positions.
// We can assume that all positions in 'positions' are valid.
// If U is the number of unique observed positions, E[U] =  k * (1 - (1 - 1/k)^n), where k is valid_positions and n is positions.size()
double occ_ratio(std::vector<int>& positions, int valid_positions) {
    if (valid_positions <= 0) return sv_t::sample_info_t::NOT_COMPUTED;

    int n = positions.size();
    if (n == 0) return 1.0;

    double k = valid_positions;

    std::unordered_set<int> unique_positions(positions.begin(), positions.end());
    double U = unique_positions.size();
    double EU = k * (1.0 - std::exp((double)n * std::log1p(-1.0 / k)));

    if (EU <= 0.0) return sv_t::sample_info_t::NOT_COMPUTED;
    return U / EU;
}

#endif // GENOTYPE_H
