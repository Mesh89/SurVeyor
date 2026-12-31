#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <memory>
#include <map>
#include <mutex>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "htslib/sam.h"
#include "htslib/tbx.h"
#include "htslib/vcf.h"

#include "../libs/cptl_stl.h"
#include "../libs/ssw_selected.h"
#include "utils.h"
#include "sam_utils.h"
#include "ungapped_alignment.h"
#include "hp_mismatch_rate_thresholds.h"
#include "vcf_utils.h"
#include "consensus.h"

const int MIN_SUPPORTING_READS = 3;
const int HP_CONSENSUS_CLIP_PENALTY = 6;
const int MIN_READS_FOR_HP_MM_THRESHOLD = 100;
const double HP_MM_OUTLIER_MAD_MULTIPLIER = 4.0;
const double MAX_HP_MM_THRESHOLD = 0.75;
const hts_pos_t CHUNK_SIZE = 1000000;

void trim_hp_memory() {
#ifdef __GLIBC__
    static std::mutex trim_mutex;
    std::unique_lock<std::mutex> lock(trim_mutex, std::try_to_lock);
    if (lock.owns_lock()) malloc_trim(0);
#endif
}

struct hp_memory_cleanup_t {
    ~hp_memory_cleanup_t() { trim_hp_memory(); }
};

struct mate_info_t {
    std::string seq, qual;
    int mapq;
};

using mate_map_t = std::unordered_map<std::string, mate_info_t>;
struct hp_run_t : hp_run_context_t {
    int usable_reads = 0;
    std::unordered_map<int, int> hp_len_counts;
    int direct_usable_reads = 0;
    std::map<int,int> direct_hp_len_counts;
    std::unordered_map<int, std::vector<hp_read_observation_t>> observations_by_hp_len;

    hp_run_t(hts_pos_t beg, hts_pos_t end, char base) : hp_run_context_t(beg, end, base) {}
};

struct hp_candidate_chunk_t {
    std::string contig_name;
    std::vector<hp_run_t> hp_runs;
};

std::vector<std::vector<hts_pos_t>> sample_hp_calibration_runs(contig_map_t& contig_map, chr_seqs_map_t& chr_seqs, const config_t& config) {
    const size_t capacity = 1200;
    std::mt19937_64 rng(271828);
    std::vector<std::pair<size_t,hts_pos_t>> reservoirs[4][31];
    size_t seen[4][31] = {};
    for (size_t id = 0; id < contig_map.size(); id++) {
        std::string name = contig_map.get_name(id);
        if (config.haploid_contigs.count(name)) continue;
        char* seq = chr_seqs.get_seq(name);
        hts_pos_t len = chr_seqs.get_len(name);
        for (hts_pos_t beg = 0; beg < len; beg += CHUNK_SIZE) {
            for (const auto& run : find_hp_runs(seq, len, beg, std::min(len, beg + CHUNK_SIZE))) {
                hts_pos_t hp_len = run.end - run.beg;
                if (hp_len > 30) continue;
                int base = base_to_index(run.base);
                auto& reservoir = reservoirs[base][hp_len];
                size_t n = ++seen[base][hp_len];
                if (n <= capacity) reservoir.emplace_back(id, run.beg);
                else {
                    size_t slot = std::uniform_int_distribution<size_t>(0, n - 1)(rng);
                    if (slot < capacity) reservoir[slot] = {id, run.beg};
                }
            }
        }
    }
    std::vector<std::vector<hts_pos_t>> starts(contig_map.size());
    for (const auto& by_len : reservoirs) {
        for (const auto& reservoir : by_len) {
            for (const auto& locus : reservoir) starts[locus.first].push_back(locus.second);
        }
    }
    for (auto& contig : starts) std::sort(contig.begin(), contig.end());
    return starts;
}

struct hp_calibration_pair_t {
    int count[2] = {};
    int hp_len[2];
};
using hp_calibration_pairs_t = std::map<std::tuple<std::string,std::string,hts_pos_t,hts_pos_t>, hp_calibration_pair_t>;

// Match measure_hp_run_length_histogram's reciprocal mate key and defer duplicate checks until the scan ends.
void record_hp_calibration_mate(hp_calibration_pairs_t& pairs, bam1_t* read, int hp_len) {
    const bam1_core_t& core = read->core;
    if (!(core.flag & BAM_FPAIRED) || !is_samechr(read) || core.mpos < 0) return;
    bool first = core.flag & BAM_FREAD1, second = core.flag & BAM_FREAD2;
    if (first == second) return;
    const char* qname = bam_get_qname(read);
    if (!*qname || std::strcmp(qname, "*") == 0) return;
    const uint8_t* rg = bam_aux_get(read, "RG");
    if (!rg && errno != ENOENT) return;
    if (rg && (*rg != 'Z' || !rg[1])) return;

    auto& pair = pairs[{qname, rg ? bam_aux2Z(rg) : "", first ? core.pos : core.mpos, first ? core.mpos : core.pos}];
    int mate = first ? 0 : 1;
    pair.count[mate]++;
    pair.hp_len[mate] = hp_len;
}

template<typename T>
void write_hp_calibration_counts(std::ostream& out, const std::map<int,T>& counts) {
    if (counts.empty()) out << '.';
    for (auto it = counts.begin(); it != counts.end(); ++it) {
        if (it != counts.begin()) out << ',';
        out << it->first << ':' << it->second;
    }
}

std::string workdir;
std::vector<mate_map_t> mateseqs_w_mapq;
std::vector<int> active_threads_per_chr;
std::vector<std::mutex> mutex_per_chr;

void read_mates(int contig_id) {
    std::lock_guard<std::mutex> lock(mutex_per_chr[contig_id]);
    if (active_threads_per_chr[contig_id] == 0) {
        std::string fname = workdir + "/workspace/mateseqs/" + std::to_string(contig_id) + ".txt";
        std::ifstream fin(fname);
        std::string qname, read_seq, qual;
        int mapq;
        while (fin >> qname >> read_seq >> qual >> mapq) {
            mateseqs_w_mapq[contig_id][qname] = {read_seq, qual, mapq};
        }
    }
    active_threads_per_chr[contig_id]++;
}

void release_mates(int contig_id) {
    std::lock_guard<std::mutex> lock(mutex_per_chr[contig_id]);
    active_threads_per_chr[contig_id]--;
    if (active_threads_per_chr[contig_id] == 0) {
        mateseqs_w_mapq[contig_id].clear();
    }
}

struct hp_positional_consensus_t {
    std::string seq, qual;
    std::vector<int> coverage;
    std::vector<int> base_quality_margins;
    std::vector<int> read_offsets;
    int trim_beg = 0;
    int hp_beg = 0, hp_end = 0;
    int callable_beg = 0, callable_end = 0;
};

struct hp_rate_counts_t {
    std::map<double, uint64_t> counts;
    uint64_t total = 0;

    void add(double value, uint64_t count = 1) {
        counts[value] += count;
        total += count;
    }

    void append(const hp_rate_counts_t& other) {
        for (const auto& value : other.counts) add(value.first, value.second);
    }

    uint64_t size() const { return total; }

    double median() const {
        if (total == 0) return -1.0;
        uint64_t lower_rank = (total - 1) / 2, upper_rank = total / 2, rank = 0;
        auto value = counts.begin();
        while (rank + value->second <= lower_rank) {
            rank += value->second;
            ++value;
        }
        double lower_middle = value->first;
        while (rank + value->second <= upper_rank) {
            rank += value->second;
            ++value;
        }
        return total % 2 == 1 ? value->first : (lower_middle + value->first) / 2;
    }
};

using hp_mismatch_rates_by_len_t = std::vector<hp_rate_counts_t>;
using hp_mismatch_rates_by_len_and_base_t = std::array<hp_mismatch_rates_by_len_t, 4>;
using hp_mismatch_rates_by_quality_t = std::map<std::array<int, 3>, hp_rate_counts_t>;

struct hp_read_mismatch_rate_t {
    double rate;
    int sequenced_hp_base_idx;
    double average_original_quality;
};

struct hp_chunk_result_t {
    std::string calibration_rows;
    std::vector<std::shared_ptr<sv_t>> hp_indels;
    std::vector<std::vector<hp_read_mismatch_rate_t>> hp_indel_3p_mismatch_rates;
    hp_mismatch_rates_by_len_and_base_t threshold_estimation_rates_by_hp_len_and_base;
    hp_mismatch_rates_by_quality_t threshold_estimation_rates_by_quality;
    hp_tail_error_table_t tail_error_table;
    hp_candidate_chunk_t candidate_chunk;
    long long stutter_tot[4][31] = {};
    long long stutter_cnt[4][31][7] = {};
};

hp_positional_consensus_t build_hp_positional_consensus(const std::vector<hp_read_observation_t>& observations, int hp_len) {

    hp_positional_consensus_t consensus;
    if (observations.empty()) return consensus;

    // Reverse reads' enlarged left tails place their fixed 5' boundaries at the corrected HP end.
    int hp_anchor = 0;
    for (const auto& observation : observations) {
        hp_anchor = std::max(hp_anchor, observation.left_tail_len);
    }
    consensus.hp_beg = hp_anchor;
    consensus.hp_end = hp_anchor + hp_len;
    consensus.callable_beg = consensus.hp_beg;
    consensus.callable_end = consensus.hp_end;

    int consensus_len = 0;
    std::vector<std::string> seqs;
    std::vector<const uint8_t*> quals;
    std::vector<hts_pos_t> read_offsets;
    for (const auto& observation : observations) {
        int offset = hp_anchor - observation.left_tail_len;
        consensus.read_offsets.push_back(offset);
        read_offsets.push_back(offset);
        seqs.push_back(observation.seq);
        quals.push_back(observation.quals.data());
        consensus_len = std::max(consensus_len, offset + (int) observation.seq.length());
        if (observation.is_reverse) {
            consensus.callable_end = std::max(consensus.callable_end, offset + (int) observation.seq.length());
        } else {
            consensus.callable_beg = std::min(consensus.callable_beg, offset);
        }
    }

    int left_5p_reads = 0, right_5p_reads = 0;
    for (const hp_read_observation_t& observation : observations) {
        if (observation.is_reverse) right_5p_reads++;
        else left_5p_reads++;
    }
    for (int read_idx = 0; read_idx < observations.size(); read_idx++) {
        int offset = consensus.read_offsets[read_idx];
        if (left_5p_reads >= MIN_SUPPORTING_READS && observations[read_idx].is_reverse) {
            int left_flank_end = std::min((int) seqs[read_idx].length(), consensus.hp_beg - offset);
            std::fill(seqs[read_idx].begin(), seqs[read_idx].begin() + std::max(0, left_flank_end), 'N');
        }
        if (right_5p_reads >= MIN_SUPPORTING_READS && !observations[read_idx].is_reverse) {
            int right_flank_beg = std::max(0, (int) seqs[read_idx].length() - observations[read_idx].right_tail_len);
            std::fill(seqs[read_idx].begin() + std::min((int) seqs[read_idx].length(), right_flank_beg), seqs[read_idx].end(), 'N');
        }
    }

    positional_consensus_t positional_consensus = build_positional_consensus(seqs, quals, read_offsets);
    consensus.seq = positional_consensus.seq;
    consensus.qual = positional_consensus.qual;
    consensus.coverage = positional_consensus.coverage;
    consensus.base_quality_margins.assign(consensus_len, 0);
    // Sum uncapped read qualities for the chosen base minus all other A/C/G/T bases, after tail masking.
    for (int read_idx = 0; read_idx < seqs.size(); read_idx++) {
        int offset = consensus.read_offsets[read_idx];
        for (int qpos = 0; qpos < seqs[read_idx].length(); qpos++) {
            int base_idx = base_to_index(seqs[read_idx][qpos]);
            if (base_idx < 0) continue;
            int pos = offset + qpos;
            int qual = quals[read_idx][qpos];
            consensus.base_quality_margins[pos] += base_idx == base_to_index(consensus.seq[pos]) ? qual : -qual;
        }
    }

    int trim_end = consensus_len;
    // Trim each flank at the failing base nearest the HP (coverage < 3 and quality < 40); discard the consensus if any HP base fails.
    for (int i = 0; i < consensus_len; i++) {
        if (consensus.coverage[i] >= MIN_SUPPORTING_READS || consensus.qual[i] - 33 >= 40) continue;
        if (i < consensus.hp_beg) {
            consensus.trim_beg = i + 1;
        } else if (i >= consensus.hp_end) {
            trim_end = i;
            break;
        } else {
            consensus.trim_beg = trim_end;
            break;
        }
    }
    consensus.seq = consensus.seq.substr(consensus.trim_beg, trim_end - consensus.trim_beg);
    consensus.qual = consensus.qual.substr(consensus.trim_beg, trim_end - consensus.trim_beg);
    consensus.coverage = std::vector<int>(consensus.coverage.begin() + consensus.trim_beg, consensus.coverage.begin() + trim_end);
    consensus.base_quality_margins = std::vector<int>(consensus.base_quality_margins.begin() + consensus.trim_beg, consensus.base_quality_margins.begin() + trim_end);
    consensus.hp_beg -= consensus.trim_beg;
    consensus.hp_end -= consensus.trim_beg;
    consensus.callable_beg = std::max(0, consensus.callable_beg - consensus.trim_beg);
    consensus.callable_end = std::min((int) consensus.seq.length(), consensus.callable_end - consensus.trim_beg);
    return consensus;
}

struct hp_read_mismatch_rates_t {
    std::vector<hp_read_mismatch_rate_t> candidate_rates;
    std::vector<hp_read_mismatch_rate_t> threshold_estimation_rates;
};

hp_read_mismatch_rates_t calculate_hp_consensus_mismatch_rates(const hp_positional_consensus_t& consensus, const std::vector<hp_read_observation_t>& observations,
    int hp_len, char hp_base, hp_tail_error_table_t& tail_error_table, bool collect_calibration = true) {

    hp_read_mismatch_rates_t mismatch_rates;
    if (hp_len < 0) return mismatch_rates;
    int ref_hp_base_idx = base_to_index(hp_base);
    if (ref_hp_base_idx < 0) return mismatch_rates;

    int left_5p_reads = 0, right_5p_reads = 0;
    for (const hp_read_observation_t& observation : observations) {
        if (observation.is_reverse) right_5p_reads++;
        else left_5p_reads++;
    }

    for (int read_idx = 0; read_idx < observations.size(); read_idx++) {
        const hp_read_observation_t& observation = observations[read_idx];
        bool has_independent_consensus = observation.is_reverse ? left_5p_reads >= MIN_SUPPORTING_READS : right_5p_reads >= MIN_SUPPORTING_READS;
        int sequenced_hp_base_idx = observation.is_reverse ? 3 - ref_hp_base_idx : ref_hp_base_idx;
        if (!has_independent_consensus) {
            mismatch_rates.candidate_rates.push_back({observation.ref_3p_mismatch_rate, sequenced_hp_base_idx, -1.0});
            continue;
        }
        if (consensus.seq.empty()) continue;

        int tail_beg = observation.is_reverse ? 0 : (int) observation.seq.length() - observation.right_tail_len;
        int tail_end = observation.is_reverse ? observation.left_tail_len : observation.seq.length();
        int consensus_offset = consensus.read_offsets[read_idx] - consensus.trim_beg;
        tail_beg = std::max(tail_beg, -consensus_offset);
        tail_end = std::min(tail_end, (int) consensus.seq.length() - consensus_offset);
        int compared_bases = tail_end - tail_beg;
        if (compared_bases <= 0) continue;
        int consensus_beg = consensus_offset + tail_beg;
        int mismatches = number_of_mismatches_fast(observation.seq.c_str() + tail_beg, consensus.seq.c_str() + consensus_beg, compared_bases, compared_bases);
        double mismatch_rate = double(mismatches) / compared_bases;
        const std::vector<uint8_t>& original_quals = observation.original_quals.empty() ? observation.quals : observation.original_quals;
        double average_quality = original_quals.size() >= tail_end ? average_original_tail_quality(original_quals.data(), tail_beg, tail_end) : -1.0;
        mismatch_rates.candidate_rates.push_back({mismatch_rate, sequenced_hp_base_idx, average_quality});
        if (!collect_calibration) continue;
        mismatch_rates.threshold_estimation_rates.push_back({mismatch_rate, sequenced_hp_base_idx, average_quality});
        for (int qpos = tail_beg; qpos < tail_end; qpos++) {
            int cpos = consensus_offset + qpos;
            int read_base = base_to_index(observation.seq[qpos]);
            int consensus_base = base_to_index(consensus.seq[cpos]);
            if (read_base < 0 || consensus_base < 0 || qpos >= original_quals.size() || original_quals[qpos] == 255) continue;
            // The compared 3' reads are masked here; require reliable independent 5' support at this position.
            if (consensus.coverage[cpos] < MIN_SUPPORTING_READS || consensus.qual[cpos] - 33 < 40) continue;
            int tail_pos = observation.is_reverse ? observation.left_tail_len - qpos : qpos - ((int) observation.seq.length() - observation.right_tail_len) + 1;
            auto& counts = tail_error_table[pack_hp_tail_error_key({sequenced_hp_base_idx, hp_len, tail_pos, original_quals[qpos]})];
            counts.first++;
            counts.second += read_base != consensus_base;
        }
    }
    return mismatch_rates;
}

double median_double(std::vector<double> values) {
    if (values.empty()) return -1.0;
    std::sort(values.begin(), values.end());
    size_t middle = values.size() / 2;
    return values.size() % 2 == 1 ? values[middle] : (values[middle - 1] + values[middle]) / 2;
}

double estimate_hp_mismatch_rate_threshold(const hp_rate_counts_t& rates, double default_threshold) {
    double center = rates.median();
    hp_rate_counts_t absolute_deviations;
    for (const auto& rate : rates.counts) absolute_deviations.add(std::abs(rate.first - center), rate.second);
    double robust_sigma = 1.4826 * absolute_deviations.median();
    return std::min(MAX_HP_MM_THRESHOLD, std::max(default_threshold, center + HP_MM_OUTLIER_MAD_MULTIPLIER * robust_sigma));
}

std::vector<double> estimate_hp_mismatch_rate_thresholds(const hp_mismatch_rates_by_len_t& mismatch_rates_by_hp_len, double default_threshold) {
    std::vector<double> thresholds(mismatch_rates_by_hp_len.size(), -1.0);
    std::vector<bool> threshold_computed(mismatch_rates_by_hp_len.size(), false);
    for (int hp_len = 0; hp_len < mismatch_rates_by_hp_len.size(); hp_len++) {
        if (hp_len < MIN_REF_HP_LEN) continue;
        hp_rate_counts_t rates = mismatch_rates_by_hp_len[hp_len];
        int min_neighbor_hp_len = (hp_len + 1) / 2;
        int max_neighbor_hp_len = std::min<int>(mismatch_rates_by_hp_len.size() - 1, 2 * hp_len);
        for (int distance = 1; rates.size() < MIN_READS_FOR_HP_MM_THRESHOLD && (hp_len - distance >= min_neighbor_hp_len || hp_len + distance <= max_neighbor_hp_len); distance++) {
            int lower_hp_len = hp_len - distance;
            int upper_hp_len = hp_len + distance;
            if (lower_hp_len >= min_neighbor_hp_len) rates.append(mismatch_rates_by_hp_len[lower_hp_len]);
            if (upper_hp_len <= max_neighbor_hp_len) rates.append(mismatch_rates_by_hp_len[upper_hp_len]);
        }
        if (rates.size() < MIN_READS_FOR_HP_MM_THRESHOLD) continue;

        thresholds[hp_len] = estimate_hp_mismatch_rate_threshold(rates, default_threshold);
        threshold_computed[hp_len] = true;
    }

    int nearest_smaller_computed_hp_len = -1;
    for (int hp_len = 0; hp_len < thresholds.size(); hp_len++) {
        if (threshold_computed[hp_len]) {
            nearest_smaller_computed_hp_len = hp_len;
        } else if (nearest_smaller_computed_hp_len >= 0) {
            thresholds[hp_len] = thresholds[nearest_smaller_computed_hp_len];
        } else {
            thresholds[hp_len] = default_threshold;
        }
    }
    return thresholds;
}

hp_quality_mismatch_rate_threshold_table_t estimate_hp_quality_mismatch_rate_thresholds(const hp_mismatch_rates_by_quality_t& rates_by_quality, const std::array<std::vector<double>, 4>& fallback_thresholds, double default_threshold) {
    hp_quality_mismatch_rate_threshold_table_t thresholds;
    for (int base = 0; base < 4; base++) {
        for (int hp_len = 0; hp_len < fallback_thresholds[base].size(); hp_len++) {
            double threshold = fallback_thresholds[base][hp_len];
            for (int quality_bin = 0; quality_bin < HP_TAIL_QUALITY_BIN_COUNT; quality_bin++) {
                std::array<int, 3> key{base, hp_len, quality_bin};
                auto rates = rates_by_quality.find(key);
                uint64_t observations = rates == rates_by_quality.end() ? 0 : rates->second.size();
                bool estimated = observations >= MIN_READS_FOR_HP_MM_THRESHOLD;
                if (estimated) threshold = estimate_hp_mismatch_rate_threshold(rates->second, default_threshold);
                thresholds[key] = {observations, threshold, estimated};
            }
        }
    }
    return thresholds;
}

void write_hp_quality_mismatch_rate_thresholds(const hp_quality_mismatch_rate_threshold_table_t& thresholds, const std::string& fname) {
    std::ofstream fout(fname);
    if (!fout) throw std::runtime_error("Unable to open " + fname + " for writing.");
    fout << "HP_BASE\tHP_LEN\tAVG_QUAL_MIN\tAVG_QUAL_MAX\tOBSERVATIONS\tTHRESHOLD\tSOURCE\n" << std::setprecision(17);
    for (const auto& bin : thresholds) {
        int qual_min = bin.first[2] * HP_TAIL_QUALITY_BIN_SIZE;
        fout << "ACGT"[bin.first[0]] << "\t" << bin.first[1] << "\t" << qual_min << "\t" << qual_min + HP_TAIL_QUALITY_BIN_SIZE << "\t" << bin.second.observations << "\t" << bin.second.threshold << "\t" << (bin.second.estimated ? "estimated" : "inherited") << "\n";
    }
    if (!fout) throw std::runtime_error("Unable to write " + fname + ".");
}

void write_hp_mismatch_rate_thresholds(const std::array<std::vector<double>, 4>& thresholds_by_base, const std::string& fname) {
    std::ofstream fout(fname);
    if (!fout) throw std::runtime_error("Unable to open " + fname + " for writing.");
    fout << "HP_LEN\tA\tC\tG\tT\n" << std::setprecision(17);
    size_t hp_len_count = 0;
    for (const std::vector<double>& thresholds : thresholds_by_base) hp_len_count = std::max(hp_len_count, thresholds.size());
    for (size_t hp_len = 0; hp_len < hp_len_count; hp_len++) {
        fout << hp_len;
        for (int hp_base_idx = 0; hp_base_idx < 4; hp_base_idx++) fout << "\t" << thresholds_by_base[hp_base_idx][hp_len];
        fout << "\n";
    }
    if (!fout) throw std::runtime_error("Unable to write " + fname + ".");
}

void write_hp_tail_error_table(const hp_tail_error_table_t& table, const std::string& fname) {
    std::ofstream fout(fname);
    if (!fout) throw std::runtime_error("Unable to open " + fname + " for writing.");
    fout << "# Empirical mismatches against independent 5' consensus (coverage >= 3, consensus Q >= 40); ambiguous bases and missing qualities excluded.\n";
    fout << "# HP_BASE is in sequencing orientation; HP_LEN is corrected; TAIL_POS starts at 1 next to the HP. Only observed bins are listed.\n";
    fout << "HP_BASE\tHP_LEN\tTAIL_POS\tBASE_QUAL\tOBSERVATIONS\tERRORS\tERROR_PROBABILITY\n" << std::setprecision(17);
    std::vector<uint64_t> keys;
    keys.reserve(table.size());
    for (const auto& entry : table) keys.push_back(entry.first);
    std::sort(keys.begin(), keys.end());
    for (uint64_t packed_key : keys) {
        auto key = unpack_hp_tail_error_key(packed_key);
        const auto& counts = table.at(packed_key);
        fout << "ACGT"[key[0]] << "\t" << key[1] << "\t" << key[2] << "\t" << key[3] << "\t" << counts.first << "\t" << counts.second << "\t" << double(counts.second) / counts.first << "\n";
    }
    fout.close();
    if (!fout) throw std::runtime_error("Unable to write " + fname + ".");
}

void write_hp_stutter_profile(const long long stutter_tot[4][31], const long long stutter_cnt[4][31][7], const std::string& fname) {
    std::ofstream fout(fname);
    if (!fout) throw std::runtime_error("Unable to open " + fname + " for writing.");
    fout << "BASE\tL\tDELTA\tREADS\tRATE\n" << std::fixed << std::setprecision(6);
    for (int base = 0; base < 4; base++) {
        for (int hp_len = MIN_REF_HP_LEN; hp_len <= 30; hp_len++) {
            long long reads = stutter_tot[base][hp_len];
            if (reads == 0) continue;
            for (int delta = -3; delta <= 3; delta++) {
                fout << "ACGT"[base] << "\t" << hp_len << "\t" << delta << "\t" << reads << "\t" << double(stutter_cnt[base][hp_len][delta + 3]) / reads << "\n";
            }
        }
    }
    fout.close();
    if (!fout) throw std::runtime_error("Unable to write " + fname + ".");
}

void call_aux_from_hp_consensus(std::shared_ptr<sv_t>& hp_indel, const hp_run_t& hp_run, int alt_hp_len, const hp_positional_consensus_t& consensus,
    const std::string& contig_name, char* contig_seq, hts_pos_t contig_len, config_t& config, stats_t& stats, StripedSmithWaterman::Aligner& aligner,
    const StripedSmithWaterman::Filter& filter) {

    if (consensus.seq.empty() || consensus.hp_beg < 0 || consensus.hp_end > (int) consensus.seq.size()) return;

    hts_pos_t extend = std::max<hts_pos_t>(stats.read_len, consensus.seq.size());
    hts_pos_t ref_beg = std::max<hts_pos_t>(0, hp_run.beg - extend);
    hts_pos_t ref_end = std::min<hts_pos_t>(contig_len, hp_run.end + extend);
    int left_flank_len = hp_run.beg - ref_beg;
    int right_flank_len = ref_end - hp_run.end;
    std::string alt_reference(contig_seq + ref_beg, left_flank_len);
    alt_reference += std::string(alt_hp_len, hp_run.base);
    alt_reference.append(contig_seq + hp_run.end, right_flank_len);
    int alt_hp_beg = left_flank_len;
    int alt_hp_end = alt_hp_beg + alt_hp_len;

    StripedSmithWaterman::Alignment aln;
    // A clipped query end costs the same as opening a gap, so a short tail holding one SNP is aligned as a mismatch instead of being soft-clipped, 
    // while a divergent tail is still clipped; the penalty must not exceed the gap-open penalty, otherwise tails would be absorbed as terminal insertions.
    if (!aligner.AlignWithClipPenalty(consensus.seq.c_str(), alt_reference.c_str(), alt_reference.size(), HP_CONSENSUS_CLIP_PENALTY, filter, &aln, 0) ||
        aln.cigar.empty() || aln.ref_begin < 0) {
        return;
    }
    if (aln.ref_begin > alt_hp_beg || aln.ref_end < alt_hp_end - 1) return;
    // Clipping disables AUX calls only on that flank; both flanks still require a fully spanned HP.
    bool callable_left = !is_left_clipped(aln, config.min_clip_len);
    bool callable_right = !is_right_clipped(aln, config.min_clip_len);
    int callable_beg = std::max(consensus.callable_beg, aln.query_begin);
    int callable_end = std::min(consensus.callable_end, aln.query_end + 1);

    auto alt_base_to_genomic = [&](int alt_pos) -> hts_pos_t {
        if (alt_pos < alt_hp_beg) return ref_beg + alt_pos;
        return hp_run.end + (alt_pos - alt_hp_end);
    };

    std::shared_ptr<sv_t> alt_hp = std::make_shared<deletion_t>(contig_name, ref_beg + alt_hp_beg - 1, ref_beg + alt_hp_end - 1,
        "", nullptr, nullptr, nullptr, nullptr);
    detect_svs_from_aln(aln, contig_name, ref_beg, consensus.seq, consensus.qual, alt_hp, 0, 0, stats, config);

    hp_alignment_summary_t aln_summary = summarize_hp_alignment(normalized_cigar(aln), aln.ref_begin, consensus.seq,
        {alt_hp_beg, alt_hp_end}, hp_run.base);
    std::pair<hts_pos_t, hts_pos_t> callable_range = get_highq_ref_range(aln.cigar, aln.ref_begin,
        consensus.seq.length(), callable_beg, consensus.seq.length() - callable_end);
    callable_range.first = callable_left ? std::min<hts_pos_t>(callable_range.first, alt_hp_beg) : alt_hp_beg;
    callable_range.second = callable_right ? std::max<hts_pos_t>(callable_range.second, alt_hp_end) : alt_hp_end;
    hp_indel->junction_remap_ref_beg = ref_beg + callable_range.first;
    hp_indel->junction_remap_ref_end = hp_run.end + callable_range.second - alt_hp_end;

    bool rewritten_insertion = false;
    int ref_hp_len = hp_run.end - hp_run.beg;
    if (alt_hp_len > ref_hp_len) {
        std::string alt_run(alt_hp_len, hp_run.base);
        for (const snp_t& snp : alt_hp->aux_snps) {
            int alt_pos = snp.pos - ref_beg;
            if (alt_pos < alt_hp_beg || alt_pos >= alt_hp_end) continue;
            auto qpos_it = std::find(aln_summary.qpos_to_rpos.begin(), aln_summary.qpos_to_rpos.end(), alt_pos);
            if (qpos_it == aln_summary.qpos_to_rpos.end()) continue;
            int qpos = qpos_it - aln_summary.qpos_to_rpos.begin();
            if (qpos < callable_beg || qpos >= callable_end || consensus.base_quality_margins[qpos] < 40) continue;
            alt_run[alt_pos - alt_hp_beg] = snp.alt_base;
        }
        int prefix = 0, suffix = 0;
        while (prefix < ref_hp_len && alt_run[prefix] == hp_run.base) prefix++;
        while (prefix + suffix < ref_hp_len && alt_run[alt_hp_len - 1 - suffix] == hp_run.base) suffix++;
        if (alt_run != std::string(alt_hp_len, hp_run.base) && prefix + suffix == ref_hp_len) {
            hp_indel->start = hp_indel->end = hp_run.beg + prefix - 1;
            hp_indel->ins_seq = alt_run.substr(prefix, alt_hp_len - ref_hp_len);
            rewritten_insertion = true;
        }
    }
    for (snp_t snp : alt_hp->aux_snps) {
        int alt_pos = snp.pos - ref_beg;
        bool in_hp = alt_hp_beg <= alt_pos && alt_pos < alt_hp_end;
        snp.pos = alt_base_to_genomic(alt_pos);
        if (in_hp && (rewritten_insertion || snp.pos < hp_run.beg)) continue;
        if (!in_hp && (alt_pos < alt_hp_beg ? !callable_left : !callable_right)) continue;
        auto qpos_it = std::find(aln_summary.qpos_to_rpos.begin(), aln_summary.qpos_to_rpos.end(), alt_pos);
        if (qpos_it == aln_summary.qpos_to_rpos.end()) continue;
        int qpos = qpos_it - aln_summary.qpos_to_rpos.begin();
        if (qpos >= consensus.base_quality_margins.size() || consensus.base_quality_margins[qpos] < 40) continue;
        if (callable_beg <= qpos && qpos < callable_end) {
            hp_indel->aux_snps.push_back(snp);
        }
    }
    for (std::shared_ptr<sv_t> aux_indel : alt_hp->aux_indels) {
        int alt_beg = aux_indel->start + 1 - ref_beg;
        int alt_end = aux_indel->end + 1 - ref_beg;
        int qpos = aux_indel->left_anchor_aln->seq_len;
        if (aux_indel->svtype() == "INS") {
            if (alt_hp_beg <= alt_beg && alt_beg <= alt_hp_end) continue;
            if (alt_beg < alt_hp_beg ? !callable_left : !callable_right) continue;
            hts_pos_t genomic_boundary = alt_base_to_genomic(alt_beg);
            if (genomic_boundary > 0 && qpos >= callable_beg && qpos + aux_indel->ins_seq.length() <= callable_end) {
                aux_indel->start = aux_indel->end = genomic_boundary - 1;
                hp_indel->aux_indels.push_back(aux_indel);
            }
        } else {
            if (alt_beg < alt_hp_end && alt_end > alt_hp_beg) continue;
            if (alt_end <= alt_hp_beg ? !callable_left : !callable_right) continue;
            if (alt_beg < callable_range.first || alt_end > callable_range.second) continue;
            hts_pos_t genomic_beg = alt_base_to_genomic(alt_beg);
            hts_pos_t genomic_end = alt_base_to_genomic(alt_end - 1) + 1;
            if (genomic_beg > 0 && callable_beg < qpos && qpos < callable_end) {
                aux_indel->start = genomic_beg - 1;
                aux_indel->end = genomic_end - 1;
                hp_indel->aux_indels.push_back(aux_indel);
            }
        }
    }
}

void add_rescued_hp_read(hp_run_t& hp_run, const mate_info_t& mate,
    bool anchor_is_reverse, char* contig_seq, hts_pos_t contig_len,
    int read_len, int min_clip_len, double max_seq_error, StripedSmithWaterman::Aligner& aligner,
    const StripedSmithWaterman::Filter& filter, int max_hp_reads_per_locus) {

    hts_pos_t extend = std::max(0, read_len - 1);
    hts_pos_t allele_beg = std::max((hts_pos_t) 0, hp_run.beg - extend);
    hts_pos_t allele_end = std::min(contig_len, hp_run.end + extend);
    std::string ref_allele(contig_seq + allele_beg, allele_end - allele_beg);
    hts_pair_pos_t allele_hp_range = {hp_run.beg - allele_beg, hp_run.end - allele_beg};

    std::string mate_seq = mate.seq;
    std::vector<uint8_t> mate_quals = decode_qualities(mate.qual);
    if (!anchor_is_reverse) {
        rc(mate_seq);
        std::reverse(mate_quals.begin(), mate_quals.end());
    }
    StripedSmithWaterman::Alignment aln;
    if (!aligner.Align(mate_seq.c_str(), ref_allele.c_str(), ref_allele.length(), filter, &aln, 0)) {
        return;
    }
    bool aln_as_rev = !anchor_is_reverse;
    int left_clip = aln.query_begin;
    int right_clip = mate_seq.length() - aln.query_end - 1;
    if (aln.ref_begin < 0 || aln.cigar.empty() || (!aln_as_rev && left_clip > 0) || (aln_as_rev && right_clip > 0)) {
        return;
    }

    bool has_no_left_indel = five_p_evidence_permits_iterative_hp_len_estimation(hp_run.left_side_5p_reads, hp_run.left_side_5p_indel_reads);
    bool has_no_right_indel = five_p_evidence_permits_iterative_hp_len_estimation(hp_run.right_side_5p_reads, hp_run.right_side_5p_indel_reads);
    bp_support_read_t rescued_read;
    rescued_read.mapq = mate.mapq;
    rescued_read.seq = mate_seq;
    rescued_read.mate_is_reverse = anchor_is_reverse;
    hp_read_info_t hp_read_info = calculate_hp_read_info(aln, mate_seq,
        allele_hp_range, hp_run.base, &ref_allele[0], ref_allele.length(), aln_as_rev, rescued_read, 0,
        has_no_left_indel, has_no_right_indel, max_seq_error);
    // Rescued mates take their 3' clipping flag from the rescue SSW alignment.
    subtract_hp_3p_tail_gap(hp_read_info, hp_run, contig_seq, contig_len, aln_as_rev, aln_as_rev ? get_left_clip_size(aln) > 0 : get_right_clip_size(aln) > 0, min_clip_len);
    if (!is_usable_hp_read(hp_read_info, min_clip_len, max_seq_error)) return;
    hp_run.usable_reads++;
    hp_run.hp_len_counts[hp_read_info.hp_len]++;
    if (hp_run.usable_reads > max_hp_reads_per_locus) {
        hp_run.observations_by_hp_len.clear();
        return;
    }
    bool is_reverse = !hp_read_info.read.mate_is_reverse;
    int left_tail_len = is_reverse ? hp_read_info.tail_3p_len : hp_read_info.tail_5p_len;
    int right_tail_len = is_reverse ? hp_read_info.tail_5p_len : hp_read_info.tail_3p_len;
    hp_run.observations_by_hp_len[hp_read_info.hp_len].push_back({mate_seq, mate_quals, left_tail_len, is_reverse, double(hp_read_info.tail_3p_mismatches) / hp_read_info.tail_3p_len, right_tail_len});
}

hp_chunk_result_t postprocess_hp_runs(const std::vector<hp_run_t>& hp_runs, const std::string& contig_name,
    char* contig_seq, hts_pos_t contig_len, config_t* config, stats_t* stats,
    StripedSmithWaterman::Aligner& aligner, const StripedSmithWaterman::Filter& filter, bool generate_candidates, const hp_tail_quality_model_t& quality_model) {

    hp_chunk_result_t result;
    hp_tail_quality_table_t quality_cache;
    int max_hp_reads_per_locus = 2 * stats->get_max_depth(contig_name);
    for (const hp_run_t& hp_run : hp_runs) {
        if (hp_run.usable_reads > max_hp_reads_per_locus) continue;
        int ref_hp_len = hp_run.end - hp_run.beg;
        for (const auto& hp_len_count : hp_run.hp_len_counts) {
            int alt_hp_len = hp_len_count.first;
            int supporting_reads = hp_len_count.second;
            if (supporting_reads < MIN_SUPPORTING_READS) continue;

            auto observations_it = hp_run.observations_by_hp_len.find(alt_hp_len);
            if (observations_it == hp_run.observations_by_hp_len.end()) continue;
            std::vector<hp_read_observation_t> calibrated_observations;
            const std::vector<hp_read_observation_t>* consensus_observations = &observations_it->second;
            if (generate_candidates) {
                calibrated_observations = observations_it->second;
                recalibrate_hp_3p_tail_qualities(calibrated_observations, alt_hp_len, hp_run.base, quality_model, quality_cache);
                consensus_observations = &calibrated_observations;
            }
            hp_positional_consensus_t consensus = build_hp_positional_consensus(*consensus_observations, alt_hp_len);
            hp_read_mismatch_rates_t read_mismatch_rates = calculate_hp_consensus_mismatch_rates(consensus, observations_it->second, alt_hp_len, hp_run.base, result.tail_error_table, !generate_candidates);
            if (!generate_candidates) {
                for (const hp_read_mismatch_rate_t& read_rate : read_mismatch_rates.candidate_rates) {
                    hp_mismatch_rates_by_len_t& rates_by_hp_len = result.threshold_estimation_rates_by_hp_len_and_base[read_rate.sequenced_hp_base_idx];
                    if (rates_by_hp_len.size() <= alt_hp_len) rates_by_hp_len.resize(alt_hp_len + 1);
                }
                for (const hp_read_mismatch_rate_t& read_rate : read_mismatch_rates.threshold_estimation_rates) {
                    result.threshold_estimation_rates_by_hp_len_and_base[read_rate.sequenced_hp_base_idx][alt_hp_len].add(read_rate.rate);
                    if (read_rate.average_original_quality >= 0) result.threshold_estimation_rates_by_quality[{read_rate.sequenced_hp_base_idx, alt_hp_len, int(read_rate.average_original_quality / HP_TAIL_QUALITY_BIN_SIZE)}].add(read_rate.rate);
                }
            }

            if (!generate_candidates) continue;
            if (hp_run.beg == 0 || alt_hp_len == ref_hp_len) continue;

            int hp_len_diff = alt_hp_len - ref_hp_len;
            if (std::abs(hp_len_diff) < config->min_sv_size) continue;
            hts_pos_t anchor_pos = hp_run.beg - 1;
            std::shared_ptr<sv_t> hp_indel;
            if (hp_len_diff > 0) {
                hp_indel = std::make_shared<insertion_t>(contig_name, anchor_pos, anchor_pos,
                    std::string(hp_len_diff, hp_run.base), nullptr, nullptr, nullptr, nullptr);
            } else {
                hp_indel = std::make_shared<deletion_t>(contig_name, anchor_pos,
                    anchor_pos - hp_len_diff, "", nullptr, nullptr, nullptr, nullptr);
            }
            hp_indel->source = "HP";
            hp_indel->junction_remap_ref_beg = hp_indel->start;
            hp_indel->junction_remap_ref_end = hp_indel->end + 1;
            hp_indel->hp_ref_beg = hp_run.beg;
            hp_indel->hp_ref_end = hp_run.end;
            hp_indel->sample_info.alt1_hp_len_mode = alt_hp_len;
            call_aux_from_hp_consensus(hp_indel, hp_run, alt_hp_len, consensus, contig_name, contig_seq, contig_len, *config, *stats, aligner, filter);
            result.hp_indel_3p_mismatch_rates.push_back(std::move(read_mismatch_rates.candidate_rates));
            result.hp_indels.push_back(hp_indel);
        }
    }
    return result;
}

std::vector<hp_run_t> retain_candidate_hp_runs(std::vector<hp_run_t>& hp_runs, int max_hp_reads_per_locus, int min_sv_size) {
    std::vector<hp_run_t> candidate_runs;
    for (hp_run_t& hp_run : hp_runs) {
        if (hp_run.usable_reads > max_hp_reads_per_locus || hp_run.beg <= 0) continue;
        int ref_hp_len = hp_run.end - hp_run.beg;
        bool has_candidate = false;
        for (const auto& hp_len_count : hp_run.hp_len_counts) {
            if (hp_len_count.second >= MIN_SUPPORTING_READS && hp_len_count.first != ref_hp_len && std::abs(hp_len_count.first - ref_hp_len) >= min_sv_size) {
                has_candidate = true;
                break;
            }
        }
        if (!has_candidate) continue;

        // Erase in place and move the run to preserve the maps' iteration order.
        for (auto it = hp_run.observations_by_hp_len.begin(); it != hp_run.observations_by_hp_len.end();) {
            auto hp_len_count = hp_run.hp_len_counts.find(it->first);
            if (hp_len_count == hp_run.hp_len_counts.end() || hp_len_count->second < MIN_SUPPORTING_READS || it->first == ref_hp_len || std::abs(it->first - ref_hp_len) < min_sv_size) {
                it = hp_run.observations_by_hp_len.erase(it);
            } else {
                ++it;
            }
        }
        candidate_runs.push_back(std::move(hp_run));
    }
    return candidate_runs;
}

hp_chunk_result_t find_hp_indels_for_chunk(int id, size_t contig_id, std::string contig_name,
    char* contig_seq, hts_pos_t contig_len, hts_pos_t chunk_beg, hts_pos_t chunk_end,
    config_t* config, stats_t* stats, bam_pool_t* bam_pool,
    StripedSmithWaterman::Aligner& aligner, const StripedSmithWaterman::Filter& filter, bool keep_candidate_runs, const std::vector<hts_pos_t>& calibration_starts = {}) {

    hp_chunk_result_t result;
    hp_memory_cleanup_t cleanup;
    if (contig_len == 0) return result;

    int max_hp_reads_per_locus = 2 * stats->get_max_depth(contig_name);
    std::vector<hp_run_t> hp_runs = find_hp_runs<hp_run_t>(contig_seq, contig_len, chunk_beg, chunk_end);
    if (hp_runs.empty()) return result;

    std::vector<hts_pos_t> hp_run_ends;
    std::vector<hts_pos_t> hp_run_begs;
    hp_run_ends.reserve(hp_runs.size());
    hp_run_begs.reserve(hp_runs.size());
    for (const hp_run_t& hp_run : hp_runs) {
        hp_run_begs.push_back(hp_run.beg);
        hp_run_ends.push_back(hp_run.end);
    }

    std::map<size_t,hp_calibration_pairs_t> calibration_pairs;
    auto start = std::lower_bound(calibration_starts.begin(), calibration_starts.end(), chunk_beg);
    for (; start != calibration_starts.end() && *start < chunk_end; ++start) {
        size_t idx = std::lower_bound(hp_run_begs.begin(), hp_run_begs.end(), *start) - hp_run_begs.begin();
        calibration_pairs[idx];
    }

    open_samFile_t* alignment_file = bam_pool->get_bam_reader(id);
    read_mates(contig_id);
    try {
        const mate_map_t& mateseqs_w_mapq_chr = mateseqs_w_mapq[contig_id];
        int min_anchor_mapq = config->high_confidence_mapq;
        hts_pos_t query_beg = std::max((hts_pos_t) 0, hp_runs.front().beg - stats->max_is);
        hts_pos_t query_end = std::min(contig_len, hp_runs.back().end + stats->max_is);
        std::stringstream region_ss;
        region_ss << contig_name << ":" << query_beg + 1 << "-" << query_end;
        std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> iter(sam_itr_querys(alignment_file->idx, alignment_file->header, region_ss.str().c_str()), &hts_itr_destroy);
        if (!iter) throw std::runtime_error("Unable to query alignments for " + contig_name + ".");

        std::unique_ptr<bam1_t, decltype(&bam_destroy1)> read(bam_init1(), &bam_destroy1);
        if (!read) throw std::runtime_error("Unable to allocate an alignment record.");

        int read_status;
        while ((read_status = sam_itr_next(alignment_file->file, iter.get(), read.get())) >= 0) {
            if (is_unmapped(read.get()) || !is_primary(read.get()) || read->core.l_qseq <= 0) continue;
            if (!is_proper_pair(read.get(), stats->min_is, stats->max_is)) continue;

            hts_pos_t read_beg = read->core.pos;
            hts_pos_t read_end = bam_endpos(read.get());
            size_t hp_idx = std::upper_bound(hp_run_ends.begin(), hp_run_ends.end(), read_beg) - hp_run_ends.begin();
            for (; hp_idx < hp_runs.size() && hp_runs[hp_idx].beg < read_end; hp_idx++) {
                hp_run_t& hp_run = hp_runs[hp_idx];
                add_hp_5p_blocker_evidence(read.get(), hp_run, *config, *stats);
            }
        }
        if (read_status < -1) throw std::runtime_error("Error while reading alignments for " + contig_name + ".");

        iter.reset(sam_itr_querys(alignment_file->idx, alignment_file->header, region_ss.str().c_str()));
        if (!iter) throw std::runtime_error("Unable to query alignments for " + contig_name + ".");
        while ((read_status = sam_itr_next(alignment_file->file, iter.get(), read.get())) >= 0) {
            if (is_unmapped(read.get()) || !is_primary(read.get()) || read->core.l_qseq <= 0) continue;

            hts_pos_t read_beg = read->core.pos;
            hts_pos_t read_end = bam_endpos(read.get());
            size_t hp_idx = std::upper_bound(hp_run_ends.begin(), hp_run_ends.end(), read_beg) - hp_run_ends.begin();
            for (; hp_idx < hp_runs.size() && hp_runs[hp_idx].beg < read_end; hp_idx++) {
                hp_run_t& hp_run = hp_runs[hp_idx];

                hp_read_info_t hp_read_info = estimate_hp_read_for_calibration(read.get(), hp_run, contig_seq, contig_len, *config);
                if (!is_usable_hp_read(hp_read_info, config->min_clip_len, config->max_seq_error)) continue;
                hp_run.usable_reads++;
                hp_run.hp_len_counts[hp_read_info.hp_len]++;
                hp_run.direct_usable_reads++;
                hp_run.direct_hp_len_counts[hp_read_info.hp_len]++;
                auto sample = calibration_pairs.find(hp_idx);
                if (sample != calibration_pairs.end()) record_hp_calibration_mate(sample->second, read.get(), hp_read_info.hp_len);
                if (hp_run.usable_reads > max_hp_reads_per_locus) {
                    hp_run.observations_by_hp_len.clear();
                    continue;
                }
                bool is_reverse = bam_is_rev(read.get());
                int left_tail_len = is_reverse ? hp_read_info.tail_3p_len : hp_read_info.tail_5p_len;
                int right_tail_len = is_reverse ? hp_read_info.tail_5p_len : hp_read_info.tail_3p_len;
                const uint8_t* bam_quals = bam_get_qual(read.get());
                std::vector<uint8_t> quals(bam_quals, bam_quals + read->core.l_qseq);
                std::vector<uint8_t> original_quals;
                if (std::find(quals.begin(), quals.end(), uint8_t(255)) != quals.end()) original_quals = quals;
                std::replace(quals.begin(), quals.end(), uint8_t(255), uint8_t(0));
                hp_run.observations_by_hp_len[hp_read_info.hp_len].push_back({hp_read_info.read.seq, quals, left_tail_len, is_reverse, double(hp_read_info.tail_3p_mismatches) / hp_read_info.tail_3p_len, right_tail_len, std::move(original_quals)});
            }

            if (read->core.qual < min_anchor_mapq || !is_dc_pair(read.get()) || mateseqs_w_mapq_chr.empty()) continue;
            std::string mate_qname = get_mate_lookup_qname(read.get());
            auto mate_it = mateseqs_w_mapq_chr.find(mate_qname);
            if (mate_it == mateseqs_w_mapq_chr.end()) continue;

            if (!bam_is_rev(read.get())) {
                hts_pos_t min_hp_beg = read->core.pos + stats->read_len / 2;
                hts_pos_t max_hp_beg = read->core.pos + stats->max_is;
                size_t rescue_hp_idx = std::lower_bound(hp_run_begs.begin(), hp_run_begs.end(), min_hp_beg) - hp_run_begs.begin();
                for (; rescue_hp_idx < hp_runs.size() && hp_runs[rescue_hp_idx].beg <= max_hp_beg; rescue_hp_idx++) {
                    add_rescued_hp_read(hp_runs[rescue_hp_idx], mate_it->second, false,
                        contig_seq, contig_len, stats->read_len, config->min_clip_len, config->max_seq_error,
                        aligner, filter, max_hp_reads_per_locus);
                }
            } else {
                hts_pos_t min_hp_end = read_end - stats->max_is;
                hts_pos_t max_hp_end = read_end - stats->read_len / 2;
                size_t rescue_hp_idx = std::lower_bound(hp_run_ends.begin(), hp_run_ends.end(), min_hp_end) - hp_run_ends.begin();
                for (; rescue_hp_idx < hp_runs.size() && hp_runs[rescue_hp_idx].end <= max_hp_end; rescue_hp_idx++) {
                    add_rescued_hp_read(hp_runs[rescue_hp_idx], mate_it->second, true,
                        contig_seq, contig_len, stats->read_len, config->min_clip_len, config->max_seq_error,
                        aligner, filter, max_hp_reads_per_locus);
                }
            }
        }
        if (read_status < -1) throw std::runtime_error("Error while reading alignments for " + contig_name + ".");
        result = postprocess_hp_runs(hp_runs, contig_name, contig_seq, contig_len, config, stats, aligner, filter, false, hp_tail_quality_model_t());
    } catch (...) {
        release_mates(contig_id);
        throw;
    }
    release_mates(contig_id);
    std::ostringstream rows;
    rows << std::setprecision(15);
    for (const auto& sample : calibration_pairs) {
        const hp_run_t& run = hp_runs[sample.first];
        hp_run_measurement_t measurement;
        measurement.raw_counts = run.direct_hp_len_counts;
        for (const auto& entry : sample.second) {
            const auto& pair = entry.second;
            if (pair.count[0] != 1 || pair.count[1] != 1) continue;
            measurement.paired_read_counts[pair.hp_len[0]]++;
            measurement.paired_read_counts[pair.hp_len[1]]++;
        }
        rows << contig_name << '\t' << run.beg << '\t' << run.base << '\t' << run.end - run.beg << '\t';
        write_hp_calibration_counts(rows, measurement.raw_counts);
        rows << '\t';
        write_hp_calibration_counts(rows, measurement.fragment_weighted_counts());
        rows << '\n';
    }
    result.calibration_rows = rows.str();
    for (const hp_run_t& hp_run : hp_runs) {
        int n = hp_run.direct_usable_reads;
        if (n < 10) continue;
        int ref_hp_len = hp_run.end - hp_run.beg;
        int max_nonref_count = 0;
        for (const auto& hp_len_count : hp_run.direct_hp_len_counts) {
            if (hp_len_count.first != ref_hp_len) max_nonref_count = std::max(max_nonref_count, hp_len_count.second);
        }
        if (max_nonref_count >= 0.25 * n) continue;
        int base = base_to_index(hp_run.base);
        int hp_len_bin = std::min(ref_hp_len, 30);
        result.stutter_tot[base][hp_len_bin] += n;
        for (const auto& hp_len_count : hp_run.direct_hp_len_counts) {
            int delta = std::max(-3, std::min(3, hp_len_count.first - ref_hp_len));
            result.stutter_cnt[base][hp_len_bin][delta + 3] += hp_len_count.second;
        }
    }
    if (keep_candidate_runs) {
        result.candidate_chunk.contig_name = contig_name;
        result.candidate_chunk.hp_runs = retain_candidate_hp_runs(hp_runs, max_hp_reads_per_locus, config->min_sv_size);
    }
    return result;
}

std::array<hp_mismatch_rates_by_len_t, 6> collect_dnr_tail_rates(int id, std::string contig_name, char* contig_seq, hts_pos_t contig_len, hts_pos_t chunk_beg, hts_pos_t chunk_end, config_t* config, stats_t* stats, bam_pool_t* bam_pool) {
    std::array<hp_mismatch_rates_by_len_t, 6> rates_by_class;
    hp_memory_cleanup_t cleanup;
    std::array<std::vector<bool>, 6> seen_units;
    open_samFile_t* alignment_file = bam_pool->get_bam_reader(id);
    std::unique_ptr<bam1_t, decltype(&bam_destroy1)> read(bam_init1(), &bam_destroy1);
    if (!read) throw std::runtime_error("Unable to allocate an alignment record.");
    int max_depth = 2 * stats->get_max_depth(contig_name);

    // Find maximal alternating runs, extending past the chunk boundary to measure their full length.
    for (hts_pos_t beg = chunk_beg; beg < chunk_end && beg + 1 < contig_len;) {
        int ref_class = dnr_class_idx(contig_seq[beg], contig_seq[beg + 1]);
        // A run starting in the preceding chunk is owned by that chunk.
        if (ref_class < 0 || (beg > 0 && contig_seq[beg + 1] == contig_seq[beg - 1])) {
            beg++;
            continue;
        }
        hts_pos_t end = beg + 2;
        while (end < contig_len && contig_seq[end] == contig_seq[end - 2]) end++;
        int units = (end - beg) / 2;
        if (units >= MIN_CONSENSUS_DNR_UNITS) {
            // Sample only the first locus of each reference class and unit count within this chunk.
            if (seen_units[ref_class].size() <= units) seen_units[ref_class].resize(units + 1, false);
            if (!seen_units[ref_class][units]) {
                seen_units[ref_class][units] = true;
                std::string region = contig_name + ":" + std::to_string(beg + 1) + "-" + std::to_string(end);
                std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> iter(sam_itr_querys(alignment_file->idx, alignment_file->header, region.c_str()), &hts_itr_destroy);
                if (!iter) throw std::runtime_error("Unable to query alignments for " + region + ".");
                struct dnr_observation_t {
                    std::string flank, tail;
                    std::vector<uint8_t> flank_quals;
                    int sequenced_class;
                    bool is_reverse;
                };
                std::map<int, std::vector<dnr_observation_t>> observations_by_units;
                int primary_reads = 0, status;
                while ((status = sam_itr_next(alignment_file->file, iter.get(), read.get())) >= 0) {
                    if (is_unmapped(read.get()) || !is_primary(read.get())) continue;
                    // Count all overlapping primary reads before applying calibration filters.
                    if (++primary_reads > max_depth) break;
                    if ((read->core.flag & BAM_FDUP) || read->core.qual < 20 || read->core.l_qseq <= 0) continue;

                    // Use the complete aligned repeat span, so substitutions inside it do not shorten the run.
                    // Include insertions at its boundaries or inside it, but reject deletions crossing either boundary.
                    bool is_reverse = bam_is_rev(read.get());
                    std::string seq = get_sequence(read.get());
                    std::vector<hts_pos_t> qpos_to_rpos(seq.length(), -1);
                    hts_pos_t rpos = read->core.pos;
                    int qpos = 0, repeat_beg = -1, repeat_end = -1, left_clip = 0, right_clip = 0;
                    bool invalid_indel = false;
                    std::array<std::array<int, 4>, 2> aligned_base_counts{};
                    std::vector<std::pair<int, int>> repeat_insertions;
                    uint32_t* cigar = bam_get_cigar(read.get());
                    for (uint32_t c = 0; c < read->core.n_cigar; c++) {
                        int op = bam_cigar_op(cigar[c]), len = bam_cigar_oplen(cigar[c]);
                        int query_beg = -1, query_end = -1;
                        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                            for (int pos = 0; pos < len; pos++) qpos_to_rpos[qpos + pos] = rpos + pos;
                            hts_pos_t overlap_beg = std::max(rpos, beg), overlap_end = std::min(rpos + len, end);
                            if (overlap_beg < overlap_end) {
                                query_beg = qpos + overlap_beg - rpos;
                                query_end = qpos + overlap_end - rpos;
                            }
                        } else if (op == BAM_CINS && beg <= rpos && rpos <= end) {
                            query_beg = qpos;
                            query_end = qpos + len;
                            repeat_insertions.push_back({query_beg, query_end});
                        } else if ((op == BAM_CDEL || op == BAM_CREF_SKIP) && rpos < end && rpos + len > beg) {
                            if (op == BAM_CREF_SKIP || rpos < beg || rpos + len > end) invalid_indel = true;
                        }
                        if (query_beg >= 0) {
                            if (repeat_beg < 0) repeat_beg = query_beg;
                            repeat_end = query_end;
                            if (op != BAM_CINS) {
                                for (int q = query_beg; q < query_end; q++) {
                                    int base = base_to_index(seq[q]);
                                    if (base >= 0) aligned_base_counts[(q - repeat_beg) % 2][base]++;
                                }
                            }
                        }
                        if (op == BAM_CSOFT_CLIP) {
                            if (qpos == 0) left_clip = len;
                            if (qpos + len == seq.length()) right_clip = len;
                        }
                        if (bam_cigar_type(op) & 1) qpos += len;
                        if (bam_cigar_type(op) & 2) rpos += len;
                    }
                    if (invalid_indel || repeat_beg < 0 || repeat_end > seq.length() || repeat_end - repeat_beg < 2) continue;

                    // Validate inserted sequence against the repeat phase; aligned substitutions remain inside the span.
                    int anchor_beg = repeat_beg;
                    // Infer each phase from aligned bases, so an insertion or an isolated error cannot set the motif.
                    char repeat_bases[2];
                    for (int phase = 0; phase < 2; phase++) {
                        const auto& counts = aligned_base_counts[phase];
                        auto best = std::max_element(counts.begin(), counts.end());
                        repeat_bases[phase] = *best > 0 ? "ACGT"[best - counts.begin()] : 'N';
                    }
                    if (dnr_class_idx(repeat_bases[0], repeat_bases[1]) < 0) continue;
                    for (const auto& insertion : repeat_insertions) {
                        for (int q = insertion.first; q < insertion.second; q++) {
                            if (seq[q] != repeat_bases[(q - anchor_beg) % 2]) invalid_indel = true;
                        }
                    }
                    if (invalid_indel) continue;

                    // Extend only into soft clips; matching bases aligned outside the reference run remain in the flanks.
                    while (repeat_beg > 0 && repeat_beg - 1 < left_clip && seq[repeat_beg - 1] == repeat_bases[(anchor_beg - repeat_beg + 1) % 2]) repeat_beg--;
                    while (repeat_end < seq.length() && repeat_end >= seq.length() - right_clip && seq[repeat_end] == repeat_bases[(repeat_end - anchor_beg) % 2]) repeat_end++;
                    int sequenced_class = is_reverse ? dnr_class_idx(complement_hp_base(repeat_bases[0]), complement_hp_base(repeat_bases[1])) : dnr_class_idx(repeat_bases[0], repeat_bases[1]);
                    int run_len = repeat_end - repeat_beg;
                    int flank_len = is_reverse ? seq.length() - repeat_end : repeat_beg;
                    int tail_len = is_reverse ? repeat_beg : seq.length() - repeat_end;
                    if (flank_len < config->min_clip_len || tail_len < config->min_clip_len) continue; // Also excludes repeats continuing to either read end.

                    // Match HP's 5' check: follow the alignment, or remap a clipped flank next to the repeat with zero leeway.
                    int flank_mismatches = is_reverse ? tail_mismatch_count_from_mapping(seq, qpos_to_rpos, contig_seq, contig_len, repeat_end, seq.length(), false, left_clip > 0, right_clip > 0, 0, end) : tail_mismatch_count_from_mapping(seq, qpos_to_rpos, contig_seq, contig_len, 0, repeat_beg, true, left_clip > 0, right_clip > 0, 0, beg);
                    if (flank_mismatches > config->max_seq_error * flank_len) continue;
                    // Store only flank and tail bases, ordered outward from the repeat on the reference strand.
                    const uint8_t* bam_quals = bam_get_qual(read.get());
                    std::string flank(flank_len, 'N'), tail(tail_len, 'N');
                    std::vector<uint8_t> flank_quals(flank_len);
                    for (int pos = 0; pos < flank_len; pos++) {
                        int q = is_reverse ? repeat_end + pos : repeat_beg - 1 - pos;
                        flank[pos] = seq[q];
                        flank_quals[pos] = bam_quals[q];
                    }
                    for (int pos = 0; pos < tail_len; pos++) {
                        int q = is_reverse ? repeat_beg - 1 - pos : repeat_end + pos;
                        tail[pos] = seq[q];
                    }
                    std::replace(flank_quals.begin(), flank_quals.end(), uint8_t(255), uint8_t(0));
                    observations_by_units[run_len / 2].push_back({std::move(flank), std::move(tail), std::move(flank_quals), sequenced_class, is_reverse});
                }
                if (status < -1) throw std::runtime_error("Error while reading alignments for " + region + ".");
                // Discard the whole locus if any primary overlaps push it above the depth limit.
                if (primary_reads <= max_depth) {
                    for (const auto& group : observations_by_units) {
                        // Both sides start at the repeat boundary, so every flank has offset zero.
                        // Only 5' bases vote, so each tail is scored against independent opposite-side evidence.
                        std::array<std::vector<std::string>, 2> flank_seqs;
                        std::array<std::vector<const uint8_t*>, 2> flank_quals;
                        for (const dnr_observation_t& observation : group.second) {
                            int side = observation.is_reverse ? 1 : 0;
                            flank_seqs[side].push_back(observation.flank);
                            flank_quals[side].push_back(observation.flank_quals.data());
                        }
                        std::array<std::string, 2> flank_consensuses;
                        for (int side = 0; side < 2; side++) {
                            positional_consensus_t consensus = build_positional_consensus(flank_seqs[side], flank_quals[side], std::vector<hts_pos_t>(flank_seqs[side].size(), 0));
                            // Keep the contiguous flank from the repeat boundary to the first position failing both HP criteria.
                            int kept_len = 0;
                            for (int pos = 0; pos < consensus.seq.length(); pos++) {
                                if (consensus.coverage[pos] < MIN_SUPPORTING_READS && consensus.qual[pos] - 33 < 40) break;
                                kept_len++;
                            }
                            flank_consensuses[side] = consensus.seq.substr(0, kept_len);
                        }

                        // Count every retained position, walking outward from the read's own repeat boundary.
                        for (const dnr_observation_t& observation : group.second) {
                            const std::string& consensus = flank_consensuses[observation.is_reverse ? 0 : 1];
                            int compared = std::min(observation.tail.length(), consensus.length());
                            if (compared == 0) continue;
                            int mismatches = 0;
                            for (int pos = 0; pos < compared; pos++) mismatches += observation.tail[pos] != consensus[pos];
                            int cls = observation.sequenced_class, observed_units = group.first;
                            if (rates_by_class[cls].size() <= observed_units) rates_by_class[cls].resize(observed_units + 1);
                            rates_by_class[cls][observed_units].add(double(mismatches) / compared);
                        }
                    }
                }
            }
        }
        // Adjacent maximal repeats can share their boundary base.
        beg = end - 1;
    }
    return rates_by_class;
}

void write_dnr_mismatch_rate_thresholds(const std::array<std::vector<double>, 6>& thresholds_by_class, const std::string& fname) {
    std::ofstream fout(fname);
    if (!fout) throw std::runtime_error("Unable to open " + fname + " for writing.");
    fout << "UNITS\tAC\tAG\tAT\tCG\tCT\tGT\n" << std::setprecision(17);
    for (size_t units = 0; units < thresholds_by_class[0].size(); units++) {
        fout << units;
        for (int cls = 0; cls < 6; cls++) fout << "\t" << thresholds_by_class[cls][units];
        fout << "\n";
    }
    if (!fout) throw std::runtime_error("Unable to write " + fname + ".");
}

int main(int argc, char* argv[]) {
    bool thresholds_only = false;
    bool invalid_args = false;
    std::vector<std::string> positional_args;
    for (int i = 1; i < argc; i++) {
        std::string arg = argv[i];
        if (arg == "--thresholds-only" && !thresholds_only) thresholds_only = true;
        else if (arg.rfind("--", 0) == 0) invalid_args = true;
        else positional_args.push_back(arg);
    }
    if (invalid_args || (!thresholds_only && positional_args.size() != 4) || (thresholds_only && positional_args.size() != 3)) {
        std::cerr << "Usage: find_hp_indels [--thresholds-only] <workdir> <reference.fa> <alignments.bam|cram> [output.vcf.gz]\n";
        return 1;
    }

    workdir = positional_args[0];
    std::string reference_fname = positional_args[1];
    std::string alignment_fname = positional_args[2];
    std::string out_vcf_fname = thresholds_only ? "" : positional_args[3];

    config_t config;
    config.parse(workdir + "/config.txt");

    stats_t stats;
    stats.parse(workdir + "/stats.txt", config.per_contig_stats);

    contig_map_t contig_map(workdir);

    chr_seqs_map_t chr_seqs;
    chr_seqs.read_fasta_into_map(reference_fname, true, config.threads);

    bam_pool_t bam_pool(config.threads, alignment_fname, reference_fname);
    mateseqs_w_mapq.resize(contig_map.size());
    active_threads_per_chr = std::vector<int>(contig_map.size());
    mutex_per_chr = std::vector<std::mutex>(contig_map.size());
    StripedSmithWaterman::Aligner aligner(1, 4, 6, 1, false);
    StripedSmithWaterman::Filter filter;

    // Train on original qualities and retain candidate evidence for the fitted model.
    std::vector<std::future<hp_chunk_result_t>> futures;
    std::vector<hp_candidate_chunk_t> candidate_chunks;
    std::vector<std::shared_ptr<sv_t>> hp_indels;
    std::vector<std::vector<hp_read_mismatch_rate_t>> hp_indel_3p_mismatch_rates;
    hp_mismatch_rates_by_len_and_base_t threshold_estimation_rates_by_hp_len_and_base;
    hp_mismatch_rates_by_quality_t threshold_estimation_rates_by_quality;
    hp_tail_error_table_t tail_error_table;
    long long stutter_tot[4][31] = {};
    long long stutter_cnt[4][31][7] = {};
    {
        auto calibration_starts = sample_hp_calibration_runs(contig_map, chr_seqs, config);
        std::ofstream calibration(workdir + "/hp_calibration.tsv");
        calibration << "CHROM\tSTART\tBASE\tREF_LEN\tRAW_COUNTS\tFRAGMENT_COUNTS\n";
        ctpl::thread_pool thread_pool(config.threads);
        for (size_t contig_id = 0; contig_id < contig_map.size(); contig_id++) {
            std::string contig_name = contig_map.get_name(contig_id);
            hts_pos_t contig_len = chr_seqs.get_len(contig_name);
            for (hts_pos_t chunk_beg = 0; chunk_beg < contig_len; chunk_beg += CHUNK_SIZE) {
                futures.push_back(thread_pool.push(find_hp_indels_for_chunk, contig_id, contig_name, chr_seqs.get_seq(contig_name), contig_len,
                    chunk_beg, std::min(contig_len, chunk_beg + CHUNK_SIZE), &config, &stats, &bam_pool, std::ref(aligner), std::cref(filter), !thresholds_only, std::cref(calibration_starts[contig_id])));
            }
        }
        for (std::future<hp_chunk_result_t>& future : futures) {
            hp_chunk_result_t chunk_result = future.get();
            calibration << chunk_result.calibration_rows;
            if (!chunk_result.candidate_chunk.hp_runs.empty()) candidate_chunks.push_back(std::move(chunk_result.candidate_chunk));
            for (const auto& entry : chunk_result.threshold_estimation_rates_by_quality) {
                threshold_estimation_rates_by_quality[entry.first].append(entry.second);
            }
            for (const auto& entry : chunk_result.tail_error_table) {
                auto& counts = tail_error_table[entry.first];
                counts.first += entry.second.first;
                counts.second += entry.second.second;
            }
            for (int hp_base_idx = 0; hp_base_idx < 4; hp_base_idx++) {
                hp_mismatch_rates_by_len_t& threshold_estimation_rates_by_hp_len = threshold_estimation_rates_by_hp_len_and_base[hp_base_idx];
                const hp_mismatch_rates_by_len_t& chunk_threshold_estimation_rates_by_hp_len = chunk_result.threshold_estimation_rates_by_hp_len_and_base[hp_base_idx];
                if (threshold_estimation_rates_by_hp_len.size() < chunk_threshold_estimation_rates_by_hp_len.size()) threshold_estimation_rates_by_hp_len.resize(chunk_threshold_estimation_rates_by_hp_len.size());
                for (int hp_len = 0; hp_len < chunk_threshold_estimation_rates_by_hp_len.size(); hp_len++) {
                    threshold_estimation_rates_by_hp_len[hp_len].append(chunk_threshold_estimation_rates_by_hp_len[hp_len]);
                }
                for (int hp_len = MIN_REF_HP_LEN; hp_len <= 30; hp_len++) {
                    stutter_tot[hp_base_idx][hp_len] += chunk_result.stutter_tot[hp_base_idx][hp_len];
                    for (int delta_idx = 0; delta_idx < 7; delta_idx++) stutter_cnt[hp_base_idx][hp_len][delta_idx] += chunk_result.stutter_cnt[hp_base_idx][hp_len][delta_idx];
                }
            }
        }
        futures.clear();
        thread_pool.stop(true);
        calibration.close();
        if (!calibration) throw std::runtime_error("Unable to write " + workdir + "/hp_calibration.tsv.");
    }
    size_t hp_len_count = MIN_REF_HP_LEN + 1;
    for (const hp_mismatch_rates_by_len_t& rates_by_hp_len : threshold_estimation_rates_by_hp_len_and_base) hp_len_count = std::max(hp_len_count, rates_by_hp_len.size());
    for (hp_mismatch_rates_by_len_t& rates_by_hp_len : threshold_estimation_rates_by_hp_len_and_base) rates_by_hp_len.resize(hp_len_count);
    std::array<std::vector<double>, 4> hp_mismatch_rate_thresholds_by_base;
    for (int hp_base_idx = 0; hp_base_idx < 4; hp_base_idx++) hp_mismatch_rate_thresholds_by_base[hp_base_idx] = estimate_hp_mismatch_rate_thresholds(threshold_estimation_rates_by_hp_len_and_base[hp_base_idx], config.max_seq_error);
    write_hp_mismatch_rate_thresholds(hp_mismatch_rate_thresholds_by_base, workdir + "/" + HP_MISMATCH_RATE_THRESHOLDS_FILENAME);
    {
        auto hp_quality_mismatch_rate_thresholds = estimate_hp_quality_mismatch_rate_thresholds(threshold_estimation_rates_by_quality, hp_mismatch_rate_thresholds_by_base, config.max_seq_error);
        write_hp_quality_mismatch_rate_thresholds(hp_quality_mismatch_rate_thresholds, workdir + "/" + HP_QUALITY_MISMATCH_RATE_THRESHOLDS_FILENAME);
    }
    write_hp_tail_error_table(tail_error_table, workdir + "/hp_3p_tail_error_probabilities.txt");
    write_hp_stutter_profile(stutter_tot, stutter_cnt, workdir + "/" + HP_STUTTER_PROFILE_FILENAME);
    hp_mismatch_rates_by_len_and_base_t().swap(threshold_estimation_rates_by_hp_len_and_base);
    hp_mismatch_rates_by_quality_t().swap(threshold_estimation_rates_by_quality);
    if (thresholds_only) hp_tail_error_table_t().swap(tail_error_table);
    trim_hp_memory();

    // Train DNR thresholds in a separate pass over the same chunks, including thresholds-only runs.
    std::vector<std::future<std::array<hp_mismatch_rates_by_len_t, 6>>> dnr_futures;
    std::array<hp_mismatch_rates_by_len_t, 6> dnr_rates_by_class;
    {
        ctpl::thread_pool thread_pool(config.threads);
        for (size_t contig_id = 0; contig_id < contig_map.size(); contig_id++) {
            std::string contig_name = contig_map.get_name(contig_id);
            hts_pos_t contig_len = chr_seqs.get_len(contig_name);
            for (hts_pos_t chunk_beg = 0; chunk_beg < contig_len; chunk_beg += CHUNK_SIZE) {
                dnr_futures.push_back(thread_pool.push(collect_dnr_tail_rates, contig_name, chr_seqs.get_seq(contig_name), contig_len, chunk_beg, std::min(contig_len, chunk_beg + CHUNK_SIZE), &config, &stats, &bam_pool));
            }
        }
        // Combine chunk observations in submission order while the remaining workers run.
        for (auto& future : dnr_futures) {
            auto chunk_rates = future.get();
            for (int cls = 0; cls < 6; cls++) {
                if (dnr_rates_by_class[cls].size() < chunk_rates[cls].size()) dnr_rates_by_class[cls].resize(chunk_rates[cls].size());
                for (size_t units = 0; units < chunk_rates[cls].size(); units++) dnr_rates_by_class[cls][units].append(chunk_rates[cls][units]);
            }
        }
        dnr_futures.clear();
        thread_pool.stop(true);
    }
    // Give every TSV column the same row range and reuse the HP estimator's pooling and robust limits.
    size_t unit_count = MIN_REF_HP_LEN + 1;
    for (const auto& rates : dnr_rates_by_class) unit_count = std::max(unit_count, rates.size());
    std::array<std::vector<double>, 6> dnr_thresholds_by_class;
    for (int cls = 0; cls < 6; cls++) {
        dnr_rates_by_class[cls].resize(unit_count);
        dnr_thresholds_by_class[cls] = estimate_hp_mismatch_rate_thresholds(dnr_rates_by_class[cls], config.max_seq_error);
    }
    write_dnr_mismatch_rate_thresholds(dnr_thresholds_by_class, workdir + "/" + DNR_MISMATCH_RATE_THRESHOLDS_FILENAME);
    std::array<hp_mismatch_rates_by_len_t, 6>().swap(dnr_rates_by_class);
    std::array<std::vector<double>, 6>().swap(dnr_thresholds_by_class);
    trim_hp_memory();
    if (thresholds_only) return 0;
    hp_mismatch_rate_thresholds_t hp_mismatch_rate_thresholds(workdir);
    hp_tail_quality_model_t quality_model = make_hp_tail_quality_model(tail_error_table);
    hp_tail_error_table_t().swap(tail_error_table);
    trim_hp_memory();
    {
        ctpl::thread_pool thread_pool(config.threads);
        for (hp_candidate_chunk_t& chunk : candidate_chunks) {
            futures.push_back(thread_pool.push([&chunk, &chr_seqs, &config, &stats, &aligner, &filter, &quality_model](int id) {
                // Own the evidence locally so it is freed as soon as this chunk finishes.
                hp_memory_cleanup_t cleanup;
                std::vector<hp_run_t> hp_runs = std::move(chunk.hp_runs);
                return postprocess_hp_runs(hp_runs, chunk.contig_name, chr_seqs.get_seq(chunk.contig_name), chr_seqs.get_len(chunk.contig_name), &config, &stats, aligner, filter, true, quality_model);
            }));
        }
        for (std::future<hp_chunk_result_t>& future : futures) {
            hp_chunk_result_t chunk_result = future.get();
            hp_indels.insert(hp_indels.end(), chunk_result.hp_indels.begin(), chunk_result.hp_indels.end());
            hp_indel_3p_mismatch_rates.insert(hp_indel_3p_mismatch_rates.end(), std::make_move_iterator(chunk_result.hp_indel_3p_mismatch_rates.begin()), std::make_move_iterator(chunk_result.hp_indel_3p_mismatch_rates.end()));
        }
        futures.clear();
        thread_pool.stop(true);
    }
    candidate_chunks.clear();
    std::vector<std::shared_ptr<sv_t>> filtered_hp_indels;
    for (int hp_indel_idx = 0; hp_indel_idx < hp_indels.size(); hp_indel_idx++) {
        std::shared_ptr<sv_t>& hp_indel = hp_indels[hp_indel_idx];
        int hp_len = hp_indel->sample_info.alt1_hp_len_mode;
        if (hp_len < 0) continue;

        int passing_reads = 0;
        for (const hp_read_mismatch_rate_t& read_rate : hp_indel_3p_mismatch_rates[hp_indel_idx]) {
            int hp_base_idx = read_rate.sequenced_hp_base_idx;
            if (hp_base_idx < 0 || hp_len >= hp_mismatch_rate_thresholds_by_base[hp_base_idx].size()) continue;
            if (read_rate.rate <= hp_mismatch_rate_thresholds.get_threshold(hp_len, "ACGT"[hp_base_idx], read_rate.average_original_quality)) {
                passing_reads++;
            }
        }
        if (passing_reads < MIN_SUPPORTING_READS) continue;
        filtered_hp_indels.push_back(hp_indel);
    }
    hp_indels = std::move(filtered_hp_indels);
    std::string command;
    for (int i = 0; i < argc; i++) {
        if (!command.empty()) command += " ";
        command += argv[i];
    }
    std::unique_ptr<bcf_hdr_t, decltype(&bcf_hdr_destroy)> hdr( generate_vcf_header(chr_seqs, "", config, command), &bcf_hdr_destroy);
    std::sort(hp_indels.begin(), hp_indels.end(), [&hdr](const std::shared_ptr<sv_t>& a, const std::shared_ptr<sv_t>& b) {
        int a_rid = bcf_hdr_name2id(hdr.get(), a->chr.c_str());
        int b_rid = bcf_hdr_name2id(hdr.get(), b->chr.c_str());
        if (a_rid != b_rid) return a_rid < b_rid;
        return sv_output_order(a, b);
    });
    std::unique_ptr<htsFile, decltype(&hts_close)> out(bcf_open(out_vcf_fname.c_str(), "wz"), &hts_close);
    if (!out) throw std::runtime_error("Unable to open " + out_vcf_fname + " for writing.");
    if (hts_set_threads(out.get(), std::max(1, std::min(config.threads, 4))) != 0) {
        throw std::runtime_error("Unable to enable threaded VCF compression.");
    }
    if (bcf_hdr_write(out.get(), hdr.get()) != 0) {
        throw std::runtime_error("Unable to write the VCF header to " + out_vcf_fname + ".");
    }
    std::unique_ptr<bcf1_t, decltype(&bcf_destroy)> record(bcf_init(), &bcf_destroy);
    if (!record) throw std::runtime_error("Unable to allocate a VCF record.");
    for (size_t i = 0; i < hp_indels.size(); i++) {
        std::shared_ptr<sv_t>& hp_indel = hp_indels[i];
        hp_indel->id = "HP_" + hp_indel->svtype() + "_" + std::to_string(i + 1);
        hp_indel->sample_info.gt.clear();
        sv2bcf(hdr.get(), record.get(), hp_indel.get(), chr_seqs.get_seq(hp_indel->chr));
        int hp_ref_range[] = {(int) hp_indel->hp_ref_beg + 1, (int) hp_indel->hp_ref_end + 1};
        bcf_update_info_int32(hdr.get(), record.get(), "HP_REF_RANGE", hp_ref_range, 2);
        if (bcf_write(out.get(), hdr.get(), record.get()) != 0) {
            throw std::runtime_error("Unable to write VCF record " + hp_indel->id + ".");
        }
    }
    out.reset();

    if (tbx_index_build(out_vcf_fname.c_str(), 0, &tbx_conf_vcf) != 0) {
        throw std::runtime_error("Unable to index " + out_vcf_fname + ".");
    }
    exit_without_cleanup();
}
