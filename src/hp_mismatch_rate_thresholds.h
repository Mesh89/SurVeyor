#ifndef HP_MISMATCH_RATE_THRESHOLDS_H
#define HP_MISMATCH_RATE_THRESHOLDS_H

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "hp_read_info.h"
#include "consensus.h"
#include "region_read_cache.h"
#include "sw_utils.h"
#include "ungapped_alignment.h"
#include "var_utils.h"

static const char HP_MISMATCH_RATE_THRESHOLDS_FILENAME[] = "hp_3p_mismatch_rate_thresholds.tsv";
static const char HP_QUALITY_MISMATCH_RATE_THRESHOLDS_FILENAME[] = "hp_3p_quality_mismatch_rate_thresholds.tsv";
static const char HP_STUTTER_PROFILE_FILENAME[] = "hp_stutter_profile.tsv";
static const char DNR_MISMATCH_RATE_THRESHOLDS_FILENAME[] = "dnr_3p_mismatch_rate_thresholds.tsv";
const int HP_TAIL_QUALITY_BIN_SIZE = 5;
const int HP_TAIL_QUALITY_BIN_COUNT = 255 / HP_TAIL_QUALITY_BIN_SIZE;
const int MIN_CONSENSUS_DNR_UNITS = 4;

struct hp_quality_mismatch_rate_threshold_t {
    uint64_t observations;
    double threshold;
    bool estimated;
};

using hp_quality_mismatch_rate_threshold_table_t = std::map<std::array<int, 3>, hp_quality_mismatch_rate_threshold_t>; // Sequenced base, corrected HP length, quality bin.

inline double average_original_tail_quality(const uint8_t* quals, int beg, int end) {
    if (quals == nullptr) return -1.0;
    double sum = 0;
    for (int pos = beg; pos < end; pos++) {
        if (quals[pos] == 255) return -1.0;
        sum += quals[pos];
    }
    return sum / (end - beg);
}

// Merge the two phases of each repeat; reverse-complement classes remain distinct.
inline int dnr_class_idx(char first, char second) {
    if (first > second) std::swap(first, second);
    if (first == 'A' && second == 'C') return 0;
    if (first == 'A' && second == 'G') return 1;
    if (first == 'A' && second == 'T') return 2;
    if (first == 'C' && second == 'G') return 3;
    if (first == 'C' && second == 'T') return 4;
    if (first == 'G' && second == 'T') return 5;
    return -1;
}

struct hp_mismatch_rate_thresholds_t {
    std::array<std::vector<double>, 4> thresholds_by_base;
    hp_quality_mismatch_rate_threshold_table_t quality_thresholds;
    std::array<std::vector<double>, 6> dnr_thresholds_by_class;

    explicit hp_mismatch_rate_thresholds_t(const std::string& workdir) {
        load(workdir + "/" + HP_MISMATCH_RATE_THRESHOLDS_FILENAME);
        load_quality(workdir + "/" + HP_QUALITY_MISMATCH_RATE_THRESHOLDS_FILENAME);
        load_dnr(workdir + "/" + DNR_MISMATCH_RATE_THRESHOLDS_FILENAME);
    }

    void load(const std::string& fname) {
        std::ifstream fin(fname);
        if (!fin) throw std::runtime_error("Unable to open " + fname + ".");

        std::string hp_len_header, a_header, c_header, g_header, t_header;
        if (!(fin >> hp_len_header >> a_header >> c_header >> g_header >> t_header) || hp_len_header != "HP_LEN" || a_header != "A" || c_header != "C" || g_header != "G" || t_header != "T") {
            throw std::runtime_error("Invalid header in " + fname + ".");
        }

        for (std::vector<double>& thresholds : thresholds_by_base) thresholds.clear();
        int hp_len;
        double thresholds[4];
        int expected_hp_len = 0;
        while (fin >> hp_len) {
            if (!(fin >> thresholds[0] >> thresholds[1] >> thresholds[2] >> thresholds[3])) throw std::runtime_error("Invalid data in " + fname + ".");
            if (hp_len != expected_hp_len) throw std::runtime_error("Invalid HP length in " + fname + ".");
            for (int hp_base_idx = 0; hp_base_idx < 4; hp_base_idx++) {
                if (!std::isfinite(thresholds[hp_base_idx]) || thresholds[hp_base_idx] < 0 || thresholds[hp_base_idx] > 1) throw std::runtime_error("Invalid threshold in " + fname + ".");
                thresholds_by_base[hp_base_idx].push_back(thresholds[hp_base_idx]);
            }
            expected_hp_len++;
        }
        if (!fin.eof()) throw std::runtime_error("Invalid data in " + fname + ".");
        if (expected_hp_len == 0) throw std::runtime_error("No HP mismatch-rate thresholds in " + fname + ".");
    }

    void load_quality(const std::string& fname) {
        quality_thresholds.clear();
        std::ifstream fin(fname);
        if (!fin) return; // Older workdirs contain only the base x HP-length table.
        std::string header[7];
        const char* expected[] = {"HP_BASE", "HP_LEN", "AVG_QUAL_MIN", "AVG_QUAL_MAX", "OBSERVATIONS", "THRESHOLD", "SOURCE"};
        for (int i = 0; i < 7; i++) if (!(fin >> header[i]) || header[i] != expected[i]) throw std::runtime_error("Invalid header in " + fname + ".");
        std::string base, source;
        int hp_len, qual_min, qual_max;
        int64_t observations;
        double threshold;
        while (fin >> base) {
            if (!(fin >> hp_len >> qual_min >> qual_max >> observations >> threshold >> source) || base.size() != 1 || get_base_idx(base[0]) < 0 || hp_len < 0 || qual_min < 0 || qual_max > 255 || qual_min % HP_TAIL_QUALITY_BIN_SIZE != 0 || qual_max != qual_min + HP_TAIL_QUALITY_BIN_SIZE || observations < 0 || !std::isfinite(threshold) || threshold < 0 || threshold > 1 || (source != "estimated" && source != "inherited")) throw std::runtime_error("Invalid data in " + fname + ".");
            if (!quality_thresholds.emplace(std::array<int, 3>{get_base_idx(base[0]), hp_len, qual_min / HP_TAIL_QUALITY_BIN_SIZE}, hp_quality_mismatch_rate_threshold_t{uint64_t(observations), threshold, source == "estimated"}).second) throw std::runtime_error("Duplicate HP quality bin in " + fname + ".");
        }
        if (!fin.eof()) throw std::runtime_error("Invalid data in " + fname + ".");
    }

    void load_dnr(const std::string& fname) {
        std::ifstream fin(fname);
        if (!fin) throw std::runtime_error("Unable to open " + fname + ".");

        std::string header[7];
        const char* expected[] = {"UNITS", "AC", "AG", "AT", "CG", "CT", "GT"};
        for (int i = 0; i < 7; i++) if (!(fin >> header[i]) || header[i] != expected[i]) throw std::runtime_error("Invalid header in " + fname + ".");
        int units, expected_units = 0;
        while (fin >> units) {
            if (units != expected_units++) throw std::runtime_error("Invalid DNR unit count in " + fname + ".");
            for (std::vector<double>& thresholds : dnr_thresholds_by_class) {
                double threshold;
                if (!(fin >> threshold) || !std::isfinite(threshold) || threshold < 0 || threshold > 1) throw std::runtime_error("Invalid threshold in " + fname + ".");
                thresholds.push_back(threshold);
            }
        }
        if (!fin.eof() || expected_units == 0) throw std::runtime_error("Invalid data in " + fname + ".");
    }

    double get_threshold(int hp_len, char hp_base) const {
        if (hp_len < 0) throw std::invalid_argument("HP length cannot be negative.");
        int hp_base_idx = get_base_idx(hp_base);
        if (hp_base_idx < 0) throw std::invalid_argument("HP base must be A, C, G, or T.");
        const std::vector<double>& thresholds = thresholds_by_base[hp_base_idx];
        return thresholds[std::min<size_t>(hp_len, thresholds.size() - 1)];
    }

    double get_threshold(int hp_len, char hp_base, double average_quality) const {
        double fallback = get_threshold(hp_len, hp_base);
        if (average_quality < 0 || quality_thresholds.empty()) return fallback;
        int base_idx = get_base_idx(hp_base);
        int quality_bin = int(average_quality / HP_TAIL_QUALITY_BIN_SIZE);
        auto bin = quality_thresholds.upper_bound({base_idx, hp_len, quality_bin});
        // Inherited bins must not become independent sources for missing bins.
        while (bin != quality_thresholds.begin()) {
            --bin;
            if (bin->first[0] != base_idx || bin->first[1] != hp_len) break;
            if (bin->second.estimated) return bin->second.threshold;
        }
        return fallback;
    }

    double get_dnr_threshold(int units, int class_idx) const {
        if (units < 0) throw std::invalid_argument("DNR unit count cannot be negative.");
        if (class_idx < 0 || class_idx >= dnr_thresholds_by_class.size()) throw std::invalid_argument("Invalid DNR class index.");
        const std::vector<double>& thresholds = dnr_thresholds_by_class[class_idx];
        return thresholds[std::min<size_t>(units, thresholds.size() - 1)];
    }

private:
    static int get_base_idx(char base) {
        if (base == 'A' || base == 'a') return 0;
        if (base == 'C' || base == 'c') return 1;
        if (base == 'G' || base == 'g') return 2;
        if (base == 'T' || base == 't') return 3;
        return -1;
    }
};

struct consensus_hp_region_t {
    int beg, end;
    char base;
    int period;

    consensus_hp_region_t(int beg = 0, int end = 0, char base = 'N', int period = 1) : beg(beg), end(end), base(base), period(period) {}
    int length() const { return end - beg; }
};

inline char uppercase_hp_base(char base) {
    return base >= 'a' && base <= 'z' ? base - ('a' - 'A') : base;
}

inline char complement_hp_base(char base) {
    if (base == 'A') return 'T';
    if (base == 'C') return 'G';
    if (base == 'G') return 'C';
    if (base == 'T') return 'A';
    return 'N';
}

inline std::vector<consensus_hp_region_t> find_consensus_hp_regions(const std::string& seq) {
    std::vector<consensus_hp_region_t> hp_regions;
    for (int hp_beg = 0; hp_beg < seq.length();) {
        char hp_base = uppercase_hp_base(seq[hp_beg]);
        int hp_end = hp_beg + 1;
        while (hp_end < seq.length() && uppercase_hp_base(seq[hp_end]) == hp_base) hp_end++;
        if ((hp_base == 'A' || hp_base == 'C' || hp_base == 'G' || hp_base == 'T') && hp_end - hp_beg >= 5) hp_regions.push_back({hp_beg, hp_end, hp_base});
        hp_beg = hp_end;
    }
    // Append maximal perfect DNRs, retaining any trailing partial unit in the region.
    for (int dnr_beg = 0; dnr_beg + 1 < seq.length();) {
        if (dnr_class_idx(uppercase_hp_base(seq[dnr_beg]), uppercase_hp_base(seq[dnr_beg + 1])) < 0) {
            dnr_beg++;
            continue;
        }
        int dnr_end = dnr_beg + 2;
        while (dnr_end < seq.length() && uppercase_hp_base(seq[dnr_end]) == uppercase_hp_base(seq[dnr_end - 2])) dnr_end++;
        if ((dnr_end - dnr_beg) / 2 >= MIN_CONSENSUS_DNR_UNITS) hp_regions.push_back({dnr_beg, dnr_end, 'N', 2});
        dnr_beg = dnr_end - 1; // Adjacent repeats can share their boundary base.
    }
    return hp_regions;
}

inline double ungapped_mismatch_rate_for_ref_range(const std::string& read_seq, const std::string& consensus_seq, const ungapped_aln_t& aln, int ref_beg, int ref_end) {
    int range_len = ref_end - ref_beg;
    int query_beg = aln.query_begin + ref_beg - aln.ref_begin;
    int mismatches = number_of_mismatches_fast(read_seq.c_str() + query_beg, consensus_seq.c_str() + ref_beg, range_len, range_len);
    return double(mismatches) / range_len;
}

inline bool passes_consensus_mismatch_filter(const std::string& read_seq, bool is_reverse, const std::string& consensus_seq, const ungapped_aln_t& aln,
    const std::vector<consensus_hp_region_t>& hp_regions, const hp_mismatch_rate_thresholds_t* hp_mismatch_rate_thresholds, const config_t& config, const uint8_t* original_quals = nullptr) {

    int aligned_len = aln.query_end - aln.query_begin;
    if (aligned_len <= 0) return false;
    // Accept the ordinary whole-alignment allowance before trying repeat-specific rescue.
    if (aln.mismatches / double(aligned_len) <= config.max_seq_error) return true;

    if (hp_mismatch_rate_thresholds != nullptr) {
        for (const consensus_hp_region_t& hp : hp_regions) {
            int tail_3p_len = is_reverse ? hp.beg - aln.ref_begin : aln.ref_end - hp.end;
            if (aln.ref_begin >= hp.beg || aln.ref_end <= hp.end || tail_3p_len < config.min_clip_len) continue;
            int three_p_beg = is_reverse ? aln.ref_begin : hp.end;
            int three_p_end = is_reverse ? hp.beg : aln.ref_end;
            double threshold;
            if (hp.period == 2) {
                char first = uppercase_hp_base(consensus_seq[is_reverse ? hp.end - 1 : hp.beg]);
                char second = uppercase_hp_base(consensus_seq[is_reverse ? hp.end - 2 : hp.beg + 1]);
                if (is_reverse) {
                    first = complement_hp_base(first);
                    second = complement_hp_base(second);
                }
                threshold = hp_mismatch_rate_thresholds->get_dnr_threshold(hp.length() / 2, dnr_class_idx(first, second));
            } else {
                char sequenced_hp_base = is_reverse ? complement_hp_base(hp.base) : hp.base;
                int query_tail_beg = aln.query_begin + three_p_beg - aln.ref_begin;
                double average_quality = average_original_tail_quality(original_quals, query_tail_beg, query_tail_beg + tail_3p_len);
                threshold = hp_mismatch_rate_thresholds->get_threshold(hp.length(), sequenced_hp_base, average_quality);
            }

            // Each eligible repeat defines its own core and tail boundaries.
            int five_p_and_hp_beg = is_reverse ? hp.beg : aln.ref_begin;
            int five_p_and_hp_end = is_reverse ? aln.ref_end : hp.end;
            double five_p_and_hp_mismatch_rate = ungapped_mismatch_rate_for_ref_range(read_seq, consensus_seq, aln, five_p_and_hp_beg, five_p_and_hp_end);
            double mismatch_rate_3p = ungapped_mismatch_rate_for_ref_range(read_seq, consensus_seq, aln, three_p_beg, three_p_end);
            if (five_p_and_hp_mismatch_rate <= config.max_seq_error && mismatch_rate_3p <= threshold) return true;
        }
    }
    return false;
}

struct hp_read_observation_t {
    std::string seq;
    std::vector<uint8_t> quals;
    int left_tail_len;
    bool is_reverse;
    double ref_3p_mismatch_rate;
    int right_tail_len; // Includes any HP bases reassigned to this tail by gap correction.
    std::vector<uint8_t> original_quals; // Preserves input qualities when normalization or tail recalibration changes the working qualities.
};

// Key: sequenced HP base, corrected HP length, 1-based distance from HP into the 3' tail, original Phred quality.
// Pack in that order so numeric sorting preserves the table's lexicographic output order.
inline uint64_t pack_hp_tail_error_key(const std::array<int, 4>& key) {
    const uint64_t position_mask = (uint64_t(1) << 27) - 1;
    if (uint64_t(key[0]) > 3 || uint64_t(key[1]) > position_mask || uint64_t(key[2]) > position_mask || uint64_t(key[3]) > 255) {
        throw std::out_of_range("HP tail error key does not fit in 64 bits.");
    }
    return (uint64_t(key[0]) << 62) | (uint64_t(key[1]) << 35) | (uint64_t(key[2]) << 8) | uint64_t(key[3]);
}

inline std::array<int, 4> unpack_hp_tail_error_key(uint64_t key) {
    const uint64_t position_mask = (uint64_t(1) << 27) - 1;
    return {int(key >> 62), int((key >> 35) & position_mask), int((key >> 8) & position_mask), int(key & 255)};
}

using hp_tail_error_table_t = std::unordered_map<uint64_t, std::pair<uint64_t, uint64_t>>; // Compared bases, mismatches.
using hp_tail_quality_table_t = std::map<std::array<int, 4>, int>; // Cached Phred qualities; -1 means no calibration data.
using hp_tail_error_bin_t = std::pair<std::array<int, 4>, std::pair<uint64_t, uint64_t>>;

struct hp_tail_quality_model_t {
    std::map<std::array<int, 2>, std::vector<hp_tail_error_bin_t>> bins_by_base_and_pos;
    uint64_t min_observations = 100;
};

inline hp_tail_quality_model_t make_hp_tail_quality_model(const hp_tail_error_table_t& error_table) {
    hp_tail_quality_model_t model;
    for (const auto& entry : error_table) {
        auto key = unpack_hp_tail_error_key(entry.first);
        if (entry.second.first > 0) model.bins_by_base_and_pos[{key[0], key[2]}].push_back({key, entry.second});
    }
    return model;
}

inline hp_tail_quality_model_t read_hp_tail_quality_model(const std::string& fname) {
    std::ifstream fin(fname);
    if (!fin) throw std::runtime_error("Unable to open HP tail calibration table " + fname + ".");
    hp_tail_error_table_t table;
    std::string line;
    bool header_read = false;
    while (std::getline(fin, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (!header_read) {
            if (line != "HP_BASE\tHP_LEN\tTAIL_POS\tBASE_QUAL\tOBSERVATIONS\tERRORS\tERROR_PROBABILITY") throw std::runtime_error("Invalid HP tail calibration header in " + fname + ".");
            header_read = true;
            continue;
        }
        std::istringstream row(line);
        std::string base, extra;
        int hp_len, tail_pos, qual;
        int64_t observations, errors;
        double probability;
        if (!(row >> base >> hp_len >> tail_pos >> qual >> observations >> errors >> probability) || row >> extra || base.size() != 1 || base_to_index(base[0]) < 0 || hp_len < 0 || tail_pos < 1 || qual < 0 || qual >= 255 || observations <= 0 || errors < 0 || errors > observations || !std::isfinite(probability) || probability < 0 || probability > 1) throw std::runtime_error("Invalid HP tail calibration row in " + fname + ".");
        // Counts retain full precision and supply the weights when neighboring bins are pooled.
        if (!table.emplace(pack_hp_tail_error_key({base_to_index(base[0]), hp_len, tail_pos, qual}), std::make_pair(uint64_t(observations), uint64_t(errors))).second) throw std::runtime_error("Duplicate HP tail calibration bin in " + fname + ".");
    }
    if (!header_read || fin.bad()) throw std::runtime_error("Unable to read HP tail calibration table " + fname + ".");
    return make_hp_tail_quality_model(table);
}

inline int estimate_hp_tail_quality(const std::array<int, 4>& key, const hp_tail_quality_model_t& model) {
    auto group = model.bins_by_base_and_pos.find({key[0], key[2]});
    if (group == model.bins_by_base_and_pos.end()) return -1;
    std::vector<std::pair<int, const hp_tail_error_bin_t*>> neighbors;
    for (const auto& bin : group->second) {
        if (bin.first[1] < (key[1] + 1) / 2 || bin.first[1] > 2 * key[1]) continue;
        int distance = std::abs(bin.first[1] - key[1]) + std::abs(bin.first[3] - key[3]);
        neighbors.push_back({distance, &bin});
    }
    std::sort(neighbors.begin(), neighbors.end(), [](const std::pair<int, const hp_tail_error_bin_t*>& a, const std::pair<int, const hp_tail_error_bin_t*>& b) { return a.first < b.first; });
    uint64_t observations = 0, errors = 0;
    // Pool equally near HP-length/quality bins together, stopping once the sample target is reached.
    for (size_t i = 0; i < neighbors.size() && observations < model.min_observations;) {
        int distance = neighbors[i].first;
        do {
            observations += neighbors[i].second->second.first;
            errors += neighbors[i].second->second.second;
            i++;
        } while (i < neighbors.size() && neighbors[i].first == distance);
    }
    if (observations < model.min_observations) return -1;
    // Phred Q = -10 log10(P(error)); zero observed errors receive the existing Q40 cap.
    double qual = errors == 0 ? 40.0 : -10.0 * std::log10(double(errors) / observations);
    return std::max(0, std::min(40, (int) std::lround(qual)));
}

inline void recalibrate_hp_3p_tail_qualities(std::vector<hp_read_observation_t>& observations, int hp_len, char hp_base, const hp_tail_quality_model_t& model, hp_tail_quality_table_t& quality_cache) {
    int hp_base_idx = base_to_index(hp_base);
    if (hp_base_idx < 0 || hp_len < 0 || model.bins_by_base_and_pos.empty()) return;
    for (hp_read_observation_t& observation : observations) {
        int sequenced_hp_base_idx = observation.is_reverse ? 3 - hp_base_idx : hp_base_idx;
        int tail_beg = observation.is_reverse ? 0 : (int) observation.seq.length() - observation.right_tail_len;
        int tail_end = observation.is_reverse ? observation.left_tail_len : observation.seq.length();
        for (int qpos = tail_beg; qpos < tail_end; qpos++) {
            int original_qual = observation.original_quals.empty() ? observation.quals[qpos] : observation.original_quals[qpos];
            if (original_qual == 255 || base_to_index(observation.seq[qpos]) < 0) continue;
            int tail_pos = observation.is_reverse ? observation.left_tail_len - qpos : qpos - tail_beg + 1;
            std::array<int, 4> key = {sequenced_hp_base_idx, hp_len, tail_pos, original_qual};
            auto it = quality_cache.find(key);
            if (it == quality_cache.end()) it = quality_cache.emplace(key, estimate_hp_tail_quality(key, model)).first;
            if (it->second < 0) continue;
            if (observation.original_quals.empty()) observation.original_quals = observation.quals;
            observation.quals[qpos] = it->second;
        }
    }
}

struct hp_run_context_t {
    hts_pos_t beg, end;
    char base;
    int left_side_5p_reads = 0, right_side_5p_reads = 0;
    int left_side_5p_indel_reads = 0, right_side_5p_indel_reads = 0;

    hp_run_context_t(hts_pos_t beg, hts_pos_t end, char base) : beg(beg), end(end), base(base) {}
};

// Correct direct HP expansions using a clipped 3' tail of at least min_tail_len bases.
// Reassign the subtracted HP bases to the 3' tail; keep the 5' boundary and read sequence unchanged.
inline void subtract_hp_3p_tail_gap(hp_read_info_t& hp_read_info, const hp_run_context_t& hp_run, char* contig_seq, hts_pos_t contig_len,
    bool is_reverse, bool clipped_3p, int min_tail_len) {

    int tail_len = hp_read_info.tail_3p_len;
    if (hp_read_info.hp_len_iteratively_resolved || hp_read_info.hp_len <= hp_run.end - hp_run.beg || !clipped_3p || tail_len < min_tail_len || tail_len <= 0) return;
    // Block if >=10% of qualifying 5' reads on the 3' side carry an indel: left for reverse, right for forward.
    // No qualifying reads on that side means no supported blocker.
    int reads = is_reverse ? hp_run.left_side_5p_reads : hp_run.right_side_5p_reads;
    int indel_reads = is_reverse ? hp_run.left_side_5p_indel_reads : hp_run.right_side_5p_indel_reads;
    if (reads > 0 && 10 * indel_reads >= reads) return;

    const std::string& read_seq = hp_read_info.read.seq;
    int tail_beg = is_reverse ? 0 : read_seq.length() - tail_len;
    int best_gap = 0, best_mismatches = tail_len + 1;
    // Remap the entire 3' tail ungapped, leaving 0-10 reference bases between it and the HP.
    // Minimize mismatches; ascending gaps and strict improvement favor the smallest gap on ties.
    for (int gap = 0; gap <= 10; gap++) {
        hts_pos_t ref_beg = is_reverse ? hp_run.beg - gap - tail_len : hp_run.end + gap;
        if (ref_beg < 0 || ref_beg + tail_len > contig_len) continue;
        int mismatches = number_of_mismatches_fast(read_seq.c_str() + tail_beg, contig_seq + ref_beg, tail_len, best_mismatches - 1);
        if (mismatches < best_mismatches) {
            best_mismatches = mismatches;
            best_gap = gap;
            if (best_mismatches == 0) break;
        }
    }
    if (best_gap == 0) return;
    hp_read_info.hp_len -= best_gap;
    // Negative estimates are undefined; zero remains a valid corrected length.
    if (hp_read_info.hp_len < 0) {
        hp_read_info.hp_len = UNDEFINED_HP_LEN;
        return;
    }
    hp_read_info.tail_3p_len += best_gap;
    // Fill the selected reference gap with the newly included query bases; do not search again.
    int enlarged_tail_beg = is_reverse ? 0 : tail_beg - best_gap;
    hts_pos_t enlarged_ref_beg = is_reverse ? hp_run.beg - hp_read_info.tail_3p_len : hp_run.end;
    hp_read_info.tail_3p_mismatches = number_of_mismatches_fast(read_seq.c_str() + enlarged_tail_beg, contig_seq + enlarged_ref_beg, hp_read_info.tail_3p_len, hp_read_info.tail_3p_len);
}

inline bool is_usable_hp_read(const hp_read_info_t& hp_read_info, int min_clip_len, double max_seq_error) {

    if (hp_read_info.hp_len == UNDEFINED_HP_LEN) return false;
    if (hp_read_info.hp_deletion_extends_outside_hp || hp_read_info.hp_insertion_has_non_hp_bases) return false;
    if (hp_read_info.tail_5p_len < min_clip_len || hp_read_info.tail_3p_len < min_clip_len) return false;
    if (double(hp_read_info.tail_5p_mismatches) / hp_read_info.tail_5p_len > max_seq_error) return false;
    return true;
}

template<typename HpRun = hp_run_context_t>
std::vector<HpRun> find_hp_runs(char* contig_seq, hts_pos_t contig_len, hts_pos_t chunk_beg, hts_pos_t chunk_end) {

    std::vector<HpRun> hp_runs;
    hts_pos_t beg = chunk_beg;
    if (beg > 0 && beg < contig_len && contig_seq[beg] == contig_seq[beg - 1]) {
        char base = contig_seq[beg];
        while (beg < contig_len && contig_seq[beg] == base) beg++;
    }

    for (; beg < chunk_end;) {
        char base = contig_seq[beg];
        hts_pos_t end = beg + 1;
        while (end < contig_len && contig_seq[end] == base) end++;

        if ((base == 'A' || base == 'C' || base == 'G' || base == 'T') && end - beg >= MIN_REF_HP_LEN) {
            hp_runs.emplace_back(beg, end, base);
        }
        beg = end;
    }
    return hp_runs;
}

inline void add_hp_5p_blocker_evidence(bam1_t* read, hp_run_context_t& hp_run, const config_t& config, const stats_t& stats) {
    if (is_unmapped(read) || !is_primary(read) || read->core.l_qseq <= 0 || !is_proper_pair(read, stats.min_is, stats.max_is)) return;
    hp_adjacent_indel_info_t indel_info = get_adjacent_indel_info(read, {hp_run.beg, hp_run.end}, stats.read_len/2);
    bool is_reverse = bam_is_rev(read);
    const hp_side_indel_info_t& five_p_info = is_reverse ? indel_info.right : indel_info.left;
    int& side_5p_reads = is_reverse ? hp_run.right_side_5p_reads : hp_run.left_side_5p_reads;
    int& side_5p_indel_reads = is_reverse ? hp_run.right_side_5p_indel_reads : hp_run.left_side_5p_indel_reads;
    if (five_p_info.aligned_len >= config.min_clip_len) {
        side_5p_reads++;
        if (five_p_info.indel_len != 0) side_5p_indel_reads++;
    }
}

inline hp_read_info_t estimate_hp_read_for_calibration(bam1_t* read, const hp_run_context_t& hp_run, char* contig_seq, hts_pos_t contig_len, const config_t& config) {
    hts_pair_pos_t hp_range = {hp_run.beg, hp_run.end};
    hts_pos_t extend = read->core.l_qseq - 1;
    hts_pos_t ref_allele_beg = std::max((hts_pos_t) 0, hp_run.beg - extend);
    hts_pos_t ref_allele_end = std::min(contig_len, hp_run.end + extend);
    hts_pair_pos_t ref_allele_hp_range = {hp_run.beg - ref_allele_beg, hp_run.end - ref_allele_beg};
    bool has_no_left_indel = five_p_evidence_permits_iterative_hp_len_estimation(hp_run.left_side_5p_reads, hp_run.left_side_5p_indel_reads);
    bool has_no_right_indel = five_p_evidence_permits_iterative_hp_len_estimation(hp_run.right_side_5p_reads, hp_run.right_side_5p_indel_reads);
    hp_read_info_t info = calculate_hp_read_info(read, hp_range, hp_run.base, contig_seq, contig_len, contig_seq + ref_allele_beg, ref_allele_end - ref_allele_beg, ref_allele_hp_range, has_no_left_indel, has_no_right_indel, 0, config.max_seq_error);
    // Keep the original BAM clipping flag even when HP estimation uses a secondary alignment.
    bool is_reverse = bam_is_rev(read);
    subtract_hp_3p_tail_gap(info, hp_run, contig_seq, contig_len, is_reverse, is_reverse ? get_left_clip_size(read) > 0 : get_right_clip_size(read) > 0, config.min_clip_len);
    return info;
}

inline void collect_hp_5p_blocker_evidence(open_samFile_t* alignment_file, const std::string& contig_name, std::vector<hp_run_context_t>& hp_runs, const config_t& config, const stats_t& stats) {
    if (hp_runs.empty()) return;
    std::string region = contig_name + ":" + std::to_string(hp_runs.front().beg + 1) + "-" + std::to_string(hp_runs.back().end);
    region_read_itr_t iter = query_read_region(alignment_file, region);
    if (!iter.cache && !iter.hts_iter) throw std::runtime_error("Unable to query alignments for " + region + ".");
    std::unique_ptr<bam1_t, decltype(&bam_destroy1)> read(bam_init1(), &bam_destroy1);
    int status;
    while ((status = next_region_read(iter, read.get())) >= 0) {
        auto first = std::upper_bound(hp_runs.begin(), hp_runs.end(), read->core.pos, [](hts_pos_t pos, const hp_run_context_t& run) { return pos < run.end; });
        for (auto run = first; run != hp_runs.end() && run->beg < bam_endpos(read.get()); run++) add_hp_5p_blocker_evidence(read.get(), *run, config, stats);
    }
    if (status < -1) throw std::runtime_error("Error while reading alignments for " + region + ".");
}

struct hp_run_measurement_t {
    std::map<int,int> raw_counts, paired_read_counts;

    std::map<int,double> fragment_weighted_counts() const {
        std::map<int,double> weighted(raw_counts.begin(), raw_counts.end());
        for (const auto& bin : paired_read_counts) weighted[bin.first] -= 0.5 * bin.second;
        return weighted;
    }
};

// Count usable direct reads and the subset with a verified mate covering the same HP run.
// f supplies alignments, contig_seq/contig_len the reference, and config/stats the discovery measurement settings.
inline hp_run_measurement_t measure_hp_run_length_histogram(open_samFile_t* f, const std::string& contig_name, hts_pos_t beg, hts_pos_t end, char base, char* contig_seq, hts_pos_t contig_len, const config_t& config, const stats_t& stats) {
    hp_run_context_t run(beg, end, base);
    std::vector<hp_run_context_t> runs{run};
    // Gather proper-pair blocker evidence before measuring all usable direct alignments.
    collect_hp_5p_blocker_evidence(f, contig_name, runs, config, stats);
    run = runs[0];
    std::string region = contig_name + ":" + std::to_string(beg + 1) + "-" + std::to_string(end);
    region_read_itr_t iter = query_read_region(f, region);
    if (!iter.cache && !iter.hts_iter) throw std::runtime_error("Unable to query alignments for " + region + ".");
    std::unique_ptr<bam1_t, decltype(&bam_destroy1)> read(bam_init1(), &bam_destroy1);
    hp_run_measurement_t measurement;
    struct mate_pair_t {
        int count[2] = {};
        int hp_len[2];
    };
    using mate_key_t = std::tuple<std::string, std::string, hts_pos_t, hts_pos_t>;
    std::map<mate_key_t, mate_pair_t> pairs;
    int status;
    while ((status = next_region_read(iter, read.get())) >= 0) {
        if (is_unmapped(read.get()) || !is_primary(read.get()) || read->core.l_qseq <= 0) continue;
        hp_read_info_t info = estimate_hp_read_for_calibration(read.get(), run, contig_seq, contig_len, config);
        if (!is_usable_hp_read(info, config.min_clip_len, config.max_seq_error)) continue;
        measurement.raw_counts[info.hp_len]++;

        const bam1_core_t& core = read->core;
        if (!(core.flag & BAM_FPAIRED) || !is_samechr(read.get()) || core.mpos < 0) continue;
        bool first = core.flag & BAM_FREAD1, second = core.flag & BAM_FREAD2;
        if (first == second) continue;
        const char* qname = bam_get_qname(read.get());
        if (!*qname || std::strcmp(qname, "*") == 0) continue;
        const uint8_t* rg = bam_aux_get(read.get(), "RG");
        if (!rg && errno != ENOENT) continue;
        if (rg && (*rg != 'Z' || !rg[1])) continue;

        auto& pair = pairs[{qname, rg ? bam_aux2Z(rg) : "", first ? core.pos : core.mpos, first ? core.mpos : core.pos}];
        int mate = first ? 0 : 1;
        pair.count[mate]++;
        pair.hp_len[mate] = info.hp_len;
    }
    if (status < -1) throw std::runtime_error("Error while reading alignments for " + region + ".");

    // A later duplicate of either end invalidates the entire pair.
    for (const auto& entry : pairs) {
        const auto& pair = entry.second;
        if (pair.count[0] != 1 || pair.count[1] != 1) continue;
        measurement.paired_read_counts[pair.hp_len[0]]++;
        measurement.paired_read_counts[pair.hp_len[1]]++;
    }
    return measurement;
}

// Select the longest query HP (first on ties), then use the model's reference-anchored
// interpretation only if it overlaps that run. Otherwise retain the query fallback.
inline std::vector<uint8_t> recalibrate_clip_read_qualities(bam1_t* read, const config_t& config, const hp_tail_quality_model_t& model, hp_tail_quality_table_t& quality_cache, const std::string* decoded_seq = nullptr, char* contig_seq = nullptr, hts_pos_t contig_len = 0, bool run_hazard = false) {
    const uint8_t* bam_quals = bam_get_qual(read);
    std::vector<uint8_t> quals(bam_quals, bam_quals + read->core.l_qseq);
    std::replace(quals.begin(), quals.end(), uint8_t(255), uint8_t(0));
    if (model.bins_by_base_and_pos.empty() || is_unmapped(read) || !is_primary(read) || read->core.l_qseq <= 0) return quals;
    std::string read_seq;
    if (!decoded_seq) read_seq = get_sequence(read);
    const std::string& seq = decoded_seq ? *decoded_seq : read_seq;
    hts_pair_pos_t hp = longest_homopolymer(seq.c_str(), seq.length());
    int hp_len = hp.end - hp.beg;
    if (hp_len < MIN_REF_HP_LEN) return quals;
    bool is_reverse = bam_is_rev(read);
    int left_tail_len = hp.beg, right_tail_len = seq.length() - hp.end;
    int ref_run_len = -1;
    if (contig_seq != nullptr) {
        hts_pos_t ref_beg = std::max<hts_pos_t>(0, read->core.pos), ref_end = std::min(contig_len, bam_endpos(read));
        // Include the complete run when the alignment starts inside it.
        while (ref_beg > 0 && ref_beg < ref_end && contig_seq[ref_beg] == contig_seq[ref_beg-1]) ref_beg--;
        std::vector<hp_run_context_t> hp_runs = find_hp_runs(contig_seq, contig_len, ref_beg, ref_end);
        for (const hp_run_context_t& hp_run : hp_runs) {
            if (hp_run.base != seq[hp.beg]) continue;
            hp_read_info_t info = estimate_hp_read_for_calibration(read, hp_run, contig_seq, contig_len, config);
            if (info.hp_len < 0 || info.hp_deletion_extends_outside_hp || info.hp_insertion_has_non_hp_bases) continue;
            if (info.tail_5p_len < 0 || info.tail_3p_len <= 0 || info.tail_5p_len + info.hp_len + info.tail_3p_len != seq.length()) continue;
            int anchored_beg = is_reverse ? info.tail_3p_len : info.tail_5p_len;
            int anchored_end = anchored_beg + info.hp_len;
            if (anchored_beg >= hp.end || anchored_end <= hp.beg) continue;
            hp_len = info.hp_len;
            left_tail_len = anchored_beg;
            right_tail_len = seq.length() - anchored_end;
            ref_run_len = hp_run.end - hp_run.beg;
            break;
        }
        if (run_hazard && ref_run_len < 0) {
            std::vector<hts_pos_t> qpos_to_rpos(seq.length(), -1);
            const uint32_t* cigar = bam_get_cigar(read);
            int qpos = 0;
            hts_pos_t rpos = read->core.pos;
            for (uint32_t i = 0; i < read->core.n_cigar; i++) {
                int len = bam_cigar_oplen(cigar[i]), consumes = bam_cigar_type(bam_cigar_op(cigar[i]));
                if (consumes == 3) {
                    for (int j = 0; j < len; j++) qpos_to_rpos[qpos + j] = rpos + j;
                }
                if (consumes & 1) qpos += len;
                if (consumes & 2) rpos += len;
            }
            for (const hp_run_context_t& hp_run : hp_runs) {
                if (hp_run.base != seq[hp.beg]) continue;
                for (int pos = hp.beg; pos < hp.end; pos++) {
                    if (qpos_to_rpos[pos] < hp_run.beg || qpos_to_rpos[pos] >= hp_run.end) continue;
                    ref_run_len = hp_run.end - hp_run.beg;
                    break;
                }
                if (ref_run_len >= 0) break;
            }
        }
    }
    // BAM query sequence is reference-oriented: the 3' tail is left of the HP on reverse reads.
    std::vector<hp_read_observation_t> observations{{seq, quals, left_tail_len, is_reverse, 0.0, right_tail_len, std::vector<uint8_t>(bam_quals, bam_quals + read->core.l_qseq)}};
    recalibrate_hp_3p_tail_qualities(observations, hp_len, seq[hp.beg], model, quality_cache);
    if (run_hazard && ref_run_len >= 0 && (is_reverse ? hp.end != (hts_pos_t) seq.length() : hp.beg != 0)) {
        int base_idx = base_to_index(seq[hp.beg]);
        if (base_idx >= 0) {
            auto& out = observations[0].quals;
            int sequenced_base_idx = is_reverse ? 3 - base_idx : base_idx;
            int run_len = hp.end - hp.beg;
            for (int i = ref_run_len + 1; i <= run_len; i++) {
                int qpos = is_reverse ? hp.end - i : hp.beg + i - 1;
                int raw_qual = bam_quals[qpos];
                if (raw_qual == 255) continue;
                std::array<int, 4> key = {sequenced_base_idx, i - 1, 1, raw_qual};
                auto it = quality_cache.find(key);
                if (it == quality_cache.end()) it = quality_cache.emplace(key, estimate_hp_tail_quality(key, model)).first;
                if (it->second >= 0) out[qpos] = std::min<int>(out[qpos], it->second);
            }
        }
    }
    return std::move(observations[0].quals);
}

#endif // HP_MISMATCH_RATE_THRESHOLDS_H
