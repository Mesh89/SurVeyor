#ifndef HP_DOSAGE_H
#define HP_DOSAGE_H

#include <array>
#include <map>
#include <string>
#include <vector>

struct hp_stutter_profile_t;

namespace hp_dosage {

// Rows are indexed by observed length minus reference length, clamped to [-11,11].
using counts_t = std::array<double, 23>;
using rates_t = std::array<double, 7>;
using kernel_t = std::array<rates_t, 104>;

struct stratum_t {
    bool active = false;
    counts_t background = {};
    std::vector<double> prior;
    std::vector<counts_t> log_likelihood;
    std::vector<double> log_prior;

    // ALT-present posterior, log likelihood contrast before priors, fragment depth.
    std::array<float, 3> features(int ref_length, int offset, const counts_t& fragments) const;
};

struct model_t {
    kernel_t kernel = {};
    std::array<stratum_t, 104> strata;
    double epsilon = 0;

    model_t(const std::string& panel, const hp_stutter_profile_t& profile, int threads);
    const stratum_t* lookup(char base, int length) const;
};

counts_t fragment_counts(int length, const std::map<int, double>& histogram);

} // namespace hp_dosage
#endif
