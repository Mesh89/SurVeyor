#include "hp_dosage.h"
#include "hp_stutter.h"
#include "../libs/cptl_stl.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace hp_dosage {
namespace {

const std::string bases = "ACGT";
const double initial[] = {.001, .003, .006, .98, .006, .003, .001};
const double tolerance = 1e-6;
const double neg_inf = -std::numeric_limits<double>::infinity();

int bin(int length, int observed) {
    return 11 + std::max(-11, std::min(11, observed - length));
}

int stratum(char base, int length) {
    size_t b = bases.find(base);
    if (b == std::string::npos || length < 5 || length > 30) return -1;
    return int(b) * 26 + length - 5;
}

int shifted(int key, int offset) {
    return key - key % 26 + std::max(0, std::min(25, key % 26 + offset));
}

template<class T> double total(const T& v) {
    return std::accumulate(v.begin(), v.end(), 0.);
}

// Run f on every stratum with the threads of the pool.
template<class F> void for_each_stratum(ctpl::thread_pool& pool, F f) {
    std::vector<std::future<void>> tasks;
    for (int k = 0; k < 104; ++k) tasks.push_back(pool.push([&f, k](int) { f(k); }));
    for (auto& task : tasks) task.wait(); // all tasks use f, so none can be running if get() throws
    for (auto& task : tasks) task.get();
}

// The PCG64 stream for seed 31013, initialized once for the ordered reference panel.
// Advance once per locus, including empty loci, before the depth filter.
struct panel_split_t {
    using wide_t = __uint128_t;
    wide_t state = (wide_t(0x794c6fb49687b675ULL) << 64) | 0xd9ac45a850f778a3ULL;

    bool reserve() {
        const wide_t multiplier = (wide_t(0x2360ed051fc65da4ULL) << 64) | 0x4385df649fccf645ULL;
        const wide_t increment = (wide_t(0x64b51de7b3ddbf32ULL) << 64) | 0xac5f634a6cd85b99ULL;
        state = state * multiplier + increment;
        uint64_t x = uint64_t(state >> 64) ^ uint64_t(state);
        unsigned r = state >> 122;
        uint64_t output = (x >> r) | (x << ((64 - r) & 63));
        return double(output >> 11) * (1. / 9007199254740992.) < .2;
    }
};

struct histogram_t {
    counts_t counts = {};
    std::vector<int> nonzero;

    void index() {
        for (int j = 0; j < 23; ++j) if (counts[j] != 0) nonzero.push_back(j);
    }
};

struct locus_t {
    histogram_t raw, narrow, fragments;
};

using panel_t = std::array<std::vector<locus_t>, 104>;

void parse_counts(const std::string& reads, const std::string& fragments, int length, locus_t& locus) {
    if (reads == "." && fragments == ".") return;
    std::istringstream a(reads), b(fragments);
    int x, y, n, prev = -1;
    char u, v;
    double m;
    while (true) {
        if (!(a >> x >> u >> n) || !(b >> y >> v >> m) || u != ':' || v != ':' ||
            x != y || x <= prev || n <= 0 || !(m >= .5 * n && m <= n) || 2 * m != std::floor(2 * m))
            throw std::runtime_error("Invalid paired HP calibration counts.");
        int j = bin(length, x);
        locus.raw.counts[j] += n;
        locus.narrow.counts[std::max(5, std::min(17, j))] += n;
        locus.fragments.counts[j] += m;
        prev = x;
        if (a.eof() && b.eof()) break;
        if (a.get() != ',' || b.get() != ',') throw std::runtime_error("Mismatched HP calibration bins.");
    }
}

void read_panel(const std::string& fname, panel_t& panel, model_t& model) {
    std::ifstream in(fname);
    std::string line;
    if (!std::getline(in, line) || line != "CHROM\tSTART\tBASE\tREF_LEN\tRAW_COUNTS\tFRAGMENT_COUNTS")
        throw std::runtime_error("Invalid HP calibration header in " + fname);
    panel_split_t split;
    while (std::getline(in, line)) {
        std::istringstream row(line);
        std::string chrom, raw, weighted, extra;
        char base;
        int length;
        int64_t pos;
        if (!(row >> chrom >> pos >> base >> length >> raw >> weighted) || row >> extra || pos < 0)
            throw std::runtime_error("Invalid HP calibration row in " + fname);
        int key = stratum(base, length);
        if (key < 0) throw std::runtime_error("Invalid HP calibration stratum.");
        locus_t h;
        parse_counts(raw, weighted, length, h);
        bool reserved = split.reserve();
        if (total(h.raw.counts) < 10) continue;
        if (reserved) {
            for (int j = 0; j < 23; ++j) model.strata[key].background[j] += h.fragments.counts[j];
        } else {
            h.raw.index();
            h.narrow.index();
            h.fragments.index();
            panel[key].push_back(std::move(h));
        }
    }
    if (in.bad()) throw std::runtime_error("Error reading " + fname);
    for (auto& group : model.strata) {
        double depth = total(group.background);
        if (depth > 0) for (double& x : group.background) x /= depth;
    }
}

// All unordered diploid length pairs, ordered by shorter and then longer allele.
struct pair_t { int left, right; };

struct grid_t {
    int width;
    std::vector<pair_t> pairs;
    std::vector<std::array<rates_t, 23>> bins;

    grid_t(int width, int edge) : width(width), bins(2 * width + 1) {
        for (int a = 0; a <= 2 * width; ++a) {
            for (int b = a; b <= 2 * width; ++b) pairs.push_back({a, b});
            int shift = a - width;
            for (int d = -2; d <= 2; ++d) {
                int j = std::max(-edge, std::min(edge, shift + d));
                bins[a][11 + j][3 + d] = 1.;
            }
            // A geometric tail for each open-ended stutter category.
            for (int side : {-1, 1}) {
                double rest = 1.;
                for (int d = 3; d < edge - side * shift; ++d) {
                    rest *= .5;
                    bins[a][11 + shift + side * d][3 + side * 3] = rest;
                }
                bins[a][11 + side * edge][3 + side * 3] = rest;
            }
        }
    }

    std::vector<double> seed(int length) const {
        std::vector<double> freq;
        for (int d = -width; d <= width; ++d) {
            double f = std::abs(d) <= 3 ? initial[d + 3] : std::ldexp(.001, 3 - std::abs(d));
            freq.push_back(length + d < 1 ? 0. : f);
        }
        double sum = total(freq);
        if (width > 3) for (double& f : freq) f /= sum;
        std::vector<double> result;
        for (auto pair : pairs)
            result.push_back(freq[pair.left] * freq[pair.right] * (pair.left == pair.right ? 1 : 2));
        return result;
    }
};

const grid_t central(3, 6), wider(5, 6), full(10, 11);
using matrix_t = std::vector<counts_t>;

matrix_t emissions(const grid_t& grid, const kernel_t& kernel, int key) {
    matrix_t single(grid.bins.size());
    for (int a = 0; a < int(single.size()); ++a) {
        const auto& rates = kernel[shifted(key, a - grid.width)];
        for (int j = 0; j < 23; ++j)
            for (int d = 0; d < 7; ++d)
                single[a][j] += grid.bins[a][j][d] * rates[d];
    }
    matrix_t rows;
    rows.reserve(grid.pairs.size());
    for (auto p : grid.pairs) {
        counts_t r;
        for (int j = 0; j < 23; ++j) r[j] = .5 * (single[p.left][j] + single[p.right][j]);
        rows.push_back(r);
    }
    return rows;
}

matrix_t log_emissions(matrix_t rows, const counts_t& background = {}, double epsilon = 0.) {
    if (!total(background)) epsilon = 0.;
    for (auto& row : rows)
        for (int j = 0; j < 23; ++j)
            row[j] = std::log(std::max(1e-15, (1 - epsilon) * row[j] + epsilon * background[j]));
    return rows;
}

std::vector<double> log_weights(std::vector<double> weights) {
    for (double& v : weights) v = v > 0 ? std::log(v) : neg_inf;
    return weights;
}

double likelihood(const histogram_t& h, const counts_t& log_row) {
    double value = 0;
    for (int j : h.nonzero) value += h.counts[j] * log_row[j];
    return value;
}

double log_sum(const std::vector<double>& v) {
    double peak = *std::max_element(v.begin(), v.end());
    double sum = 0;
    for (double x : v) sum += std::exp(x - peak);
    return peak + std::log(sum);
}

// One E step. Allocate observed length counts first to diploid genotypes, then
// to their two alleles. learn_kernel divides them into the seven native error categories.
double expectation(const grid_t& grid, const std::vector<locus_t>& loci, int key,
                   const kernel_t& kernel, std::vector<double>& prior, matrix_t& share) {
    const bool learn_prior = grid.width == 3;
    auto rows = emissions(grid, kernel, key);
    auto log_rows = log_emissions(rows);
    auto log_prior = log_weights(prior);
    std::vector<double> logp(prior.size()), sums(prior.size());
    matrix_t expected(rows.size());
    for (const auto& locus : loci) {
        const auto& h = learn_prior ? locus.narrow : locus.raw;
        for (size_t p = 0; p < rows.size(); ++p)
            logp[p] = log_prior[p] + likelihood(h, log_rows[p]);
        const double norm = log_sum(logp);
        for (size_t p = 0; p < rows.size(); ++p) {
            double q = std::exp(logp[p] - norm);
            sums[p] += q;
            for (int j : h.nonzero) expected[p][j] += q * h.counts[j];
        }
    }
    share.resize(grid.bins.size());
    for (size_t p = 0; p < rows.size(); ++p) {
        for (int j = 0; j < 23; ++j) {
            if (rows[p][j] == 0) continue;
            double denom = learn_prior ? std::max(1e-15, rows[p][j]) : rows[p][j];
            double amount = expected[p][j] / (2 * denom);
            share[grid.pairs[p].left][j] += amount;
            share[grid.pairs[p].right][j] += amount;
        }
    }
    double change = 0.;
    if (learn_prior) {
        auto seed = grid.seed(5 + key % 26);
        for (size_t p = 0; p < prior.size(); ++p) {
            double updated = (sums[p] + seed[p]) / (loci.size() + 1);
            change = std::max(change, std::abs(prior[p] - updated));
            prior[p] = updated;
        }
    }
    return change;
}

void learn_kernel(const panel_t& panel, model_t& model, const grid_t& grid, ctpl::thread_pool& pool) {
    const bool first = grid.width == 3;
    const kernel_t start = model.kernel;
    if (first) {
        for (auto& row : model.kernel)
            for (double& v : row) v = (100 * v + .01) / 100.07;
        for (int k = 0; k < 104; ++k)
            if (!panel[k].empty()) model.strata[k].prior = grid.seed(5 + k % 26);
    }
    for (int step = 0; step < 40; ++step) {
        std::array<matrix_t, 104> shares;
        std::array<double, 104> changes = {};
        for_each_stratum(pool, [&](int k) {
            auto& group = model.strata[k];
            if (panel[k].empty() || (!first && !group.active)) return;
            changes[k] = expectation(grid, panel[k], k, model.kernel, group.prior, shares[k]);
        });
        kernel_t mass = {};
        double change = *std::max_element(changes.begin(), changes.end());
        for (int key = 0; key < 104; ++key) {
            for (int a = 0; a < int(shares[key].size()); ++a) {
                int k = shifted(key, a - grid.width);
                for (int j = 0; j < 23; ++j)
                    for (int d = 0; d < 7; ++d)
                        mass[k][d] += shares[key][a][j] * (grid.bins[a][j][d] * model.kernel[k][d]);
            }
        }
        for (int k = 0; k < 104; ++k) {
            double support = total(mass[k]);
            if (first) model.strata[k].active = !panel[k].empty() && support >= 100;
            rates_t row;
            for (int d = 0; d < 7; ++d) row[d] = mass[k][d] + 100 * start[k][d] + (first ? .01 : 0.);
            double sum = first ? total(row) : support + 100;
            for (int d = 0; d < 7; ++d) {
                double updated = support < 100 ? start[k][d] : row[d] / sum;
                change = std::max(change, std::abs(updated - model.kernel[k][d]));
                model.kernel[k][d] = updated;
            }
        }
        if (change < tolerance) break;
    }
}

// Add outer length pairs without changing the ratios of the existing inner pairs.
void extend_prior(const std::vector<locus_t>& loci, const kernel_t& kernel, int key,
                  const grid_t& previous, const grid_t& grid, std::vector<double>& prior) {
    auto seed = grid.seed(5 + key % 26);
    std::vector<size_t> inner, outer;
    std::vector<double> weights(1);
    int margin = grid.width - previous.width;
    for (size_t p = 0; p < grid.pairs.size(); ++p) {
        pair_t pair = grid.pairs[p];
        if (pair.left >= margin && pair.right <= grid.width + previous.width) {
            inner.push_back(p);
            weights[0] += seed[p];
        } else if (seed[p] > 0) {
            outer.push_back(p);
            weights.push_back(seed[p]);
        }
    }
    auto log_rows = log_emissions(emissions(grid, kernel, key));
    auto log_prior = log_weights(prior);
    std::vector<double> core(prior.size());
    std::vector<double> components(loci.size() * weights.size());
    for (size_t i = 0; i < loci.size(); ++i) {
        const auto& h = grid.width == 5 ? loci[i].narrow : loci[i].raw;
        for (size_t j = 0; j < inner.size(); ++j) core[j] = likelihood(h, log_rows[inner[j]]) + log_prior[j];
        double* row = &components[i * weights.size()];
        row[0] = log_sum(core);
        for (size_t j = 0; j < outer.size(); ++j) row[j + 1] = likelihood(h, log_rows[outer[j]]);
        double peak = *std::max_element(row, row + weights.size());
        for (size_t j = 0; j < weights.size(); ++j) row[j] = std::exp(row[j] - peak);
    }
    const auto start = weights;
    std::vector<double> mass(weights.size());
    for (int step = 0; step < 100; ++step) {
        std::vector<double> sums(weights.size());
        for (size_t i = 0; i < loci.size(); ++i) {
            const double* row = &components[i * weights.size()];
            for (size_t j = 0; j < weights.size(); ++j) mass[j] = row[j] * weights[j];
            double norm = total(mass);
            if (!(norm > 0)) throw std::runtime_error("Invalid HP mixture weights.");
            for (size_t j = 0; j < weights.size(); ++j) sums[j] += mass[j] / norm;
        }
        double change = 0;
        for (size_t j = 0; j < weights.size(); ++j) {
            double updated = (sums[j] + start[j]) / (loci.size() + 1);
            change = std::max(change, std::abs(updated - weights[j]));
            weights[j] = updated;
        }
        if (change < tolerance) break;
    }
    std::vector<double> result(grid.pairs.size());
    for (size_t j = 0; j < inner.size(); ++j) result[inner[j]] = prior[j] * weights[0];
    for (size_t j = 0; j < outer.size(); ++j) result[outer[j]] = weights[j + 1];
    prior.swap(result);
}

// Refine each local minimum on the grid by bounded parabolic interpolation
// with a golden-section step when the interpolating parabola is unreliable.
template<class Loss>
std::pair<double, double> minimize(Loss loss, double low, double high) {
    const double golden = (3 - std::sqrt(5.)) / 2;
    double x = low + golden * (high - low), y = x, z = x;
    double fx = loss(x), fy = fx, fz = fx, step = 0, span = 0;
    for (int i = 0; i < 100; ++i) {
        double mid = (low + high) / 2;
        double tol = std::sqrt(2.2e-16) * std::abs(x) + 1e-10 / 3;
        if (std::abs(x - mid) <= 2 * tol - .5 * (high - low)) return {fx, x};
        bool use_golden = true;
        if (std::abs(span) > tol) {
            double r = (x - y) * (fx - fz);
            double q = (x - z) * (fx - fy);
            double p = (x - z) * q - (x - y) * r;
            q = 2 * (q - r);
            if (q > 0) p = -p;
            q = std::abs(q);
            double last = span;
            span = step;
            if (std::abs(p) < std::abs(.5 * q * last) && p > q * (low - x) && p < q * (high - x)) {
                step = p / q;
                if (x + step - low < 2 * tol || high - x - step < 2 * tol) step = mid < x ? -tol : tol;
                use_golden = false;
            }
        }
        if (use_golden) {
            span = (x >= mid ? low : high) - x;
            step = golden * span;
        }
        double trial = x + (step < 0 ? -1 : 1) * std::max(tol, std::abs(step));
        double value = loss(trial);
        if (value <= fx) {
            if (trial < x) high = x;
            else low = x;
            z = y; fz = fy;
            y = x; fy = fx;
            x = trial; fx = value;
        } else {
            if (trial < x) low = trial;
            else high = trial;
            if (value <= fy || y == x) {
                z = y; fz = fy;
                y = trial; fy = value;
            } else if (value <= fz || z == x || z == y) {
                z = trial; fz = value;
            }
        }
    }
    throw std::runtime_error("HP background fit did not converge.");
}

double fit_background(const panel_t& panel, const model_t& model, ctpl::thread_pool& pool) {
    std::array<matrix_t, 104> rows;
    for (int k = 0; k < 104; ++k)
        if (model.strata[k].active) rows[k] = emissions(full, model.kernel, k);
    auto loss = [&](double epsilon) {
        std::array<double, 104> partial = {};
        for_each_stratum(pool, [&](int k) {
            const auto& group = model.strata[k];
            if (!group.active) return;
            std::vector<double> values(full.pairs.size());
            auto matrix = log_emissions(rows[k], group.background, epsilon);
            for (const auto& locus : panel[k]) {
                for (size_t p = 0; p < values.size(); ++p)
                    values[p] = likelihood(locus.fragments, matrix[p]) + group.log_prior[p];
                partial[k] += log_sum(values);
            }
        });
        double sum = 0;
        for (double value : partial) sum -= value;
        if (!std::isfinite(sum)) throw std::runtime_error("Nonfinite HP background likelihood.");
        return sum;
    };
    const std::vector<double> grid = {0., .0001, .001, .01, .03, .1, .25, .5, .75, 1.};
    std::vector<double> scores;
    std::pair<double, double> best = {std::numeric_limits<double>::infinity(), 0.};
    for (double x : grid) {
        scores.push_back(loss(x));
        best = std::min(best, std::make_pair(scores.back(), x));
    }
    for (size_t i = 0; i < grid.size(); ++i) {
        size_t lo = i ? i - 1 : i, hi = std::min(i + 1, grid.size() - 1);
        if (scores[i] <= scores[lo] && scores[i] <= scores[hi])
            best = std::min(best, minimize(loss, grid[lo], grid[hi]));
    }
    return best.second;
}

} // namespace

counts_t fragment_counts(int length, const std::map<int, double>& histogram) {
    counts_t counts = {};
    for (const auto& entry : histogram) counts[bin(length, entry.first)] += entry.second;
    return counts;
}

model_t::model_t(const std::string& fname, const hp_stutter_profile_t& profile, int threads) {
    panel_t panel;
    ctpl::thread_pool pool(threads);
    read_panel(fname, panel, *this);
    for (int k = 0; k < 104; ++k) {
        for (int d = -3; d <= 3; ++d)
            kernel[k][d + 3] = profile.rate(bases[k / 26], 5 + k % 26, d);
        double sum = total(kernel[k]);
        if (!(sum > 0)) throw std::runtime_error("Invalid HP stutter profile.");
        for (double& rate : kernel[k]) rate /= sum;
    }
    learn_kernel(panel, *this, central, pool);
    bool has_background = false;
    int active = 0;
    for (int k = 0; k < 104; ++k) {
        auto& group = strata[k];
        if (!group.active) continue;
        has_background |= total(group.background) > 0;
        ++active;
    }
    for_each_stratum(pool, [&](int k) {
        auto& group = strata[k];
        if (!group.active) return;
        extend_prior(panel[k], kernel, k, central, wider, group.prior);
        extend_prior(panel[k], kernel, k, wider, full, group.prior);
        group.log_prior = log_weights(group.prior);
    });
    if (!has_background) {
        for (auto& group : strata) group.active = false;
        std::cerr << "No supported HP background observations. HP dosage features are unavailable.\n";
        return;
    }
    learn_kernel(panel, *this, full, pool);
    epsilon = fit_background(panel, *this, pool);
    for (int k = 0; k < 104; ++k) {
        auto& group = strata[k];
        if (group.active) group.log_likelihood = log_emissions(emissions(full, kernel, k), group.background, epsilon);
    }
    std::cerr << "HP dosage fit used " << active << " strata, background fraction " << epsilon << ".\n";
}

const stratum_t* model_t::lookup(char base, int length) const {
    int k = stratum(base, length);
    return k >= 0 && strata[k].active ? &strata[k] : nullptr;
}

std::array<float, 3> stratum_t::features(int ref_length, int offset, const counts_t& fragments) const {
    if (!active || offset == 0 || offset < -10 || offset > 10 || ref_length + offset < 1)
        return {{NAN, NAN, NAN}};

    // Condition on one chromosome carrying this ALT. Enumerate possible lengths
    // on the other chromosome. The contrast compares likelihoods before priors.
    const int a = 10 + offset;
    double logp[21];
    double peak = neg_inf, same = neg_inf, best_other = neg_inf;
    for (int other = 0; other < 21; ++other) {
        logp[other] = neg_inf;
        if (ref_length + other - 10 < 1) continue;
        const int left = std::min(a, other), right = std::max(a, other);
        const int pair = left * (43 - left) / 2 + right - left;
        double ll = 0., value = log_prior[pair];
        for (int j = 0; j < 23; ++j) {
            const double term = fragments[j] * log_likelihood[pair][j];
            ll += term;
            value += term;
        }
        if (other == a) same = ll;
        else best_other = std::max(best_other, ll);
        logp[other] = value;
        peak = std::max(peak, value);
    }
    double sum = 0.;
    for (double value : logp) sum += std::exp(value - peak);
    const double p = std::exp(logp[a] - (peak + std::log(sum)));
    if (!(p >= 0. && p <= 1.) || !std::isfinite(same - best_other))
        throw std::runtime_error("Invalid conditional HP statistics.");
    return {{float(p), float(same - best_other), float(total(fragments))}};
}

} // namespace hp_dosage
