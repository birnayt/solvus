#include "solvus_core/ploidy_hmm.hpp"
#include "solvus_core/math_utils.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace solvus::hmm {
using std::size_t;
using solvus::log_betabinom;
using solvus::logsumexp2;
constexpr double kLogHalf = -0.693147180559945309417;

namespace {

inline double emit_ll(int k, int n, double p, double conc) {
    if (conc <= 0.0 || conc >= 1.0e7) {
        return solvus::log_binom_pmf(k, n, p);
    }
    return log_betabinom(k, n, p * conc, (1.0 - p) * conc);
}

inline double interp_baf(const double* row, const double* p_grid, size_t n_grid, double p) {
    if (n_grid == 0) return 0.0;
    if (p <= p_grid[0] || n_grid == 1) return row[0];
    if (p >= p_grid[n_grid - 1]) return row[n_grid - 1];
    // Assume uniform grid for O(1) lookup, fallback to binary search if needed
    double p0 = p_grid[0];
    double p1 = p_grid[n_grid - 1];
    double pos = (p - p0) / (p1 - p0) * static_cast<double>(n_grid - 1);
    size_t idx = static_cast<size_t>(pos);
    if (idx >= n_grid - 1) return row[n_grid - 1];
    if (p >= p_grid[idx] && p <= p_grid[idx + 1]) {
        double denom = p_grid[idx + 1] - p_grid[idx];
        double t = (denom > 0.0) ? (p - p_grid[idx]) / denom : 0.0;
        return row[idx] * (1.0 - t) + row[idx + 1] * t;
    }
    auto it = std::upper_bound(p_grid, p_grid + n_grid, p);
    size_t hi = static_cast<size_t>(it - p_grid);
    if (hi == 0) return row[0];
    size_t lo = hi - 1;
    double denom = p_grid[hi] - p_grid[lo];
    double t = (denom > 0.0) ? (p - p_grid[lo]) / denom : 0.0;
    return row[lo] * (1.0 - t) + row[hi] * t;
}

} // namespace

double phased_baf_loglik(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    size_t n,
    double p_major,
    double switch_err,
    double conc
) {
    if (n == 0) return 0.0;
    double pm = std::clamp(p_major, 0.5, 1.0 - 1.0e-12);
    double pmin = 1.0 - pm;
    double sw = std::clamp(switch_err, 1.0e-12, 0.5);
    double log_stay = std::log1p(-sw);
    double log_flip = std::log(sw);

    double total = 0.0;
    bool in_block = false;
    int64_t prev_ps = 0;
    double a0 = 0.0;
    double a1 = 0.0;

    for (size_t i = 0; i < n; ++i) {
        int d = dp[i];
        if (d <= 0) continue;
        int k = std::clamp(static_cast<int>(alt[i]), 0, d);
        int64_t blk = ps[i];
        int ph = (phase[i] != 0) ? 1 : 0;
        double e_maj = emit_ll(k, d, pm, conc);
        double e_min = emit_ll(k, d, pmin, conc);
        double e0 = (ph == 0) ? e_maj : e_min;
        double e1 = (ph == 0) ? e_min : e_maj;

        if (blk <= 0) {
            if (in_block) {
                total += logsumexp2(a0, a1);
                in_block = false;
            }
            total += logsumexp2(kLogHalf + e0, kLogHalf + e1);
        } else {
            if (!in_block || blk != prev_ps) {
                if (in_block) {
                    total += logsumexp2(a0, a1);
                }
                a0 = kLogHalf + e0;
                a1 = kLogHalf + e1;
                prev_ps = blk;
                in_block = true;
            } else {
                double na0 = logsumexp2(a0 + log_stay, a1 + log_flip) + e0;
                double na1 = logsumexp2(a1 + log_stay, a0 + log_flip) + e1;
                a0 = na0;
                a1 = na1;
            }
        }
    }
    if (in_block) {
        total += logsumexp2(a0, a1);
    }
    return total;
}

double unphased_baf_loglik(
    const int32_t* alt,
    const int32_t* dp,
    size_t n,
    double p_major,
    double conc
) {
    if (n == 0) return 0.0;
    double pm = std::clamp(p_major, 0.5, 1.0 - 1.0e-12);
    double pmin = 1.0 - pm;
    double total = 0.0;
    for (size_t i = 0; i < n; ++i) {
        int d = dp[i];
        if (d <= 0) continue;
        int k = std::clamp(static_cast<int>(alt[i]), 0, d);
        double e0 = emit_ll(k, d, pm, conc);
        double e1 = emit_ll(k, d, pmin, conc);
        total += logsumexp2(kLogHalf + e0, kLogHalf + e1);
    }
    return total;
}

std::vector<double> precompute_baf_table(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    bool is_phased,
    const int64_t* seg_offsets,
    size_t n_segs,
    const double* p_grid,
    size_t n_grid,
    double switch_err,
    double conc,
    int threads
) {
    std::vector<double> table(n_segs * n_grid, 0.0);
    if (n_segs == 0 || n_grid == 0) return table;
    (void)threads;
    size_t total_jobs = n_segs * n_grid;
#ifdef _OPENMP
    int nt = solvus::effective_threads(threads);
#pragma omp parallel for schedule(dynamic, 4) num_threads(nt)
#endif
    for (size_t job = 0; job < total_jobs; ++job) {
        size_t s = job / n_grid;
        size_t g = job % n_grid;
        int64_t lo = seg_offsets[s];
        int64_t hi = seg_offsets[s + 1];
        size_t m = (hi > lo) ? static_cast<size_t>(hi - lo) : 0;
        if (m == 0) {
            table[job] = 0.0;
        } else if (is_phased) {
            table[job] = phased_baf_loglik(alt + lo, dp + lo, ps + lo, phase + lo, m, p_grid[g], switch_err, conc);
        } else {
            table[job] = unphased_baf_loglik(alt + lo, dp + lo, m, p_grid[g], conc);
        }
    }
    return table;
}

double ploidy_segment_loglik(
    double lrr,
    const int32_t* alt,
    const int32_t* dp,
    size_t n_snps,
    double rho,
    double psi,
    int n_a,
    int n_b,
    double sigma_lrr,
    double delta_lrr,
    double conc
) {
    double r = std::clamp(rho, 0.0, 1.0);
    double p = std::clamp(psi, 0.5, 12.0);
    int na = std::max(n_a, n_b);
    int nb = std::min(n_a, n_b);
    double ct = static_cast<double>(na + nb);
    double denom_g = r * p + 2.0 * (1.0 - r);
    double denom_s = std::max(r * ct + 2.0 * (1.0 - r), 1.0e-3);
    double mu_lrr = std::log2(denom_s / std::max(denom_g, 1.0e-3)) + delta_lrr;
    double sig = std::max(sigma_lrr, 1.0e-3);
    double resid = lrr - mu_lrr;
    constexpr double df = 4.0;
    double ll_lrr = -0.5 * (df + 1.0) * std::log1p((resid * resid) / (df * sig * sig)) - std::log(sig);
    double p_maj = (r * static_cast<double>(na) + (1.0 - r)) / denom_s;
    double ll_baf = unphased_baf_loglik(alt, dp, n_snps, p_maj, conc);
    return ll_lrr + ll_baf;
}

std::vector<double> eval_ploidy_grid(
    const double* seg_lrr,
    const double* seg_w,
    const double* baf_table,
    size_t n_segs,
    const double* p_grid,
    size_t n_grid,
    const int32_t* states_a,
    const int32_t* states_b,
    size_t n_states,
    const double* rho_grid,
    size_t n_rho,
    const double* psi_grid,
    size_t n_psi,
    double sigma_lrr,
    double t_df,
    int threads
) {
    std::vector<double> scores(n_rho * n_psi, kNegInf);
    if (n_segs == 0 || n_states == 0 || n_rho == 0 || n_psi == 0) return scores;
    double sig2 = std::max(sigma_lrr, 1.0e-3);
    sig2 *= sig2;
    double df = std::max(t_df, 1.0);
    double inv_df_sig2 = 1.0 / (df * sig2);
    double half_df1 = 0.5 * (df + 1.0);
    double sum_w = 0.0;
    for (size_t s = 0; s < n_segs; ++s) sum_w += seg_w[s];
    if (sum_w <= 0.0) sum_w = 1.0;

    (void)threads;
    size_t total = n_rho * n_psi;
#ifdef _OPENMP
    int nt = solvus::effective_threads(threads);
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (size_t idx = 0; idx < total; ++idx) {
        size_t ir = idx / n_psi;
        size_t ip = idx % n_psi;
        double rho = rho_grid[ir];
        double psi = psi_grid[ip];
        double denom_g = std::max(rho * psi + 2.0 * (1.0 - rho), 1.0e-3);
        double log2_dg = std::log2(denom_g);

        double mu_lrr[64];
        double p_maj[64];
        double prior[64];
        size_t ns = std::min(n_states, size_t{64});
        for (size_t k = 0; k < ns; ++k) {
            int na = states_a[k];
            int nb = states_b[k];
            double ct = static_cast<double>(na + nb);
            double ds = std::max(rho * ct + 2.0 * (1.0 - rho), 1.0e-3);
            mu_lrr[k] = std::log2(ds) - log2_dg;
            p_maj[k] = std::clamp((rho * static_cast<double>(na) + (1.0 - rho)) / ds, 0.5, 0.9999);
            // Gentle parsimony prior favoring moderate total copy number
            double dev = ct - psi;
            prior[k] = -0.05 * dev * dev;
            if (na == 0 && nb == 0) prior[k] -= 0.5;
        }

        double tot_ll = 0.0;
        double w_cn = 0.0;
        // Scale LRR weight by segment relative weight (10-bin effective weight per segment)
        for (size_t s = 0; s < n_segs; ++s) {
            double best = kNegInf;
            size_t best_k = 0;
            const double* row = baf_table + s * n_grid;
            double lrr_s = seg_lrr[s];
            double ws = seg_w[s];
            for (size_t k = 0; k < ns; ++k) {
                double d = lrr_s - mu_lrr[k];
                double ll_l = -ws * half_df1 * std::log1p(d * d * inv_df_sig2);
                double ll_b = interp_baf(row, p_grid, n_grid, p_maj[k]);
                double sc = ll_l + ll_b + prior[k];
                if (sc > best) {
                    best = sc;
                    best_k = k;
                }
            }
            tot_ll += best;
            w_cn += ws * static_cast<double>(states_a[best_k] + states_b[best_k]);
        }
        // Self-consistency between candidate psi and inferred segment-weighted ploidy
        double psi_hat = w_cn / sum_w;
        double pd = (psi_hat - psi) / 0.12;
        tot_ll -= 0.5 * std::min(sum_w, 200.0) * pd * pd;
        scores[idx] = tot_ll;
    }
    return scores;
}

} // namespace solvus
