#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "solvus_core/math_utils.hpp"

namespace solvus {

enum class FilterCode : uint8_t {
    PASS = 0,
    LOW_EV = 1,
    GERMLINE = 2,
    ARTIFACT_ORIENT = 3,
    ARTIFACT_STRAND = 4,
    ARTIFACT_END = 5,
    ARTIFACT_MAPQ = 6,
    ARTIFACT_BQ = 7,
    ARTIFACT_DUP = 8,
    ARTIFACT_CLIP = 9,
    ARTIFACT_MULTI = 10,
    ARTIFACT_SHARED = 11,
};

inline const char* filter_name(FilterCode fc) {
    switch (fc) {
        case FilterCode::PASS: return "PASS";
        case FilterCode::LOW_EV: return "LOW_EV";
        case FilterCode::GERMLINE: return "GERMLINE";
        case FilterCode::ARTIFACT_ORIENT: return "ARTIFACT_ORIENT";
        case FilterCode::ARTIFACT_STRAND: return "ARTIFACT_STRAND";
        case FilterCode::ARTIFACT_END: return "ARTIFACT_END";
        case FilterCode::ARTIFACT_MAPQ: return "ARTIFACT_MAPQ";
        case FilterCode::ARTIFACT_BQ: return "ARTIFACT_BQ";
        case FilterCode::ARTIFACT_DUP: return "ARTIFACT_DUP";
        case FilterCode::ARTIFACT_CLIP: return "ARTIFACT_CLIP";
        case FilterCode::ARTIFACT_MULTI: return "ARTIFACT_MULTI";
        case FilterCode::ARTIFACT_SHARED: return "ARTIFACT_SHARED";
    }
    return "LOW_EV";
}

// Exact 2-state Binomial forward HMM for phased germline het-SNP BAF.
// Matches solvus._twin.phased_baf_loglik identically.
inline double phased_baf_loglik(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    int64_t n_snps,
    double p_major,
    double switch_err
) {
    if (n_snps <= 0) return 0.0;
    double pm = clamp_prob(p_major, 1e-9);
    double sw = clamp_prob(switch_err, 1e-12);
    if (sw > 0.5) sw = 0.5;
    double log_stay = std::log1p(-sw);
    double log_sw = std::log(sw);
    double log_half = std::log(0.5);

    double total = 0.0;
    double a0 = 0.0, a1 = 0.0;
    bool in_block = false;
    int64_t prev_ps = -1;

    for (int64_t i = 0; i < n_snps; ++i) {
        int32_t d = dp[i];
        if (d <= 0) continue;
        int32_t k = alt[i];
        if (k < 0) k = 0;
        if (k > d) k = d;
        int8_t ph = phase ? phase[i] : 0;
        int32_t h0 = (ph == 0) ? k : (d - k);
        double e0 = log_binom_pmf(h0, d, pm);
        double e1 = log_binom_pmf(h0, d, 1.0 - pm);
        int64_t cur_ps = ps ? ps[i] : 0;
        bool same_block = in_block && (cur_ps > 0) && (cur_ps == prev_ps);
        if (!same_block) {
            if (in_block) {
                total += logsumexp2(a0, a1);
            }
            a0 = log_half + e0;
            a1 = log_half + e1;
            in_block = true;
            prev_ps = cur_ps;
        } else {
            double na0 = logsumexp2(a0 + log_stay, a1 + log_sw) + e0;
            double na1 = logsumexp2(a0 + log_sw, a1 + log_stay) + e1;
            a0 = na0;
            a1 = na1;
        }
    }
    if (in_block) {
        total += logsumexp2(a0, a1);
    }
    return total;
}

// Beta-Binomial (or Binomial when kappa >= 1e6) 2-state forward HMM with optional reference-bias center.
inline double phased_baf_loglik_bb(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    int64_t n_snps,
    double p_major,
    double switch_err,
    double kappa,
    double p_center = 0.5
) {
    if (n_snps <= 0) return 0.0;
    double pm = clamp_prob(p_major, 1e-6);
    double delta = std::abs(pm - 0.5);
    double p_hi = clamp_prob(p_center + delta, 1e-6);
    double p_lo = clamp_prob(p_center - delta, 1e-6);
    double sw = clamp_prob(switch_err, 1e-12);
    if (sw > 0.5) sw = 0.5;
    double log_stay = std::log1p(-sw);
    double log_sw = std::log(sw);
    double log_half = std::log(0.5);
    bool use_bb = (std::isfinite(kappa) && kappa > 0.5 && kappa < 1e6);

    double total = 0.0;
    double a0 = 0.0, a1 = 0.0;
    bool in_block = false;
    int64_t prev_ps = -1;

    for (int64_t i = 0; i < n_snps; ++i) {
        int32_t d = dp[i];
        if (d <= 0) continue;
        int32_t k = std::clamp(alt[i], int32_t(0), d);
        int8_t ph = phase ? phase[i] : 0;
        int32_t h0 = (ph == 0) ? k : (d - k);
        // Apply ref-bias symmetrically in alt coordinates when ph==1
        double e0, e1;
        if (use_bb) {
            if (ph == 0) {
                e0 = log_betabinom(k, d, kappa * p_hi, kappa * (1.0 - p_hi));
                e1 = log_betabinom(k, d, kappa * p_lo, kappa * (1.0 - p_lo));
            } else {
                e0 = log_betabinom(k, d, kappa * p_lo, kappa * (1.0 - p_lo));
                e1 = log_betabinom(k, d, kappa * p_hi, kappa * (1.0 - p_hi));
            }
        } else {
            (void)h0;
            double q0 = (ph == 0) ? p_hi : p_lo;
            double q1 = (ph == 0) ? p_lo : p_hi;
            e0 = log_binom_pmf(k, d, q0);
            e1 = log_binom_pmf(k, d, q1);
        }
        int64_t cur_ps = ps ? ps[i] : 0;
        bool same_block = in_block && (cur_ps > 0) && (cur_ps == prev_ps);
        if (!same_block) {
            if (in_block) total += logsumexp2(a0, a1);
            a0 = log_half + e0;
            a1 = log_half + e1;
            in_block = true;
            prev_ps = cur_ps;
        } else {
            double na0 = logsumexp2(a0 + log_stay, a1 + log_sw) + e0;
            double na1 = logsumexp2(a0 + log_sw, a1 + log_stay) + e1;
            a0 = na0;
            a1 = na1;
        }
    }
    if (in_block) total += logsumexp2(a0, a1);
    return total;
}

// Forward-backward expected switch-error counts for a single segment.
inline std::pair<double, double> phased_baf_fb_switches(
    const int32_t* alt,
    const int32_t* dp,
    const int64_t* ps,
    const int8_t* phase,
    int64_t n_snps,
    double p_major,
    double switch_err,
    double kappa,
    double p_center = 0.5
) {
    if (n_snps <= 1 || !ps) return {0.0, 0.0};
    double pm = clamp_prob(p_major, 1e-6);
    double delta = std::abs(pm - 0.5);
    if (delta < 1e-4) return {0.0, 0.0};
    double p_hi = clamp_prob(p_center + delta, 1e-6);
    double p_lo = clamp_prob(p_center - delta, 1e-6);
    double sw = clamp_prob(switch_err, 1e-6);
    if (sw > 0.49) sw = 0.49;
    double log_stay = std::log1p(-sw);
    double log_sw = std::log(sw);
    double log_half = std::log(0.5);
    bool use_bb = (std::isfinite(kappa) && kappa > 0.5 && kappa < 1e6);

    double exp_sw = 0.0;
    double exp_tot = 0.0;

    int64_t i = 0;
    std::vector<double> f0, f1, e0v, e1v;
    while (i < n_snps) {
        int64_t bps = ps[i];
        int64_t j = i + 1;
        if (bps > 0) {
            while (j < n_snps && ps[j] == bps) ++j;
        }
        int64_t len = j - i;
        if (len >= 2 && bps > 0) {
            f0.resize(len);
            f1.resize(len);
            e0v.resize(len);
            e1v.resize(len);
            for (int64_t t = 0; t < len; ++t) {
                int32_t d = dp[i + t];
                int32_t k = std::clamp(alt[i + t], int32_t(0), std::max(0, d));
                int8_t ph = phase ? phase[i + t] : 0;
                double q0 = (ph == 0) ? p_hi : p_lo;
                double q1 = (ph == 0) ? p_lo : p_hi;
                if (d <= 0) {
                    e0v[t] = 0.0;
                    e1v[t] = 0.0;
                } else if (use_bb) {
                    e0v[t] = log_betabinom(k, d, kappa * q0, kappa * (1.0 - q0));
                    e1v[t] = log_betabinom(k, d, kappa * q1, kappa * (1.0 - q1));
                } else {
                    e0v[t] = log_binom_pmf(k, d, q0);
                    e1v[t] = log_binom_pmf(k, d, q1);
                }
                if (t == 0) {
                    f0[0] = log_half + e0v[0];
                    f1[0] = log_half + e1v[0];
                } else {
                    f0[t] = logsumexp2(f0[t - 1] + log_stay, f1[t - 1] + log_sw) + e0v[t];
                    f1[t] = logsumexp2(f0[t - 1] + log_sw, f1[t - 1] + log_stay) + e1v[t];
                }
            }
            double logZ = logsumexp2(f0[len - 1], f1[len - 1]);
            double b0 = 0.0, b1 = 0.0;
            for (int64_t t = len - 2; t >= 0; --t) {
                double p01 = std::exp(f0[t] + log_sw + e1v[t + 1] + b1 - logZ);
                double p10 = std::exp(f1[t] + log_sw + e0v[t + 1] + b0 - logZ);
                if (std::isfinite(p01 + p10)) {
                    exp_sw += p01 + p10;
                    exp_tot += 1.0;
                }
                double nb0 = logsumexp2(log_stay + e0v[t + 1] + b0, log_sw + e1v[t + 1] + b1);
                double nb1 = logsumexp2(log_sw + e0v[t + 1] + b0, log_stay + e1v[t + 1] + b1);
                b0 = nb0;
                b1 = nb1;
            }
        }
        i = j;
    }
    return {exp_sw, exp_tot};
}

// Single-segment LRR + unphased Binomial BAF log-likelihood (exact twin parity).
inline double ploidy_segment_loglik(
    double lrr,
    const int32_t* baf_alt,
    const int32_t* baf_dp,
    int64_t n_snps,
    double rho,
    double psi,
    int n_a,
    int n_b,
    double sigma_lrr
) {
    double r = std::clamp(rho, 0.0, 1.0);
    double p = std::max(psi, 0.1);
    double cn = static_cast<double>(n_a + n_b);
    double denom = r * p + 2.0 * (1.0 - r);
    double num = r * cn + 2.0 * (1.0 - r);
    double mu_lrr = std::log2(std::max(num, 1e-6) / std::max(denom, 1e-6));
    double ll = log_norm_pdf(lrr, mu_lrr, std::max(sigma_lrr, 1e-4));

    if (n_snps > 0 && baf_alt && baf_dp) {
        double p_maj = (r * static_cast<double>(std::max(n_a, n_b)) + (1.0 - r)) / std::max(num, 1e-6);
        p_maj = clamp_prob(p_maj, 1e-9);
        double log_half = std::log(0.5);
        for (int64_t i = 0; i < n_snps; ++i) {
            int32_t d = baf_dp[i];
            if (d <= 0) continue;
            int32_t k = std::clamp(baf_alt[i], int32_t(0), d);
            ll += logsumexp2(
                log_half + log_binom_pmf(k, d, p_maj),
                log_half + log_binom_pmf(k, d, 1.0 - p_maj)
            );
        }
    }
    return ll;
}

// Canonical 25-point VAF quadrature grid covering [0.0005, 0.96]
inline constexpr int kVafGrid = 25;
inline constexpr std::array<double, kVafGrid> kVafPts = {
    0.0005, 0.001, 0.002, 0.0035, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03,
    0.045, 0.06, 0.08, 0.10, 0.13, 0.17, 0.22, 0.28, 0.35, 0.42,
    0.50, 0.60, 0.72, 0.85, 0.96
};

inline double log_beta_prior_unnorm(double f, double a, double b) {
    return (a - 1.0) * std::log(f) + (b - 1.0) * std::log1p(-f);
}

inline std::array<double, kVafGrid> make_vaf_logw(double a, double b) {
    std::array<double, kVafGrid> lw{};
    for (int i = 0; i < kVafGrid; ++i) {
        double lo = (i == 0) ? 0.0 : 0.5 * (kVafPts[i - 1] + kVafPts[i]);
        double hi = (i == kVafGrid - 1) ? 1.0 : 0.5 * (kVafPts[i] + kVafPts[i + 1]);
        double df = std::max(1e-6, hi - lo);
        lw[i] = log_beta_prior_unnorm(kVafPts[i], a, b) + std::log(df);
    }
    double z = logsumexp_arr(lw.data(), kVafGrid);
    for (int i = 0; i < kVafGrid; ++i) lw[i] -= z;
    return lw;
}

struct ChannelModel {
    std::array<double, 12> eps_f1r2{};
    std::array<double, 12> eps_f2r1{};
    std::array<double, 12> kappa_sub{};
    std::array<double, 12> eps_n{};
    std::array<double, 12> kappa_n{};
    // Log prior odds boost for orientation-biased damage channels per directed substitution (learned via EM)
    std::array<double, 12> log_prior_orient_f1r2{};
    std::array<double, 12> log_prior_orient_f2r1{};

    // 4-bin tandem-repeat stratified rates (0=unique, 1=mild, 2=moderate, 3=long STR/homopolymer)
    std::array<double, 4> rep_snv_mult{};
    std::array<double, 4> rep_snv_kappa{};
    std::array<double, 4> eps_ins{};
    std::array<double, 4> kappa_ins{};
    std::array<double, 4> eps_del{};
    std::array<double, 4> kappa_del{};
    std::array<double, 4> eps_ins_n{};
    std::array<double, 4> eps_del_n{};
    // Multi-base (|len| >= 2) empirical indel error rates per repeat bin (distinct from 1-bp indel error).
    std::array<double, 4> eps_ins_long{};
    std::array<double, 4> eps_del_long{};

    // Empirical high-Q (q_eff >= 30) error-rate multipliers:
    // end_err_mult: ed <= 3, 4..11, >= 12 (interior anchored at 1.0)
    // bq_err_mult:  q_eff 30..34, 35..39, >= 40 (relative to interior q_eff >= 30 mean)
    std::array<double, 3> end_err_mult{1.0, 1.0, 1.0};
    std::array<double, 3> bq_err_mult{1.0, 1.0, 1.0};
    double eps_q20 = 0.004;
    // Empirical paired-end fragment-length center and robust scale (1.4826 * MAD) from normal proper pairs.
    double isize_median = 350.0;
    double isize_sigma = 80.0;

    double bg_f1r2 = 0.5;
    double bg_fwd = 0.5;
    double eps_ss = 0.002;
    double eps_dup = 1e-6;
    double kappa_dup = 1e5;
    double tin_fraction = 0.0;

    bool has_umi = false;
    bool duplex_detected = false;
    bool tumor_no_qual = false;
    uint64_t cal_dup_pairs = 0;
    uint64_t cal_ss_mols = 0;
    uint64_t cal_disc_pairs = 0;

    // 7-component read-level EM mixture weights:
    // [true_mol, seq_err, orient_F1R2, orient_F2R1, end_err, map_err, clip_err]
    std::array<double, 7> em_pi{};

    // Genomic locus priors (log scale handled during scoring)
    double pi_som = 1.5e-6;
    double pi_som_indel = 1.5e-6;
    double vaf_alpha = 0.7;
    double vaf_beta = 1.4;
    std::array<double, kVafGrid> lw_som{};
    double pi_germ_het = 7e-4;
    double pi_germ_hom = 3e-4;
    double pi_art_base = 1e-7;
    double pi_art_orient = 1e-7;
    double pi_art_strand = 1e-7;
    double pi_art_end = 1e-7;
    double pi_art_shared = 5e-7;
    double pi_art_shared_indel = 5e-7;

    ChannelModel() {
        eps_f1r2.fill(5e-4);
        eps_f2r1.fill(5e-4);
        kappa_sub.fill(800.0);
        eps_n.fill(5e-4);
        kappa_n.fill(800.0);
        log_prior_orient_f1r2.fill(std::log(1e-7));
        log_prior_orient_f2r1.fill(std::log(1e-7));
        rep_snv_mult = {1.0, 2.0, 8.0, 25.0};
        rep_snv_kappa = {3000.0, 500.0, 50.0, 12.0};
        eps_ins = {1e-4, 6e-4, 5e-3, 3e-2};
        eps_del = {1.2e-4, 8e-4, 6e-3, 4e-2};
        kappa_ins = {500.0, 140.0, 22.0, 6.0};
        kappa_del = {450.0, 120.0, 20.0, 5.0};
        eps_ins_n = eps_ins;
        eps_del_n = eps_del;
        eps_ins_long = eps_ins;
        eps_del_long = eps_del;
        em_pi = {0.02, 0.50, 0.08, 0.08, 0.12, 0.12, 0.08};
        lw_som = make_vaf_logw(vaf_alpha, vaf_beta);
    }
};

struct LocusCounts {
    bool is_indel = false;
    bool is_del = false;
    bool has_normal = false;
    int ref_idx = 0;
    int alt_idx = 1;
    int hplen = 1;
    int rep_bin = 0;
    int indel_len = 1;

    // Single-strand (post-MI/QNAME collapse) quality-stratified counts (ref + primary alt)
    std::array<int32_t, 3> k_q{};  // q_eff <10, 10..19, 20..29
    std::array<int32_t, 3> n_q{};
    int32_t k_q3_f1r2 = 0;
    int32_t n_q3_f1r2 = 0;
    int32_t k_q3_f2r1 = 0;
    int32_t n_q3_f2r1 = 0;
    // Optional 3x3 (bq_tier * 3 + end_bin) decomposition of q_eff >= 30 single-strand counts
    // bq_tier: 0=30..34, 1=35..39, 2=>=40; end_bin: 0=0..3, 1=4..11, 2=>=12
    std::array<int32_t, 9> k_q3_f1_g{};
    std::array<int32_t, 9> n_q3_f1_g{};
    std::array<int32_t, 9> k_q3_f2_g{};
    std::array<int32_t, 9> n_q3_f2_g{};

    // Summary counts (SS only)
    int32_t t_ss_ref = 0;
    int32_t t_ss_alt = 0;
    int32_t t_other_alt = 0;  // 2nd/3rd non-ref non-germline alt alleles (SS + duplex)

    // Orientation & strand (SS only)
    int32_t t_alt_f1r2 = 0;
    int32_t t_alt_f2r1 = 0;
    int32_t t_ref_f1r2 = 0;
    int32_t t_ref_f2r1 = 0;
    int32_t t_alt_fwd = 0;
    int32_t t_alt_rev = 0;
    int32_t t_ref_fwd = 0;
    int32_t t_ref_rev = 0;

    // 3-bin covariate histograms (SS + duplex combined)
    // bin 0 = severe artifact-prone, bin 1 = moderate, bin 2 = clean
    std::array<int32_t, 3> end_ref{};
    std::array<int32_t, 3> end_alt{};
    std::array<int32_t, 3> clip_ref{};
    std::array<int32_t, 3> clip_alt{};
    std::array<int32_t, 3> bq_ref{};
    std::array<int32_t, 3> bq_alt{};
    std::array<int32_t, 3> mq_ref{};
    std::array<int32_t, 3> mq_alt{};
    std::array<int32_t, 3> nm_ref{};
    std::array<int32_t, 3> nm_alt{};

    // Duplex-confirmed counts (when /A and /B strands of same MI prefix are both observed)
    int32_t t_n_dup = 0;       // concordant duplex (ref + primary alt)
    int32_t t_k_dup = 0;       // concordant duplex carrying primary alt
    int32_t t_k_disc = 0;      // strand-discordant duplex where one strand carries primary alt
    int32_t t_n_dup_tot = 0;   // total paired duplex molecules (concordant + discordant)

    // Normal counts (post-MI/QNAME collapse)
    int32_t n_dp = 0;
    int32_t n_alt = 0;
    int32_t n_nearby_indel = 0;
};

struct LocusScore {
    double log_bf = -100.0;
    double post = 0.0;
    double ll_somatic = kNegInf;
    double ll_null = kNegInf;
    double ll_germ = kNegInf;
    double ll_art = kNegInf;
    double vaf_hat = 0.0;
    float post_orient = 0.0f;
    float post_strand = 0.0f;
    float post_end = 0.0f;
    float post_shared = 0.0f;
    FilterCode filter = FilterCode::LOW_EV;
};

inline LocusScore score_somatic_locus(const LocusCounts& c, const ChannelModel& ch, double* out_vaf_post = nullptr) {
    LocusScore out;
    int32_t t_alt_tot = c.t_ss_alt + c.t_k_dup;
    int32_t t_ref_tot = c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
    int32_t t_dp_tot = t_alt_tot + t_ref_tot;
    out.vaf_hat = (t_dp_tot > 0) ? static_cast<double>(t_alt_tot) / static_cast<double>(t_dp_tot) : 0.0;
    if (t_dp_tot <= 0 || t_alt_tot <= 0) {
        out.log_bf = -50.0;
        out.post = 0.0;
        out.filter = FilterCode::LOW_EV;
        return out;
    }

    int rb = std::clamp(c.rep_bin, 0, 3);
    int si = sub_idx(c.ref_idx, c.alt_idx);

    double e_f1, e_f2, kap, e_n, kap_n;
    if (c.is_indel) {
        const bool long_ind = (c.indel_len >= 2);
        if (long_ind) {
            e_f1 = c.is_del ? ch.eps_del_long[rb] : ch.eps_ins_long[rb];
        } else {
            e_f1 = c.is_del ? ch.eps_del[rb] : ch.eps_ins[rb];
        }
        e_f2 = e_f1;
        kap = c.is_del ? ch.kappa_del[rb] : ch.kappa_ins[rb];
        e_n = c.is_del ? ch.eps_del_n[rb] : ch.eps_ins_n[rb];
        kap_n = std::max(15.0, kap);
    } else {
        double rm = std::max(1.0, ch.rep_snv_mult[rb]);
        e_f1 = std::clamp(ch.eps_f1r2[si] * rm, 2.0e-5, 0.25);
        e_f2 = std::clamp(ch.eps_f2r1[si] * rm, 2.0e-5, 0.25);
        kap = (rb == 0) ? ch.kappa_sub[si] : std::min(ch.kappa_sub[si], ch.rep_snv_kappa[rb]);
        e_n = std::clamp(ch.eps_n[si] * std::sqrt(rm), 1e-4, 0.25);
        kap_n = std::min(ch.kappa_n[si], (rb == 0) ? ch.kappa_n[si] : std::max(40.0, ch.rep_snv_kappa[rb]));
    }

    // Effective error rates for lower-quality bins (q_eff = min(bq, mq))
    const double eq2_base = std::clamp(ch.eps_q20, 2e-4, 0.05);
    const double e_q[3] = {0.42, 0.04, std::max(eq2_base, 0.5 * (e_f1 + e_f2))};
    const double k_q_kap[3] = {20.0, 100.0, std::min(kap, 400.0)};
    const double kap_som = 500.0;

    // Share a single locus-level site-error draw (Gamma-Poisson / Beta-Binomial, concentration kap)
    // across q_eff >= 20 reads (F1R2, F2R1, Q20-29; plus bq_tier/end_bin grid for SNVs) using ordered
    // read-vector log-likelihoods (dropping binomial coefficients consistently in both H_0 and H_1).
    // Prevents locus-specific error hotspots (including STR slippage) that split across F1R2/F2R1
    // or Q-tiers from receiving spurious independent-bin overdispersion bonuses.
    const int32_t n_hi = c.n_q3_f1r2 + c.n_q3_f2r1 + c.n_q[2];
    const int32_t k_hi = c.k_q3_f1r2 + c.k_q3_f2r1 + c.k_q[2];
    const double lc_hi_sub = log_binom_coeff(c.n_q[2], c.k_q[2])
                           + log_binom_coeff(c.n_q3_f1r2, c.k_q3_f1r2)
                           + log_binom_coeff(c.n_q3_f2r1, c.k_q3_f2r1);
    double e_f1_bar = e_f1;
    double e_f2_bar = e_f2;
    double hi_ll_null = 0.0;
    if (n_hi > 0) {
        const double e_lo_base = c.is_indel ? 1.0e-6 : 2.0e-5;
        const double e_lo_eff = c.is_indel ? 1.0e-6 : 1.5e-5;
        const double e_base = std::clamp(0.5 * (e_f1 + e_f2), e_lo_base, 0.25);
        double M = 0.0;
        double sum_lm = 0.0;
        auto accum_orient = [&](int32_t k_tot, int32_t n_tot,
                                const std::array<int32_t, 9>& kg,
                                const std::array<int32_t, 9>& ng,
                                double e0) -> double {
            if (n_tot <= 0) return e0;
            int32_t gn = 0;
            if (!c.is_indel) {
                for (int i = 0; i < 9; ++i) gn += ng[i];
            }
            double m_o = 0.0;
            if (!c.is_indel && gn == n_tot) {
                for (int qb = 0; qb < 3; ++qb) {
                    double bm = std::max(1e-3, ch.bq_err_mult[qb]);
                    for (int eb = 0; eb < 3; ++eb) {
                        int idx = qb * 3 + eb;
                        if (ng[idx] <= 0) continue;
                        double em = std::max(1e-3, ch.end_err_mult[eb]);
                        double eff_e = std::clamp(e0 * bm * em, e_lo_eff, 0.50);
                        double mc = eff_e / e_base;
                        m_o += static_cast<double>(ng[idx]) * mc;
                        if (kg[idx] > 0) sum_lm += static_cast<double>(kg[idx]) * std::log(mc);
                    }
                }
            } else {
                double eff_e = std::clamp(e0, e_lo_eff, 0.50);
                double mc = eff_e / e_base;
                m_o = static_cast<double>(n_tot) * mc;
                if (k_tot > 0) sum_lm += static_cast<double>(k_tot) * std::log(mc);
            }
            M += m_o;
            return std::clamp(e_base * (m_o / static_cast<double>(n_tot)), e_lo_eff, 0.25);
        };
        e_f1_bar = accum_orient(c.k_q3_f1r2, c.n_q3_f1r2, c.k_q3_f1_g, c.n_q3_f1_g, e_f1);
        e_f2_bar = accum_orient(c.k_q3_f2r1, c.n_q3_f2r1, c.k_q3_f2_g, c.n_q3_f2_g, e_f2);
        if (c.n_q[2] > 0) {
            double eff_e2 = std::clamp(e_q[2], e_lo_eff, 0.50);
            double mc2 = eff_e2 / e_base;
            M += static_cast<double>(c.n_q[2]) * mc2;
            if (c.k_q[2] > 0) sum_lm += static_cast<double>(c.k_q[2]) * std::log(mc2);
        }
        double a0 = kap * e_base;
        double dn = static_cast<double>(n_hi);
        hi_ll_null = log_betabinom(k_hi, n_hi, a0, kap * (1.0 - e_base))
                   - log_binom_coeff(n_hi, k_hi)
                   + sum_lm
                   - (a0 + static_cast<double>(k_hi)) * (std::log(kap + M) - std::log(kap + dn));
    }

    // 1. Reference/null tumor allele likelihood
    auto ss_ll_null = [&]() -> double {
        double s = 0.0;
        for (int b = 0; b < 2; ++b) {
            if (c.n_q[b] > 0) {
                s += log_betabinom(c.k_q[b], c.n_q[b], k_q_kap[b] * e_q[b], k_q_kap[b] * (1.0 - e_q[b]));
            }
        }
        s += hi_ll_null;
        return s;
    };
    auto ss_ll_at_f = [&](double f) -> double {
        double s = -lc_hi_sub;
        for (int b = 0; b < 3; ++b) {
            if (c.n_q[b] > 0) {
                double p = f * (1.0 - e_q[b]) + (1.0 - f) * e_q[b];
                s += log_betabinom(c.k_q[b], c.n_q[b], kap_som * p, kap_som * (1.0 - p));
            }
        }
        if (c.n_q3_f1r2 > 0) {
            double p = f * (1.0 - e_f1_bar) + (1.0 - f) * e_f1_bar;
            s += log_betabinom(c.k_q3_f1r2, c.n_q3_f1r2, kap_som * p, kap_som * (1.0 - p));
        }
        if (c.n_q3_f2r1 > 0) {
            double p = f * (1.0 - e_f2_bar) + (1.0 - f) * e_f2_bar;
            s += log_betabinom(c.k_q3_f2r1, c.n_q3_f2r1, kap_som * p, kap_som * (1.0 - p));
        }
        return s;
    };

    double dup_ll_null = (c.t_n_dup > 0)
        ? log_betabinom(c.t_k_dup, c.t_n_dup, ch.kappa_dup * ch.eps_dup, ch.kappa_dup * (1.0 - ch.eps_dup))
        : 0.0;
    auto dup_ll_at_f = [&](double f) -> double {
        if (c.t_n_dup <= 0) return 0.0;
        double p = f * (1.0 - ch.eps_dup) + (1.0 - f) * ch.eps_dup;
        return log_binom_pmf(c.t_k_dup, c.t_n_dup, p);
    };

    double n_ll_null = (c.has_normal && c.n_dp > 0)
        ? log_betabinom(c.n_alt, c.n_dp, kap_n * e_n, kap_n * (1.0 - e_n))
        : 0.0;

    // Multi-allelic term (3rd/4th base count out of reads not supporting primary alt)
    int32_t n_non_alt1 = t_ref_tot + c.t_other_alt;
    double e_other = std::clamp(e_f1 + e_f2, 8e-4, 0.25);
    double ll_other_shared = (n_non_alt1 > 0)
        ? log_betabinom(c.t_other_alt, n_non_alt1, kap * e_other, kap * (1.0 - e_other))
        : 0.0;
    double ll_other_multi = (n_non_alt1 > 0)
        ? log_betabinom(c.t_other_alt, n_non_alt1, 1.0, 4.0)
        : 0.0;

    // Strand-discordant duplex term
    double kap_disc = 500.0;
    double ll_disc_shared = (c.t_n_dup_tot > 0)
        ? log_betabinom(c.t_k_disc, c.t_n_dup_tot, kap_disc * ch.eps_ss, kap_disc * (1.0 - ch.eps_ss))
        : 0.0;
    double ll_disc_art = (c.t_n_dup_tot > 0)
        ? log_betabinom(c.t_k_disc, c.t_n_dup_tot, 1.0, 10.0)
        : 0.0;

    // 2. Joint covariate log-likelihoods (alt reads conditioned on ref reads)
    int32_t n_alt_ss = c.t_alt_f1r2 + c.t_alt_f2r1;
    double cov_orient_shared = (n_alt_ss > 0)
        ? log_betabinom(c.t_alt_f1r2, n_alt_ss, 2.0 + c.t_ref_f1r2, 2.0 + c.t_ref_f2r1)
        : 0.0;
    double cov_orient_f1 = (n_alt_ss > 0)
        ? log_betabinom(c.t_alt_f1r2, n_alt_ss, 12.0, 0.5)
        : 0.0;
    double cov_orient_f2 = (n_alt_ss > 0)
        ? log_betabinom(c.t_alt_f1r2, n_alt_ss, 0.5, 12.0)
        : 0.0;

    int32_t n_alt_str = c.t_alt_fwd + c.t_alt_rev;
    double cov_strand_shared = (n_alt_str > 0)
        ? log_betabinom(c.t_alt_fwd, n_alt_str, 2.0 + c.t_ref_fwd, 2.0 + c.t_ref_rev)
        : 0.0;
    double cov_strand_fwd = (n_alt_str > 0)
        ? log_betabinom(c.t_alt_fwd, n_alt_str, 12.0, 0.5)
        : 0.0;
    double cov_strand_rev = (n_alt_str > 0)
        ? log_betabinom(c.t_alt_fwd, n_alt_str, 0.5, 12.0)
        : 0.0;

    // 3-bin Dirichlet-Multinomial covariates (bin 0 = severe, 1 = moderate, 2 = clean)
    double cov_end_shared = log_dirmult3(
        c.end_alt[0], c.end_alt[1], c.end_alt[2],
        0.25 + c.end_ref[0], 0.45 + c.end_ref[1], 3.3 + c.end_ref[2]);
    double cov_end_art = log_dirmult3(
        c.end_alt[0], c.end_alt[1], c.end_alt[2], 6.5, 3.5, 0.25);

    double cov_clip_shared = log_dirmult3(
        c.clip_alt[0], c.clip_alt[1], c.clip_alt[2],
        0.3 + c.clip_ref[0], 0.5 + c.clip_ref[1], 3.0 + c.clip_ref[2]);
    double cov_clip_art = log_dirmult3(
        c.clip_alt[0], c.clip_alt[1], c.clip_alt[2], 9.0, 1.5, 0.4);

    double cov_bq_shared = log_dirmult3(
        c.bq_alt[0], c.bq_alt[1], c.bq_alt[2],
        0.3 + c.bq_ref[0], 0.5 + c.bq_ref[1], 4.0 + c.bq_ref[2]);
    double cov_bq_art = log_dirmult3(
        c.bq_alt[0], c.bq_alt[1], c.bq_alt[2], 9.0, 2.0, 0.4);

    // MAPQ shared anchors softly to uniquely mapped reference reads so all-MAPQ0 repeats are penalized
    double cov_mq_shared = log_dirmult3(
        c.mq_alt[0], c.mq_alt[1], c.mq_alt[2],
        0.25 + 0.35 * c.mq_ref[0], 0.5 + 0.65 * c.mq_ref[1], 10.0 + c.mq_ref[2]);
    double cov_mq_art = log_dirmult3(
        c.mq_alt[0], c.mq_alt[1], c.mq_alt[2], 9.0, 2.0, 0.4);

    double cov_nm_shared = log_dirmult3(
        c.nm_alt[0], c.nm_alt[1], c.nm_alt[2],
        0.25 + 0.5 * c.nm_ref[0], 0.5 + c.nm_ref[1], 4.0 + c.nm_ref[2]);
    double cov_nm_art = log_dirmult3(
        c.nm_alt[0], c.nm_alt[1], c.nm_alt[2], 9.0, 2.0, 0.4);

    double cov_shared_sum = cov_orient_shared + cov_strand_shared + cov_end_shared
                          + cov_clip_shared + cov_bq_shared + cov_mq_shared + cov_nm_shared;

    // 3. Marginalize over VAF grid
    const auto& lw_som = ch.lw_som;
    static const auto lw_art = make_vaf_logw(0.8, 3.0);
    static const auto lw_ghet_t = make_vaf_logw(1.5, 1.5);
    static const auto lw_ghet_to = make_vaf_logw(35.0, 35.0);
    static const auto lw_ghom = make_vaf_logw(40.0, 1.2);

    std::array<double, kVafGrid> buf_som{}, buf_art_all{}, buf_art_ss{}, buf_art_sh{}, buf_ghet{}, buf_ghom{};
    double tin = std::clamp(ch.tin_fraction, 0.0, 0.25);
    // Use c.n_alt consistently across H_0, H_som, H_art_shared, and H_germ so all hypotheses score the same count.
    int32_t n_alt_shared = std::clamp(c.n_alt, int32_t(0), std::max(int32_t(0), c.n_dp));
    double n_ghet_ll = (c.has_normal && c.n_dp > 0) ? log_betabinom(c.n_alt, c.n_dp, 35.0, 35.0) : 0.0;
    double n_ghom_ll = (c.has_normal && c.n_dp > 0) ? log_betabinom(c.n_alt, c.n_dp, 40.0, 1.2) : 0.0;

    for (int i = 0; i < kVafGrid; ++i) {
        double f = kVafPts[i];
        double l_ss = ss_ll_at_f(f);
        double l_dp = dup_ll_at_f(f);
        double l_n_som = n_ll_null;
        if (c.has_normal && c.n_dp > 0 && tin > 1e-6) {
            double pn = clamp_prob(e_n + tin * f, 1e-6);
            double kn = std::max(kap_n, 250.0);
            l_n_som = log_betabinom(c.n_alt, c.n_dp, kn * pn, kn * (1.0 - pn));
        }
        buf_som[i] = lw_som[i] + l_ss + l_dp + l_n_som;
        buf_art_all[i] = lw_art[i] + l_ss + l_dp + n_ll_null;
        buf_art_ss[i] = lw_art[i] + l_ss + dup_ll_null + n_ll_null;
        if (c.has_normal && c.n_dp > 0) {
            double l_n_sh = log_binom_pmf(n_alt_shared, c.n_dp, clamp_prob(f * (1.0 - e_n) + (1.0 - f) * e_n, 1e-6));
            buf_art_sh[i] = lw_art[i] + l_ss + l_dp + l_n_sh;
        } else {
            buf_art_sh[i] = kNegInf;
        }
        buf_ghet[i] = (c.has_normal ? lw_ghet_t[i] : lw_ghet_to[i]) + l_ss + l_dp + n_ghet_ll;
        buf_ghom[i] = lw_ghom[i] + l_ss + l_dp + n_ghom_ll;
    }

    double ll_y_null = ss_ll_null() + dup_ll_null + n_ll_null;
    double ll_y_som = logsumexp_arr(buf_som.data(), kVafGrid);
    if (out_vaf_post) {
        for (int i = 0; i < kVafGrid; ++i) {
            out_vaf_post[i] = std::isfinite(ll_y_som) ? std::exp(std::clamp(buf_som[i] - ll_y_som, -700.0, 0.0)) : 0.0;
        }
    }
    double ll_y_art_all = logsumexp_arr(buf_art_all.data(), kVafGrid);
    double ll_y_art_ss = logsumexp_arr(buf_art_ss.data(), kVafGrid);
    double ll_y_art_sh = logsumexp_arr(buf_art_sh.data(), kVafGrid);
    double ll_y_ghet = logsumexp_arr(buf_ghet.data(), kVafGrid);
    double ll_y_ghom = logsumexp_arr(buf_ghom.data(), kVafGrid);

    double base_tail = ll_other_shared + ll_disc_shared + cov_shared_sum;

    double ll_null = ll_y_null + base_tail;
    double ll_som = ll_y_som + base_tail;
    double ll_ghet = ll_y_ghet + base_tail;
    double ll_ghom = ll_y_ghom + base_tail;

    double ll_art_of1 = ll_y_art_ss + base_tail + (cov_orient_f1 - cov_orient_shared);
    double ll_art_of2 = ll_y_art_ss + base_tail + (cov_orient_f2 - cov_orient_shared);
    double ll_art_sf = ll_y_art_ss + base_tail + (cov_strand_fwd - cov_strand_shared);
    double ll_art_sr = ll_y_art_ss + base_tail + (cov_strand_rev - cov_strand_shared);
    double ll_art_end = ll_y_art_all + base_tail + (cov_end_art - cov_end_shared);
    double ll_art_clip = ll_y_art_all + base_tail + (cov_clip_art - cov_clip_shared);
    double ll_art_bq = ll_y_art_all + base_tail + (cov_bq_art - cov_bq_shared);
    double ll_art_mq = ll_y_art_all + base_tail + (cov_mq_art - cov_mq_shared);
    double ll_art_nm = ll_y_art_all + base_tail + (cov_nm_art - cov_nm_shared);
    double ll_art_multi = ll_y_art_ss + base_tail + (ll_other_multi - ll_other_shared);
    double ll_art_shared = c.has_normal ? (ll_y_art_sh + base_tail) : kNegInf;
    double ll_art_ss_dmg = (c.t_n_dup_tot > 0)
        ? (ll_y_art_ss + base_tail + (ll_disc_art - ll_disc_shared))
        : kNegInf;

    // 4. Log priors (collapsed variational mixture over hypotheses)
    const double pi_s = c.is_indel ? ch.pi_som_indel : ch.pi_som;
    double lp_null = std::log(std::max(1e-6, 1.0 - pi_s - ch.pi_germ_het - ch.pi_germ_hom));
    double lp_som = std::log(std::max(1e-12, pi_s));
    double lp_ghet = std::log(std::max(1e-12, ch.pi_germ_het));
    double lp_ghom = std::log(std::max(1e-12, ch.pi_germ_hom));
    double lp_art = std::log(std::max(1e-12, ch.pi_art_base));
    double lp_or = std::log(std::max(1e-12, ch.pi_art_orient));
    double lp_str = std::log(std::max(1e-12, c.is_indel ? ch.pi_art_base : ch.pi_art_strand));
    double lp_end = std::log(std::max(1e-12, c.is_indel ? ch.pi_art_base : ch.pi_art_end));
    double lp_of1 = c.is_indel ? lp_art : std::max(ch.log_prior_orient_f1r2[si], lp_or);
    double lp_of2 = c.is_indel ? lp_art : std::max(ch.log_prior_orient_f2r1[si], lp_or);
    double lp_sh = std::log(std::max(1e-12, c.is_indel ? ch.pi_art_shared_indel : ch.pi_art_shared));
    double lp_ssd = std::log(std::max(1e-12, pi_s * 0.5));

    // When sample shows strong orientation damage on this substitution, boost single-strand damage prior too
    const double unnorm[16] = {
        lp_som + ll_som,
        lp_null + ll_null,
        lp_ghet + ll_ghet,
        lp_ghom + ll_ghom,
        lp_of1 + ll_art_of1,
        lp_of2 + ll_art_of2,
        lp_str + ll_art_sf,
        lp_str + ll_art_sr,
        lp_end + ll_art_end,
        lp_art + ll_art_clip,
        lp_art + ll_art_bq,
        lp_art + ll_art_mq,
        lp_art + ll_art_nm,
        lp_art + ll_art_multi,
        lp_sh + ll_art_shared,
        lp_ssd + ll_art_ss_dmg,
    };
    const FilterCode codes[16] = {
        FilterCode::PASS,
        FilterCode::LOW_EV,
        FilterCode::GERMLINE,
        FilterCode::GERMLINE,
        FilterCode::ARTIFACT_ORIENT,
        FilterCode::ARTIFACT_ORIENT,
        FilterCode::ARTIFACT_STRAND,
        FilterCode::ARTIFACT_STRAND,
        FilterCode::ARTIFACT_END,
        FilterCode::ARTIFACT_CLIP,
        FilterCode::ARTIFACT_BQ,
        FilterCode::ARTIFACT_MAPQ,
        FilterCode::ARTIFACT_MAPQ,
        FilterCode::ARTIFACT_MULTI,
        FilterCode::ARTIFACT_SHARED,
        FilterCode::ARTIFACT_DUP,
    };

    double logZ = logsumexp_arr(unnorm, 16);
    double log_non_som = logsumexp_arr(unnorm + 1, 15);
    double post = std::isfinite(logZ) ? std::exp(std::clamp(unnorm[0] - logZ, -700.0, 0.0)) : 0.0;

    int best_i = 0;
    double best_v = unnorm[0];
    for (int i = 1; i < 16; ++i) {
        if (unnorm[i] > best_v) {
            best_v = unnorm[i];
            best_i = i;
        }
    }
    if (best_i == 0 && post < 0.5) {
        // Somatic is MAP among 16 hypotheses, yet total non-somatic mass exceeds 0.5 -> assign top non-somatic filter
        int bi2 = 1;
        for (int i = 2; i < 16; ++i) {
            if (unnorm[i] > unnorm[bi2]) bi2 = i;
        }
        best_i = bi2;
    }

    // Marginal non-somatic log-likelihood for log_bf = log P(D|som) - log P(D|not som)
    double lp_non_som = std::log1p(-std::clamp(pi_s, 1e-12, 0.999999));
    double ll_non_som = log_non_som - lp_non_som;

    out.ll_somatic = ll_som;
    out.ll_null = ll_null;
    out.ll_germ = std::max(ll_ghet, ll_ghom);
    double max_art = ll_art_of1;
    for (double v : {ll_art_of2, ll_art_sf, ll_art_sr, ll_art_end, ll_art_clip,
                     ll_art_bq, ll_art_mq, ll_art_nm, ll_art_multi, ll_art_shared, ll_art_ss_dmg}) {
        if (v > max_art) max_art = v;
    }
    out.ll_art = max_art;
    out.log_bf = std::isfinite(ll_som - ll_non_som) ? std::clamp(ll_som - ll_non_som, -1e6, 1e6) : -1e6;
    out.post = post;
    if (std::isfinite(logZ)) {
        out.post_orient = static_cast<float>(std::exp(std::clamp(logsumexp2(unnorm[4], unnorm[5]) - logZ, -700.0, 0.0)));
        out.post_strand = static_cast<float>(std::exp(std::clamp(logsumexp2(unnorm[6], unnorm[7]) - logZ, -700.0, 0.0)));
        out.post_end = static_cast<float>(std::exp(std::clamp(unnorm[8] - logZ, -700.0, 0.0)));
        out.post_shared = static_cast<float>(std::exp(std::clamp(unnorm[14] - logZ, -700.0, 0.0)));
    }
    out.filter = (post >= 0.5) ? FilterCode::PASS : codes[best_i];
    return out;
}

}  // namespace solvus
