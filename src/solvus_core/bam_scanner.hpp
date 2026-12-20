#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "solvus_core/math_utils.hpp"
#include "solvus_core/models.hpp"
#include "solvus_core/haplotype_realign.hpp"

#ifdef SOLVUS_HAVE_HTSLIB
#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/sam.h>
#endif

namespace solvus {

inline constexpr int kMaxSamMapq = 254;                // SAMv1 specification maximum valid MAPQ (255 denotes missing).
inline constexpr int kMaxPhredScore = 60;              // Standard Phred-scaled quality cap for collapsed/averaged calls.
inline constexpr int kMinMidMapq = 15;                 // Lower boundary of mid-MAPQ covariate bin in bin_mq (0..14 low, 15..34 mid).
inline constexpr int kDiscordantMapqCap = kMinMidMapq - 1; // Derived cap (14) keeping discordant pairs strictly in the low-MAPQ bin.
inline constexpr int kSuboptMapqSlope = 2;             // Empirical conservative MAPQ slope per (AS - XS) point (Karlin-Altschul 10*log10(e)*lambda = 6.01 for (+1, -4)).
inline constexpr int kMinNormalSnvBq = 10;             // Canonical Phred Q10 floor (P_err <= 0.1) for normal SNV pileup counting.
inline constexpr int kMaxCalChunks = 16;               // Maximum evenly spaced centered chunks sampled for channel calibration.
inline constexpr uint64_t kMinCalChunkSites = 1000;    // Minimum interior normal sites in a chunk for per-chunk robust RT-BB pooling.
inline constexpr double kRtbbPriorKappa = 2500.0;      // Weakly informative log-normal hyperprior median for kappa_sub (HARMLESS_FLAT).
inline constexpr double kRtbbPriorSigma = 1.5;         // Weakly informative log-normal hyperprior log-SD for kappa_sub (HARMLESS_FLAT).
inline constexpr double kMinKappaSub = 200.0;          // Lower bound on fitted tumor-channel Beta-Binomial concentration kappa_sub.
inline constexpr double kMaxKappaSub = 25000.0;        // Upper bound on fitted tumor-channel Beta-Binomial concentration kappa_sub.
inline constexpr double kMinKappaN = 200.0;            // Lower bound on fitted normal-channel Beta-Binomial concentration kappa_n.
inline constexpr double kMaxKappaN = 15000.0;          // Upper bound on fitted normal-channel Beta-Binomial concentration kappa_n (0.6 * kMaxKappaSub).
inline constexpr double kRtbbChunkDf = 4.0;            // Student-t degrees of freedom for normal-chunk deviance IRLS (matches ploidy_hmm df = 4).

struct Interval {
    std::string chrom;
    int64_t start0 = 0;
    int64_t end0 = 0;
    int32_t seg_id = 0;
};

struct CandidateCall {
    std::string chrom;
    int64_t pos0 = 0;
    int32_t seg_id = 0;
    std::string ref;
    std::string alt;
    LocusCounts counts;
    LocusScore score;
};

struct HetSnpObs {
    int32_t seg_id = 0;
    int64_t pos0 = 0;
    int32_t t_dp = 0;
    int32_t t_alt = 0;
    int32_t n_dp = 0;
    int32_t n_alt = 0;
};

struct DepthBin {
    int32_t seg_id = 0;
    std::string chrom;
    int64_t start0 = 0;
    int64_t end0 = 0;
    uint32_t t_reads = 0;
    uint32_t n_reads = 0;
    uint32_t gc_bases = 0;
    uint32_t acgt_bases = 0;
};

struct ScanResult {
    ChannelModel channel;
    std::vector<CandidateCall> candidates;
    std::vector<HetSnpObs> het_snps;
    std::vector<DepthBin> depth_bins;
    int64_t total_bp = 0;
    int64_t callable_bp = 0;
    bool converged = true;
    int n_iter = 0;
    std::vector<std::string> warnings;
};


// Exact 2-component (Right-Truncated Beta-Binomial + pi_g * Bin(n, 0.5)) MAP over k in {0, 1, 2, 3},
// with weakly informative log-normal hyperprior centered at (mu0, kap0) and zero tail trimming.
// Returns (mu_map, kappa_map).
template <int NBins>
inline std::pair<double, double> fit_rtbb_map(
    const std::array<std::array<uint64_t, 4>, NBins>& hist,
    const std::array<uint64_t, NBins>& dpsum,
    const std::array<uint64_t, NBins>& sites,
    double pi_g,
    double mu0,
    double kap0,
    double mu_lo,
    double mu_hi,
    double kap_lo,
    double kap_hi,
    double sig_k,
    double sig_m
) noexcept {
    uint64_t tot_sites = 0;
    for (int bi = 0; bi < NBins; ++bi) tot_sites += sites[bi];
    if (tot_sites == 0) return {mu0, kap0};
    const double pg = clamp_prob(pi_g, 1e-12);
    const double log_1mp = std::log1p(-pg);
    const double log_pg = std::log(pg);
    const double lkap0 = std::log(kap0);
    const double lmu0 = std::log(mu0);
    const double lmu_lo = std::log(mu_lo);
    const double lmu_hi = std::log(mu_hi);
    const double lkap_lo = std::log(kap_lo);
    const double lkap_hi = std::log(kap_hi);
    int bin_n[NBins]{};
    double bin_lg[NBins][4]{};
    for (int bi = 0; bi < NBins; ++bi) {
        if (sites[bi] == 0) continue;
        int n = static_cast<int>(std::llround(static_cast<double>(dpsum[bi]) / static_cast<double>(sites[bi])));
        bin_n[bi] = n;
        for (int k = 0; k < 4; ++k) bin_lg[bi][k] = log_pg + log_binom_pmf(k, n, 0.5);
    }
    auto eval_ll = [&](double lmu, double lkap) noexcept -> double {
        const double mu = std::exp(lmu);
        const double kap = std::exp(lkap);
        const double a = kap * mu;
        const double b = kap * (1.0 - mu);
        const double z_k = (lkap - lkap0) / sig_k;
        const double z_m = (lmu - lmu0) / sig_m;
        double ll = -0.5 * z_k * z_k - 0.5 * z_m * z_m;
        for (int bi = 0; bi < NBins; ++bi) {
            if (sites[bi] == 0) continue;
            const int n = bin_n[bi];
            double lp[4];
            for (int k = 0; k < 4; ++k) {
                lp[k] = logsumexp2(log_1mp + log_betabinom(k, n, a, b), bin_lg[bi][k]);
            }
            const double lz = logsumexp_arr(lp, 4);
            for (int k = 0; k < 4; ++k) {
                if (hist[bi][k] > 0) ll += static_cast<double>(hist[bi][k]) * (lp[k] - lz);
            }
        }
        return ll;
    };
    double best_ll = kNegInf, best_lmu = lmu0, best_lkap = lkap0;
    for (int im = 0; im <= 36; ++im) {
        const double lmu = lmu_lo + static_cast<double>(im) * ((lmu_hi - lmu_lo) / 36.0);
        for (int ik = 0; ik <= 32; ++ik) {
            const double lkap = lkap_lo + static_cast<double>(ik) * ((lkap_hi - lkap_lo) / 32.0);
            const double v = eval_ll(lmu, lkap);
            if (v > best_ll) { best_ll = v; best_lmu = lmu; best_lkap = lkap; }
        }
    }
    double sm = 0.20, sk = 0.20;
    for (int r = 0; r < 6; ++r) {
        for (int dm = -1; dm <= 1; ++dm) {
            for (int dk = -1; dk <= 1; ++dk) {
                if (dm == 0 && dk == 0) continue;
                const double cm = std::clamp(best_lmu + dm * sm, lmu_lo, lmu_hi);
                const double ck = std::clamp(best_lkap + dk * sk, lkap_lo, lkap_hi);
                const double v = eval_ll(cm, ck);
                if (v > best_ll) { best_ll = v; best_lmu = cm; best_lkap = ck; }
            }
        }
        sm *= 0.5;
        sk *= 0.5;
    }
    return {std::exp(best_lmu), std::exp(best_lkap)};
}

// Exact 3-component (Right-Truncated Beta-Binomial + pi_g * Bin(n, 0.5) + pi_sh * BB(n, 0.8, 3.0)) MAP
// over k in {0..5}, separating background locus-error overdispersion from shared/hotspot loci (H_art_shared)
// and germline heterozygotes without tail trimming. Returns (mu_map, kappa_map, pi_sh_map).
struct Rtbb3Fit {
    double mu = 1e-5;
    double kappa = 100.0;
    double pi_sh = 1e-5;
};

template <int NBins>
inline Rtbb3Fit fit_rtbb3_map(
    const std::array<std::array<uint64_t, 6>, NBins>& hist,
    const std::array<uint64_t, NBins>& dpsum,
    const std::array<uint64_t, NBins>& sites,
    double pi_g,
    double mu0,
    double kap0,
    double mu_lo,
    double mu_hi,
    double kap_lo,
    double kap_hi,
    double sig_k,
    double sig_m
) noexcept {
    constexpr int K = 6;
    uint64_t tot_sites = 0;
    for (int bi = 0; bi < NBins; ++bi) tot_sites += sites[bi];
    if (tot_sites == 0) return {mu0, kap0, 1e-5};
    const double pg = clamp_prob(pi_g, 1e-12);
    const double lpg = std::log(pg);
    const double lkap0 = std::log(kap0);
    const double lmu0 = std::log(mu0);
    const double lmu_lo = std::log(mu_lo);
    const double lmu_hi = std::log(mu_hi);
    const double lkap_lo = std::log(kap_lo);
    const double lkap_hi = std::log(kap_hi);
    const double lps_lo = std::log(1e-7);
    const double lps_hi = std::log(0.05);
    const double lps0 = std::log(1e-5);
    int active[NBins]{};
    int bin_n[NBins]{};
    int n_act = 0;
    double bin_lg[NBins][K]{};
    double bin_lsh[NBins][K]{};
    for (int bi = 0; bi < NBins; ++bi) {
        if (sites[bi] == 0) continue;
        int n = static_cast<int>(std::llround(static_cast<double>(dpsum[bi]) / static_cast<double>(sites[bi])));
        active[n_act] = bi;
        bin_n[n_act] = n;
        for (int k = 0; k < K; ++k) {
            bin_lg[n_act][k] = lpg + log_binom_pmf(k, n, 0.5);
            bin_lsh[n_act][k] = log_betabinom(k, n, 0.8, 3.0);
        }
        ++n_act;
    }
    double lbb_cache[NBins][K]{};
    auto fill_lbb = [&](double lmu, double lkap) noexcept {
        const double mu = std::exp(lmu);
        const double kap = std::exp(lkap);
        const double a = kap * mu;
        const double b = kap * (1.0 - mu);
        for (int ai = 0; ai < n_act; ++ai) {
            for (int k = 0; k < K; ++k) {
                lbb_cache[ai][k] = log_betabinom(k, bin_n[ai], a, b);
            }
        }
    };
    auto eval_cached = [&](double lmu, double lkap, double lps) noexcept -> double {
        const double ps = std::exp(lps);
        const double lp0 = std::log(std::max(1e-9, 1.0 - pg - ps));
        const double z_k = (lkap - lkap0) / sig_k;
        const double z_m = (lmu - lmu0) / sig_m;
        const double z_p = (lps - lps0) / 3.0;
        double ll = -0.5 * z_k * z_k - 0.5 * z_m * z_m - 0.5 * z_p * z_p;
        for (int ai = 0; ai < n_act; ++ai) {
            const int bi = active[ai];
            double lp[K];
            for (int k = 0; k < K; ++k) {
                lp[k] = logsumexp2(logsumexp2(lp0 + lbb_cache[ai][k], bin_lg[ai][k]), lps + bin_lsh[ai][k]);
            }
            const double lz = logsumexp_arr(lp, K);
            for (int k = 0; k < K; ++k) {
                if (hist[bi][k] > 0) ll += static_cast<double>(hist[bi][k]) * (lp[k] - lz);
            }
        }
        return ll;
    };
    double best_ll = kNegInf, best_lmu = lmu0, best_lkap = lkap0, best_lps = lps0;
    for (int im = 0; im <= 18; ++im) {
        const double lmu = lmu_lo + static_cast<double>(im) * ((lmu_hi - lmu_lo) / 18.0);
        for (int ik = 0; ik <= 18; ++ik) {
            const double lkap = lkap_lo + static_cast<double>(ik) * ((lkap_hi - lkap_lo) / 18.0);
            fill_lbb(lmu, lkap);
            for (int ip = 0; ip <= 10; ++ip) {
                const double lps = lps_lo + static_cast<double>(ip) * ((lps_hi - lps_lo) / 10.0);
                const double v = eval_cached(lmu, lkap, lps);
                if (v > best_ll) { best_ll = v; best_lmu = lmu; best_lkap = lkap; best_lps = lps; }
            }
        }
    }
    double sm = 0.30, sk = 0.30, sp = 0.40;
    for (int r = 0; r < 5; ++r) {
        for (int dm = -1; dm <= 1; ++dm) {
            for (int dk = -1; dk <= 1; ++dk) {
                const double cm = std::clamp(best_lmu + dm * sm, lmu_lo, lmu_hi);
                const double ck = std::clamp(best_lkap + dk * sk, lkap_lo, lkap_hi);
                fill_lbb(cm, ck);
                for (int dp = -1; dp <= 1; ++dp) {
                    if (dm == 0 && dk == 0 && dp == 0) continue;
                    const double cp = std::clamp(best_lps + dp * sp, lps_lo, lps_hi);
                    const double v = eval_cached(cm, ck, cp);
                    if (v > best_ll) { best_ll = v; best_lmu = cm; best_lkap = ck; best_lps = cp; }
                }
            }
        }
        sm *= 0.5; sk *= 0.5; sp *= 0.5;
    }
    return {std::exp(best_lmu), std::exp(best_lkap), std::exp(best_lps)};
}

#ifdef SOLVUS_HAVE_HTSLIB

inline int safe_sam_itr_next(samFile* fp, hts_itr_t* itr, bam1_t* b) {
    int r = sam_itr_next(fp, itr, b);
    if (r < -1) throw std::runtime_error("Corrupt or truncated BAM record");
    return r;
}

struct SamFileCloser {
    void operator()(samFile* f) const noexcept { if (f) sam_close(f); }
};
struct SamHdrCloser {
    void operator()(sam_hdr_t* h) const noexcept { if (h) sam_hdr_destroy(h); }
};
struct HtsIdxCloser {
    void operator()(hts_idx_t* x) const noexcept { if (x) hts_idx_destroy(x); }
};
struct HtsItrCloser {
    void operator()(hts_itr_t* x) const noexcept { if (x) hts_itr_destroy(x); }
};
struct FaiCloser {
    void operator()(faidx_t* f) const noexcept { if (f) fai_destroy(f); }
};
struct Bam1Closer {
    void operator()(bam1_t* b) const noexcept { if (b) bam_destroy1(b); }
};

using SamFilePtr = std::unique_ptr<samFile, SamFileCloser>;
using SamHdrPtr = std::unique_ptr<sam_hdr_t, SamHdrCloser>;
using HtsIdxPtr = std::unique_ptr<hts_idx_t, HtsIdxCloser>;
using HtsItrPtr = std::unique_ptr<hts_itr_t, HtsItrCloser>;
using FaiPtr = std::unique_ptr<faidx_t, FaiCloser>;
using Bam1Ptr = std::unique_ptr<bam1_t, Bam1Closer>;

inline int seq4_to_idx(uint8_t code) noexcept {
    // htslib 4-bit encoding: =:0, A:1, C:2, G:4, T:8
    switch (code) {
        case 1: return 0;
        case 2: return 1;
        case 4: return 2;
        case 8: return 3;
        default: return -1;
    }
}

inline bool bam_has_qual(const uint8_t* qual, int32_t qlen) noexcept {
    return qlen > 0 && qual != nullptr && qual[0] != 0xff;
}

inline uint8_t bam_bq_at(const uint8_t* qual, int32_t idx, int32_t qlen, bool has_qual) noexcept {
    if (!has_qual || idx < 0 || idx >= qlen) return 0;
    uint8_t q = qual[idx];
    return (q == 0xff) ? 0 : q;
}

inline void parse_umi_tag(const bam1_t* b, bool& has_mi, Hash128& prefix_h, uint8_t& mi_strand) noexcept {
    has_mi = false;
    mi_strand = 0;
    const uint8_t* aux = bam_aux_get(b, "MI");
    if (!aux || (*aux != 'Z' && *aux != 'H')) {
        aux = bam_aux_get(b, "RX");
    }
    if (!aux || (*aux != 'Z' && *aux != 'H')) return;
    const char* s = bam_aux2Z(aux);
    if (!s || !s[0]) return;
    size_t len = std::strlen(s);
    if (len >= 2 && s[len - 2] == '/' && (s[len - 1] == 'A' || s[len - 1] == 'B')) {
        mi_strand = (s[len - 1] == 'A') ? 1 : 2;
        len -= 2;
    }
    if (len == 0) return;
    has_mi = true;
    prefix_h = hash_bytes_128(s, len);
}

inline bool is_f1r2_read(uint16_t flag) noexcept {
    bool is_rev = (flag & BAM_FREVERSE) != 0;
    if (!(flag & BAM_FPAIRED)) return !is_rev;
    bool is_r1 = (flag & BAM_FREAD1) != 0;
    bool is_r2 = (flag & BAM_FREAD2) != 0;
    return (is_r1 && !is_rev) || (is_r2 && is_rev);
}

inline uint8_t bin_end(int d) noexcept {
    if (d <= 3) return 0;
    if (d <= 11) return 1;
    return 2;
}

inline int effective_mapq(const bam1_t* b) noexcept {
    int mq = static_cast<int>(b->core.qual);
    const uint8_t* as_tag = bam_aux_get(b, "AS");
    const uint8_t* xs_tag = bam_aux_get(b, "XS");
    if (as_tag && xs_tag) {
        int64_t gap = bam_aux2i(as_tag) - bam_aux2i(xs_tag);
        int64_t sub_mq64 = std::max<int64_t>(0, gap) * static_cast<int64_t>(kSuboptMapqSlope);
        int sub_mq = static_cast<int>(std::min<int64_t>(sub_mq64, kMaxSamMapq));
        if (sub_mq < mq) mq = sub_mq;
    }
    // Downweight structurally discordant/chimeric paired-end reads (unmapped mate, inter-chromosomal,
    // same-strand inversion/fold-back, or >2 kb insert) so they enter ARTIFACT_MAPQ / low-Q smoothly.
    uint16_t fl = b->core.flag;
    if ((fl & BAM_FPAIRED) && !(fl & BAM_FPROPER_PAIR)) {
        bool mate_unmapped = (fl & BAM_FMUNMAP) != 0;
        bool diff_chr = (b->core.mtid != b->core.tid);
        bool same_strand = (((fl & BAM_FREVERSE) != 0) == ((fl & BAM_FMREVERSE) != 0));
        bool huge_ins = (std::abs(static_cast<int64_t>(b->core.isize)) > 2000);
        if (mate_unmapped || diff_chr || same_strand || huge_ins) {
            mq = std::min(mq, kDiscordantMapqCap);
        }
    }
    return std::clamp(mq, 0, kMaxSamMapq);
}

inline int normal_raw_mapq(const bam1_t* b) noexcept {
    // METHOD.md section 1: matched-normal reads use raw MAPQ without AS==XS paralog downweighting.
    return std::clamp(static_cast<int>(b->core.qual), 0, kMaxSamMapq);
}

// MAPQ with AS-XS suboptimal gap adjustment, omitting the discordant-mate cap (used only for verified
// split-read SA alignments and discordant-pair evidence supporting structural deletions > kMaxIndelLen).
inline int effective_mapq_split(const bam1_t* b) noexcept {
    int mq = static_cast<int>(b->core.qual);
    const uint8_t* as_tag = bam_aux_get(b, "AS");
    const uint8_t* xs_tag = bam_aux_get(b, "XS");
    if (as_tag && xs_tag) {
        int64_t gap = bam_aux2i(as_tag) - bam_aux2i(xs_tag);
        int64_t sub_mq64 = std::max<int64_t>(0, gap) * static_cast<int64_t>(kSuboptMapqSlope);
        int sub_mq = static_cast<int>(std::min<int64_t>(sub_mq64, kMaxSamMapq));
        if (sub_mq < mq) mq = sub_mq;
    }
    return std::clamp(mq, 0, kMaxSamMapq);
}

inline bool parse_sa_cigar_bounds(const char* p, int len, int& ref_len, int& q_start, int& q_end, int& aln_len) noexcept {
    ref_len = 0; aln_len = 0;
    int lead = 0, trail = 0, q_tot = 0;
    bool seen_aln = false;
    int i = 0;
    while (i < len) {
        int num = 0;
        if (p[i] < '0' || p[i] > '9') return false;
        while (i < len && p[i] >= '0' && p[i] <= '9') {
            if (num > 1000000) return false;
            num = num * 10 + (p[i] - '0');
            ++i;
        }
        if (i >= len || num <= 0) return false;
        char op = p[i++];
        if (op == 'S' || op == 'H') {
            q_tot += num;
            if (!seen_aln) lead += num;
            else trail += num;
        } else if (op == 'M' || op == '=' || op == 'X') {
            seen_aln = true; trail = 0;
            ref_len += num; q_tot += num; aln_len += num;
        } else if (op == 'I') {
            seen_aln = true; trail = 0;
            q_tot += num;
        } else if (op == 'D' || op == 'N') {
            seen_aln = true; trail = 0;
            ref_len += num;
        } else if (op != 'P') {
            return false;
        }
    }
    q_start = lead;
    q_end = q_tot - trail;
    return seen_aln && ref_len > 0 && q_end > q_start;
}

struct SvSaHit {
    int64_t anc = 0;
    int dlen = 0;
    int sa_mq = 0;
    int sa_nm = 0;
    int sa_aln = 0;
    int q_split = 0;
    int p_aln = 0;
};

// Extract pure same-chrom, same-strand structural deletion hits (kMaxIndelLen < dlen <= kMaxSvDelLen)
// from a soft-clipped primary read's SA:Z supplementary-alignment tag.
inline void extract_sa_del_hits(
    const bam1_t* b,
    const char* target_chrom,
    size_t target_chrom_len,
    std::vector<SvSaHit>& out
) {
    out.clear();
    const uint8_t* sa_tag = bam_aux_get(b, "SA");
    if (!sa_tag) return;
    const char* sa = bam_aux2Z(sa_tag);
    if (!sa || !*sa) return;
    const uint32_t* cig = bam_get_cigar(b);
    uint32_t nc = b->core.n_cigar;
    if (nc == 0) return;
    int p_rlen = 0, p_aln = 0, p_lead = 0, p_trail = 0, p_qtot = 0, p_lead_s = 0, p_trail_s = 0;
    bool seen_aln = false;
    for (uint32_t ci = 0; ci < nc; ++ci) {
        int op = bam_cigar_op(cig[ci]);
        int ln = bam_cigar_oplen(cig[ci]);
        if (op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP) {
            p_qtot += ln;
            if (!seen_aln) { p_lead += ln; if (op == BAM_CSOFT_CLIP) p_lead_s = ln; }
            else { p_trail += ln; if (op == BAM_CSOFT_CLIP) p_trail_s = ln; }
        } else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
            seen_aln = true; p_trail = 0; p_trail_s = 0;
            p_rlen += ln; p_qtot += ln; p_aln += ln;
        } else if (op == BAM_CINS) {
            seen_aln = true; p_trail = 0; p_trail_s = 0;
            p_qtot += ln;
        } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
            seen_aln = true; p_trail = 0; p_trail_s = 0;
            p_rlen += ln;
        }
    }
    if (!seen_aln || (p_lead_s < kMinClipLen && p_trail_s < kMinClipLen)) return;
    const int p_qs = p_lead;
    const int p_qe = p_qtot - p_trail;
    const int64_t p_rs = b->core.pos;
    const int64_t p_re = p_rs + p_rlen;
    const char p_strand = (b->core.flag & BAM_FREVERSE) ? '-' : '+';

    const char* cur = sa;
    while (*cur) {
        const char* semi = std::strchr(cur, ';');
        const char* end = semi ? semi : (cur + std::strlen(cur));
        const char* c1 = static_cast<const char*>(std::memchr(cur, ',', static_cast<size_t>(end - cur)));
        if (c1 && static_cast<size_t>(c1 - cur) == target_chrom_len
            && std::memcmp(cur, target_chrom, target_chrom_len) == 0) {
            const char* c2 = static_cast<const char*>(std::memchr(c1 + 1, ',', static_cast<size_t>(end - (c1 + 1))));
            const char* c3 = c2 ? static_cast<const char*>(std::memchr(c2 + 1, ',', static_cast<size_t>(end - (c2 + 1)))) : nullptr;
            const char* c4 = c3 ? static_cast<const char*>(std::memchr(c3 + 1, ',', static_cast<size_t>(end - (c3 + 1)))) : nullptr;
            const char* c5 = c4 ? static_cast<const char*>(std::memchr(c4 + 1, ',', static_cast<size_t>(end - (c4 + 1)))) : nullptr;
            if (c2 && c3 && c4 && c5 && (c3 - (c2 + 1)) == 1 && *(c2 + 1) == p_strand) {
                char* ep = nullptr;
                int64_t s_pos1 = std::strtoll(c1 + 1, &ep, 10);
                if (ep == c2 && s_pos1 >= 1) {
                    int s_rlen = 0, s_qs = 0, s_qe = 0, s_aln = 0;
                    if (parse_sa_cigar_bounds(c3 + 1, static_cast<int>(c4 - (c3 + 1)), s_rlen, s_qs, s_qe, s_aln)) {
                        int s_mq = std::clamp(static_cast<int>(std::strtol(c4 + 1, nullptr, 10)), 0, 254);
                        int s_nm = std::max(0, static_cast<int>(std::strtol(c5 + 1, nullptr, 10)));
                        int64_t s_rs = s_pos1 - 1;
                        int64_t s_re = s_rs + s_rlen;
                        int64_t l_re = 0, r_rs = 0;
                        int l_qs = 0, l_qe = 0, r_qs = 0, r_qe = 0, q_sp = 0;
                        bool ok_ord = false;
                        if (p_qs < s_qs && p_qe < s_qe && p_trail_s >= kMinClipLen) {
                            l_re = p_re; l_qs = p_qs; l_qe = p_qe;
                            r_rs = s_rs; r_qs = s_qs; r_qe = s_qe;
                            q_sp = std::max(0, b->core.l_qseq - p_trail_s - 1);
                            ok_ord = true;
                        } else if (s_qs < p_qs && s_qe < p_qe && p_lead_s >= kMinClipLen) {
                            l_re = s_re; l_qs = s_qs; l_qe = s_qe;
                            r_rs = p_rs; r_qs = p_qs; r_qe = p_qe;
                            q_sp = p_lead_s;
                            ok_ord = true;
                        }
                        if (ok_ord && l_qe <= r_qe - kMinSvQueryUnique && r_qs >= l_qs + kMinSvQueryUnique) {
                            int q_ov = l_qe - r_qs;
                            if (q_ov >= 0) {
                                int64_t dlen = r_rs - l_re + q_ov;
                                if (dlen > kMaxIndelLen && dlen <= kMaxSvDelLen && l_re >= 1) {
                                    out.push_back({l_re - 1, static_cast<int>(dlen), s_mq, s_nm, s_aln, q_sp, p_aln});
                                }
                            }
                        }
                    }
                }
            }
        }
        if (!semi) break;
        cur = semi + 1;
    }
}

inline uint8_t bin_clip(int d, bool has_any_clip) noexcept {
    if (d <= 8) return 0;
    if (has_any_clip) return 1;
    return 2;
}
inline uint8_t bin_bq(int q) noexcept {
    if (q < 15) return 0;
    if (q < 25) return 1;
    return 2;
}
inline uint8_t bin_mq(int m) noexcept {
    if (m < kMinMidMapq) return 0;
    if (m < 35) return 1;
    return 2;
}
inline uint8_t bin_nm(int excess_nm, int aligned_len) noexcept {
    if (excess_nm >= 6 || (aligned_len >= 50 && excess_nm * 18 >= aligned_len)) return 0;
    if (excess_nm >= 4) return 1;
    return 2;
}

inline std::vector<std::pair<std::string, int64_t>> validate_and_list_contigs(
    const std::string& tumor_bam,
    const std::string& normal_bam,
    const std::string& ref_fasta
) {
    // Validate FASTA + index
    FaiPtr fai(fai_load_format(ref_fasta.c_str(), FAI_FASTA));
    if (!fai) {
        throw std::runtime_error("Failed to open reference FASTA or index: " + ref_fasta);
    }
    SamFilePtr tf(sam_open(tumor_bam.c_str(), "r"));
    if (!tf) throw std::runtime_error("Failed to open tumor BAM: " + tumor_bam);
    SamHdrPtr th(sam_hdr_read(tf.get()));
    if (!th || th->n_targets <= 0) throw std::runtime_error("Corrupt or empty tumor BAM header: " + tumor_bam);
    HtsIdxPtr ti(sam_index_load(tf.get(), tumor_bam.c_str()));
    if (!ti) throw std::runtime_error("Missing BAM index for tumor BAM: " + tumor_bam);

    if (!normal_bam.empty()) {
        SamFilePtr nf(sam_open(normal_bam.c_str(), "r"));
        if (!nf) throw std::runtime_error("Failed to open normal BAM: " + normal_bam);
        SamHdrPtr nh(sam_hdr_read(nf.get()));
        if (!nh || nh->n_targets <= 0) throw std::runtime_error("Corrupt or empty normal BAM header: " + normal_bam);
        HtsIdxPtr ni(sam_index_load(nf.get(), normal_bam.c_str()));
        if (!ni) throw std::runtime_error("Missing BAM index for normal BAM: " + normal_bam);
    }

    std::vector<std::pair<std::string, int64_t>> out;
    out.reserve(th->n_targets);
    for (int i = 0; i < th->n_targets; ++i) {
        const char* nm = sam_hdr_tid2name(th.get(), i);
        int64_t ln = static_cast<int64_t>(sam_hdr_tid2len(th.get(), i));
        if (nm && ln > 0) out.emplace_back(nm, ln);
    }
    return out;
}

inline std::string fetch_ref_upper(faidx_t* fai, const std::string& chrom, int64_t s0, int64_t e0) {
    if (e0 <= s0) return {};
    hts_pos_t len = 0;
    char* raw = faidx_fetch_seq64(fai, chrom.c_str(), static_cast<hts_pos_t>(s0), static_cast<hts_pos_t>(e0 - 1), &len);
    if (!raw || len <= 0) {
        if (raw) std::free(raw);
        return std::string(static_cast<size_t>(e0 - s0), 'N');
    }
    std::string out(static_cast<size_t>(e0 - s0), 'N');
    int64_t cp = std::min<int64_t>(len, e0 - s0);
    for (int64_t i = 0; i < cp; ++i) {
        char c = raw[i];
        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
        out[static_cast<size_t>(i)] = c;
    }
    std::free(raw);
    return out;
}

inline int homopolymer_len(const std::string& ref, int64_t idx) noexcept {
    int64_t n = static_cast<int64_t>(ref.size());
    if (idx < 0 || idx >= n) return 1;
    auto run_at = [&](int64_t p) -> int {
        if (p < 0 || p >= n) return 1;
        char c = ref[static_cast<size_t>(p)];
        if (base_to_idx(c) < 0) return 1;
        int r = 1;
        for (int64_t j = p + 1; j < n && ref[static_cast<size_t>(j)] == c && r < 30; ++j) ++r;
        for (int64_t j = p - 1; j >= 0 && ref[static_cast<size_t>(j)] == c && r < 30; --j) ++r;
        return r;
    };
    return std::max({run_at(idx - 1), run_at(idx), run_at(idx + 1)});
}

// Unified tandem-repeat bin covering motif periods 1..6 (0=unique, 1=mild, 2=moderate, 3=long STR/homopolymer).
inline int tandem_repeat_bin(const std::string& ref, int64_t idx, int right_pad = 1) noexcept {
    int64_t n = static_cast<int64_t>(ref.size());
    int hp = homopolymer_len(ref, idx);
    if (hp < 12 && right_pad > 1) {
        for (int d = 2; d <= right_pad; ++d) {
            if (idx + d < n) hp = std::max(hp, homopolymer_len(ref, idx + d));
        }
    }
    if (hp >= 12) return 3;
    int max_span = 0;
    int64_t lo = std::max<int64_t>(0, idx - 1);
    int64_t hi = std::min<int64_t>(n - 1, idx + right_pad);
    for (int k = 2; k <= 6; ++k) {
        int64_t best_k = 0;
        for (int64_t seed = lo; seed <= hi; ++seed) {
            // Check both forward (left-edge/interior) and backward (right-edge) periodicity
            for (int dir = 0; dir < 2; ++dir) {
                int64_t a = (dir == 0) ? seed : (seed - k);
                int64_t b = a + k;
                if (a < 0 || b >= n || ref[static_cast<size_t>(a)] != ref[static_cast<size_t>(b)]) continue;
                int64_t l = a;
                while (l > 0 && a - l < 44 && ref[static_cast<size_t>(l - 1)] == ref[static_cast<size_t>(l - 1 + k)]) --l;
                int64_t r = b;
                while (r + 1 < n && r - b < 44 && ref[static_cast<size_t>(r + 1)] == ref[static_cast<size_t>(r + 1 - k)]) ++r;
                int64_t span = r - l + 1;
                if (span >= 3 * k && span > best_k) best_k = span;
            }
        }
        if (best_k > max_span) max_span = static_cast<int>(best_k);
    }
    if (hp >= 12 || max_span >= 18) return 3;
    if (hp >= 7 || max_span >= 12) return 2;
    if (hp >= 5 || max_span >= 8) return 1;
    return 0;
}

// Canonical left-alignment & parsimonious trimming (Tan-Abecasis-Kang 2015).
inline void normalize_indel(
    const std::string& ref_slice,
    int64_t slice_start0,
    int64_t& pos0,
    std::string& ref_a,
    std::string& alt_a
) {
    while (!ref_a.empty() && !alt_a.empty() && ref_a.back() == alt_a.back()) {
        ref_a.pop_back();
        alt_a.pop_back();
        if (ref_a.empty() || alt_a.empty()) {
            if (pos0 <= slice_start0) {
                char pad = (pos0 >= slice_start0 && pos0 < slice_start0 + static_cast<int64_t>(ref_slice.size()))
                    ? ref_slice[static_cast<size_t>(pos0 - slice_start0)] : 'N';
                ref_a.insert(ref_a.begin(), pad);
                alt_a.insert(alt_a.begin(), pad);
                break;
            }
            --pos0;
            char left = ref_slice[static_cast<size_t>(pos0 - slice_start0)];
            ref_a.insert(ref_a.begin(), left);
            alt_a.insert(alt_a.begin(), left);
        }
    }
    while (ref_a.size() > 1 && alt_a.size() > 1 && ref_a.front() == alt_a.front()) {
        ref_a.erase(ref_a.begin());
        alt_a.erase(alt_a.begin());
        ++pos0;
    }
}

struct CalStats {
    uint64_t n_reads = 0;
    uint64_t n_reads_seq = 0;
    uint64_t n_reads_no_qual = 0;
    uint64_t n_reads_mi = 0;
    uint64_t n_dup_pairs = 0;
    uint64_t n_ss_mols = 0;
    uint64_t t_cov_dpsum = 0;
    uint64_t t_call_sites = 0;

    std::array<uint64_t, 4> ref_f1r2{};
    std::array<uint64_t, 4> ref_f2r1{};
    std::array<uint64_t, 12> err_f1r2{};
    std::array<uint64_t, 12> err_f2r1{};
    // Empirical read-end (0:0..3, 1:4..11, 2:>=12) and interior q_eff-tier (0:20..29, 1:30..34, 2:35..39, 3:>=40) stats
    std::array<uint64_t, 3> ed_tot{};
    std::array<uint64_t, 3> ed_err{};
    std::array<uint64_t, 4> bq_tot{};
    std::array<uint64_t, 4> bq_err{};

    std::array<uint64_t, 4> n_ref_tot{};
    std::array<uint64_t, 12> n_err_tot{};
    // Log-spaced depth histogram bins over [25, 1000] for right-truncated Beta-Binomial fitting.
    static constexpr int kRtbbBins = 24;
    std::array<std::array<uint64_t, 4>, kRtbbBins> n_rtbb_hist{};
    std::array<uint64_t, kRtbbBins> n_rtbb_dpsum{};
    std::array<uint64_t, kRtbbBins> n_rtbb_sites{};
    // Normal-only RT-BB histograms for repeat-bin SNVs (bins 1..3) and indels (bins 0..3).
    std::array<std::array<std::array<uint64_t, 4>, kRtbbBins>, 3> n_rtbb_rsnv_hist{};
    std::array<std::array<uint64_t, kRtbbBins>, 3> n_rtbb_rsnv_dpsum{};
    std::array<std::array<uint64_t, kRtbbBins>, 3> n_rtbb_rsnv_sites{};
    static constexpr int kRtbbIndK = 6;
    std::array<std::array<std::array<uint64_t, kRtbbIndK>, kRtbbBins>, 4> n_rtbb_ins_hist{};
    std::array<std::array<std::array<uint64_t, kRtbbIndK>, kRtbbBins>, 4> n_rtbb_del_hist{};
    std::array<std::array<uint64_t, kRtbbBins>, 4> n_rtbb_ind_dpsum{};
    std::array<std::array<uint64_t, kRtbbBins>, 4> n_rtbb_ind_sites{};
    // 4-bp binned proper-pair fragment-length histogram covering [0, 2000) bp (normal preferred, else tumor).
    static constexpr int kIsizeBins = 500; // Covers [0, 2000) bp at 4-bp resolution (matches kMaxSvDelLen).
    static constexpr int kIsizeBinWidth = 4;
    std::array<uint32_t, kIsizeBins> t_isize_hist{};
    std::array<uint32_t, kIsizeBins> n_isize_hist{};

    std::array<uint64_t, 4> rep_snv_tot{};
    std::array<uint64_t, 4> rep_snv_err{};
    std::array<uint64_t, 4> hp_tot{};
    std::array<uint64_t, 4> hp_ins{};
    std::array<uint64_t, 4> hp_del{};
    std::array<uint64_t, 4> hp_ins_long{};
    std::array<uint64_t, 4> hp_del_long{};
    std::array<uint64_t, 4> n_hp_tot{};
    std::array<uint64_t, 4> n_hp_ins{};
    std::array<uint64_t, 4> n_hp_del{};

    // Read-level 7-channel mismatch feature histogram (6 binary bits: f1r2, end_near, clip_near, mq_low, bq_low, nm_high)
    std::array<uint64_t, 64> mm_feat_hist{};
    std::array<uint64_t, 64> ref_feat_hist{};

    uint64_t dup_site_pairs = 0;
    uint64_t dup_site_alt_bg = 0;
    uint64_t dup_site_disc = 0;

    uint64_t bg_ref_f1r2 = 0;
    uint64_t bg_ref_fwd = 0;
    uint64_t bg_ref_tot = 0;

    void add(const CalStats& o) {
        n_reads += o.n_reads;
        n_reads_seq += o.n_reads_seq;
        n_reads_no_qual += o.n_reads_no_qual;
        n_reads_mi += o.n_reads_mi;
        n_dup_pairs += o.n_dup_pairs;
        n_ss_mols += o.n_ss_mols;
        t_cov_dpsum += o.t_cov_dpsum;
        t_call_sites += o.t_call_sites;
        for (int i = 0; i < 4; ++i) {
            ref_f1r2[i] += o.ref_f1r2[i];
            ref_f2r1[i] += o.ref_f2r1[i];
            n_ref_tot[i] += o.n_ref_tot[i];
            bq_tot[i] += o.bq_tot[i];
            bq_err[i] += o.bq_err[i];
        }
        for (int i = 0; i < 3; ++i) {
            ed_tot[i] += o.ed_tot[i];
            ed_err[i] += o.ed_err[i];
        }
        for (int bi = 0; bi < kRtbbBins; ++bi) {
            n_rtbb_dpsum[bi] += o.n_rtbb_dpsum[bi];
            n_rtbb_sites[bi] += o.n_rtbb_sites[bi];
            for (int k = 0; k < 4; ++k) n_rtbb_hist[bi][k] += o.n_rtbb_hist[bi][k];
            for (int rb = 0; rb < 3; ++rb) {
                n_rtbb_rsnv_dpsum[rb][bi] += o.n_rtbb_rsnv_dpsum[rb][bi];
                n_rtbb_rsnv_sites[rb][bi] += o.n_rtbb_rsnv_sites[rb][bi];
                for (int k = 0; k < 4; ++k) n_rtbb_rsnv_hist[rb][bi][k] += o.n_rtbb_rsnv_hist[rb][bi][k];
            }
            for (int rb = 0; rb < 4; ++rb) {
                n_rtbb_ind_dpsum[rb][bi] += o.n_rtbb_ind_dpsum[rb][bi];
                n_rtbb_ind_sites[rb][bi] += o.n_rtbb_ind_sites[rb][bi];
                for (int k = 0; k < kRtbbIndK; ++k) {
                    n_rtbb_ins_hist[rb][bi][k] += o.n_rtbb_ins_hist[rb][bi][k];
                    n_rtbb_del_hist[rb][bi][k] += o.n_rtbb_del_hist[rb][bi][k];
                }
            }
        }
        for (int i = 0; i < kIsizeBins; ++i) {
            t_isize_hist[i] += o.t_isize_hist[i];
            n_isize_hist[i] += o.n_isize_hist[i];
        }
        for (int i = 0; i < 12; ++i) {
            err_f1r2[i] += o.err_f1r2[i];
            err_f2r1[i] += o.err_f2r1[i];
            n_err_tot[i] += o.n_err_tot[i];
        }
        for (int i = 0; i < 4; ++i) {
            rep_snv_tot[i] += o.rep_snv_tot[i];
            rep_snv_err[i] += o.rep_snv_err[i];
            hp_tot[i] += o.hp_tot[i];
            hp_ins[i] += o.hp_ins[i];
            hp_del[i] += o.hp_del[i];
            hp_ins_long[i] += o.hp_ins_long[i];
            hp_del_long[i] += o.hp_del_long[i];
            n_hp_tot[i] += o.n_hp_tot[i];
            n_hp_ins[i] += o.n_hp_ins[i];
            n_hp_del[i] += o.n_hp_del[i];
        }
        for (int i = 0; i < 64; ++i) {
            mm_feat_hist[i] += o.mm_feat_hist[i];
            ref_feat_hist[i] += o.ref_feat_hist[i];
        }
        dup_site_pairs += o.dup_site_pairs;
        dup_site_alt_bg += o.dup_site_alt_bg;
        dup_site_disc += o.dup_site_disc;
        bg_ref_f1r2 += o.bg_ref_f1r2;
        bg_ref_fwd += o.bg_ref_fwd;
        bg_ref_tot += o.bg_ref_tot;
    }
};

struct RawReadObs {
    Hash128 mol_h{};
    Hash128 qh{};
    int32_t allele = 0;   // SNV: 0..3 base idx; Indel: 0=ref, >=1 index into allele table
    uint8_t mi_strand = 0; // 0=none, 1=A, 2=B
    uint8_t has_mi = 0;
    uint8_t bq = 0;
    uint8_t mq = 0;
    uint8_t f1r2 = 0;
    uint8_t is_rev = 0;
    uint8_t end_b = 2;
    uint8_t clip_b = 2;
    uint8_t nm_b = 2;
    uint8_t is_r2 = 0;
    uint8_t no_qual = 0;
};

struct CollapsedObs {
    int32_t allele = 0;
    uint8_t bq = 0;
    uint8_t mq = 0;
    uint8_t f1r2 = 0;
    uint8_t is_rev = 0;
    uint8_t end_b = 2;
    uint8_t clip_b = 2;
    uint8_t nm_b = 2;
    uint8_t is_duplex = 0;
    uint8_t no_qual = 0;
};

struct LocusCollapsed {
    std::vector<CollapsedObs> obs;
    std::vector<int32_t> disc_alleles; // one entry per strand of each discordant pair
    int32_t n_dup_tot = 0;
};

inline void collapse_observations(std::vector<RawReadObs>& raw, int n_alleles, LocusCollapsed& out) {
    out.obs.clear();
    out.disc_alleles.clear();
    out.n_dup_tot = 0;
    if (raw.empty()) return;

    std::sort(raw.begin(), raw.end(), [](const RawReadObs& a, const RawReadObs& b) {
        if (a.has_mi != b.has_mi) return a.has_mi < b.has_mi;
        if (a.mol_h != b.mol_h) return a.mol_h < b.mol_h;
        if (a.mi_strand != b.mi_strand) return a.mi_strand < b.mi_strand;
        if (a.qh != b.qh) return a.qh < b.qh;
        if (a.is_r2 != b.is_r2) return a.is_r2 < b.is_r2;
        return a.allele < b.allele;
    });

    auto make_sscs = [&](size_t l, size_t r, CollapsedObs& res) -> bool {
        if (r - l == 1) {
            const auto& x = raw[l];
            res = {x.allele, x.bq, x.mq, x.f1r2, x.is_rev, x.end_b, x.clip_b, x.nm_b, 0, x.no_qual};
            return true;
        }
        // Small stack buffer for SNVs (n_alleles <= 4), vector fallback for indels
        double stack_w[16] = {0.0};
        std::vector<double> heap_w;
        double* w = stack_w;
        if (n_alleles > 16) {
            heap_w.assign(static_cast<size_t>(n_alleles), 0.0);
            w = heap_w.data();
        }
        double tot_w = 0.0;
        for (size_t i = l; i < r; ++i) {
            int al = raw[i].allele;
            if (al < 0 || al >= n_alleles) continue;
            double wi = std::max(1.0, static_cast<double>(raw[i].bq));
            w[al] += wi;
            tot_w += wi;
        }
        if (tot_w <= 0.0) return false;
        int best_a = 0;
        for (int a = 1; a < n_alleles; ++a) {
            if (w[a] > w[best_a]) best_a = a;
        }
        if (w[best_a] < 0.70 * tot_w) return false; // ambiguous family
        // Deterministic representative among supporting reads (highest BQ, then real BQ over QUAL='*', then lowest index)
        size_t rep = l;
        bool found_rep = false;
        uint8_t max_bq = 0, max_mq = 0, max_end = 0, max_clip = 0;
        uint8_t all_no_qual = 1;
        for (size_t i = l; i < r; ++i) {
            if (raw[i].allele != best_a) continue;
            if (!found_rep || raw[i].bq > max_bq || (raw[i].bq == max_bq && !raw[i].no_qual && raw[rep].no_qual)) {
                found_rep = true;
                max_bq = raw[i].bq;
                rep = i;
            }
            if (!raw[i].no_qual) all_no_qual = 0;
            if (raw[i].mq > max_mq) max_mq = raw[i].mq;
            if (raw[i].end_b > max_end) max_end = raw[i].end_b;
            if (raw[i].clip_b > max_clip) max_clip = raw[i].clip_b;
        }
        const auto& x = raw[rep];
        res = {best_a, std::min<uint8_t>(42, max_bq), max_mq, x.f1r2, x.is_rev, max_end, max_clip, x.nm_b, 0, all_no_qual};
        return true;
    };

    size_t i = 0;
    size_t n = raw.size();
    while (i < n) {
        size_t j = i + 1;
        while (j < n && raw[j].has_mi == raw[i].has_mi && raw[j].mol_h == raw[i].mol_h) ++j;
        if (!raw[i].has_mi) {
            // Overlapping mate pair collapse (same QNAME)
            if (j - i == 1) {
                const auto& x = raw[i];
                out.obs.push_back({x.allele, x.bq, x.mq, x.f1r2, x.is_rev, x.end_b, x.clip_b, x.nm_b, 0, x.no_qual});
            } else {
                // Usually 2 overlapping reads (R1 and R2)
                const auto& a = raw[i];
                const auto& b = raw[i + 1];
                if (j - i == 2 && a.allele != b.allele) {
                    int diff = static_cast<int>(a.bq) - static_cast<int>(b.bq);
                    if (diff >= 15) {
                        out.obs.push_back({a.allele, a.bq, a.mq, a.f1r2, a.is_rev, a.end_b, a.clip_b, a.nm_b, 0, a.no_qual});
                    } else if (diff <= -15) {
                        out.obs.push_back({b.allele, b.bq, b.mq, b.f1r2, b.is_rev, b.end_b, b.clip_b, b.nm_b, 0, b.no_qual});
                    }
                    // else discordant overlap -> discard
                } else {
                    CollapsedObs c{};
                    if (make_sscs(i, j, c)) out.obs.push_back(c);
                }
            }
        } else {
            // UMI molecule: split by mi_strand (0, 1=A, 2=B)
            bool has_a = false, has_b = false;
            CollapsedObs ca{}, cb{};
            size_t k = i;
            while (k < j) {
                size_t k2 = k + 1;
                while (k2 < j && raw[k2].mi_strand == raw[k].mi_strand) ++k2;
                CollapsedObs cs{};
                if (make_sscs(k, k2, cs)) {
                    if (raw[k].mi_strand == 1) { has_a = true; ca = cs; }
                    else if (raw[k].mi_strand == 2) { has_b = true; cb = cs; }
                    else { out.obs.push_back(cs); }
                }
                k = k2;
            }
            if (has_a && has_b) {
                out.n_dup_tot += 1;
                if (ca.allele == cb.allele) {
                    CollapsedObs d = (ca.bq > cb.bq || (ca.bq == cb.bq && (!ca.no_qual || cb.no_qual))) ? ca : cb;
                    d.bq = std::min<uint8_t>(45, std::max(ca.bq, cb.bq));
                    d.mq = std::max(ca.mq, cb.mq);
                    d.end_b = std::max(ca.end_b, cb.end_b);
                    d.clip_b = std::max(ca.clip_b, cb.clip_b);
                    d.is_duplex = 1;
                    d.no_qual = static_cast<uint8_t>(ca.no_qual && cb.no_qual);
                    out.obs.push_back(d);
                } else {
                    out.disc_alleles.push_back(ca.allele);
                    out.disc_alleles.push_back(cb.allele);
                }
            } else if (has_a) {
                out.obs.push_back(ca);
            } else if (has_b) {
                out.obs.push_back(cb);
            }
        }
        i = j;
    }
}

struct ThreadHandles {
    SamFilePtr tf;
    SamHdrPtr th;
    HtsIdxPtr ti;
    SamFilePtr nf;
    SamHdrPtr nh;
    HtsIdxPtr ni;
    FaiPtr fai;
    Bam1Ptr b;

    void open(const std::string& tbam, const std::string& nbam, const std::string& ref) {
        tf.reset(sam_open(tbam.c_str(), "r"));
        if (!tf) throw std::runtime_error("Cannot open tumor BAM in worker");
        th.reset(sam_hdr_read(tf.get()));
        ti.reset(sam_index_load(tf.get(), tbam.c_str()));
        if (!th || !ti) throw std::runtime_error("Cannot load tumor BAM index in worker");
        if (!nbam.empty()) {
            nf.reset(sam_open(nbam.c_str(), "r"));
            nh.reset(nf ? sam_hdr_read(nf.get()) : nullptr);
            ni.reset(nf ? sam_index_load(nf.get(), nbam.c_str()) : nullptr);
            if (!nf || !nh || !ni) throw std::runtime_error("Cannot open normal BAM in worker");
        }
        fai.reset(fai_load_format(ref.c_str(), FAI_FASTA));
        if (!fai) throw std::runtime_error("Cannot open FASTA in worker");
        b.reset(bam_init1());
    }
};

inline void calibrate_chunk(
    ThreadHandles& h,
    const Interval& iv,
    CalStats& st
) {
    int tid = sam_hdr_name2tid(h.th.get(), iv.chrom.c_str());
    if (tid < 0) return;
    int64_t L = iv.end0 - iv.start0;
    if (L <= 0) return;
    constexpr int64_t kPad = 256;
    int64_t rs0 = std::max<int64_t>(0, iv.start0 - kPad);
    std::string ref = fetch_ref_upper(h.fai.get(), iv.chrom, rs0, iv.end0 + kPad);
    int64_t rlen = static_cast<int64_t>(ref.size());

    std::vector<uint16_t> t_cnt(static_cast<size_t>(L) * 4, 0);
    std::vector<uint16_t> t_f1(static_cast<size_t>(L) * 4, 0);
    std::vector<uint16_t> t_f2(static_cast<size_t>(L) * 4, 0);
    std::vector<uint16_t> t_ed_tot(static_cast<size_t>(L) * 3, 0);
    std::vector<uint16_t> t_ed_err(static_cast<size_t>(L) * 3, 0);
    std::vector<uint16_t> t_bq_tot(static_cast<size_t>(L) * 4, 0);
    std::vector<uint16_t> t_bq_err(static_cast<size_t>(L) * 4, 0);
    std::vector<uint16_t> t_ind_dp(static_cast<size_t>(L), 0);
    std::vector<uint16_t> t_ins(static_cast<size_t>(L), 0);
    std::vector<uint16_t> t_del(static_cast<size_t>(L), 0);
    std::vector<uint16_t> t_ins_long(static_cast<size_t>(L), 0);
    std::vector<uint16_t> t_del_long(static_cast<size_t>(L), 0);

    std::vector<std::pair<uint64_t, uint8_t>> mi_sample;
    mi_sample.reserve(65536);

    // Sample every 25th position for duplex concordance calibration when MI tags exist
    std::map<int64_t, std::vector<RawReadObs>> dup_probes;

    HtsItrPtr itr(sam_itr_queryi(h.ti.get(), tid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.end0)));
    if (!itr) return;
    bam1_t* b = h.b.get();
    while (safe_sam_itr_next(h.tf.get(), itr.get(), b) >= 0) {
        uint16_t fl = b->core.flag;
        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
        bool has_mi = false;
        Hash128 mih{};
        uint8_t mis = 0;
        parse_umi_tag(b, has_mi, mih, mis);
        if (!has_mi && (fl & BAM_FDUP)) continue;
        st.n_reads += 1;
        if (has_mi) {
            st.n_reads_mi += 1;
            if (mi_sample.size() < 200000) mi_sample.emplace_back(mih.h1 ^ mih.h2, mis);
        }

        int32_t qlen = b->core.l_qseq;
        if (qlen <= 0) continue;
        const uint8_t* seq = bam_get_seq(b);
        const uint8_t* qual = bam_get_qual(b);
        const bool has_qual = bam_has_qual(qual, qlen);
        st.n_reads_seq += 1;
        if (!has_qual) st.n_reads_no_qual += 1;
        const uint32_t* cigar = bam_get_cigar(b);
        uint32_t nc = b->core.n_cigar;
        int mq = effective_mapq(b);
        bool f1r2 = is_f1r2_read(fl);
        bool is_rev = (fl & BAM_FREVERSE) != 0;
        if ((fl & BAM_FPROPER_PAIR) && mq >= 20 && b->core.mtid == b->core.tid && b->core.isize > 0
            && b->core.isize < CalStats::kIsizeBins * CalStats::kIsizeBinWidth
            && b->core.pos >= iv.start0 && b->core.pos < iv.end0) {
            ++st.t_isize_hist[static_cast<size_t>(b->core.isize / CalStats::kIsizeBinWidth)];
        }

        // Soft-clip endpoints & direct mismatch count
        int64_t rstart = b->core.pos;
        int64_t sc_left = -1, sc_right = -1;
        int64_t rtmp = rstart;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            int op = bam_cigar_op(cigar[ci]);
            int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CSOFT_CLIP) {
                if (ci == 0) sc_left = rstart;
                else sc_right = rtmp;
            } else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CDEL || op == BAM_CREF_SKIP) {
                rtmp += ln;
            }
        }
        int nm_tot = 0;
        int64_t rp = rstart;
        int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            int op = bam_cigar_op(cigar[ci]);
            int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                for (int k = 0; k < ln; ++k) {
                    if (qp + k >= qlen) break;
                    int64_t g = rp + k;
                    if (g >= rs0 && g < rs0 + rlen) {
                        int rb = base_to_idx(ref[static_cast<size_t>(g - rs0)]);
                        int qb = seq4_to_idx(bam_seqi(seq, qp + k));
                        if (rb >= 0 && qb >= 0 && rb != qb) ++nm_tot;
                    }
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                nm_tot += ln; qp += ln;
            } else if (op == BAM_CSOFT_CLIP) {
                qp += ln;
            } else if (op == BAM_CDEL) {
                nm_tot += ln; rp += ln;
            } else if (op == BAM_CREF_SKIP) {
                rp += ln;
            }
        }

        const char* qn = bam_get_qname(b);
        Hash128 qh = has_mi ? hash_bytes_128(qn, std::strlen(qn)) : Hash128{};
        int64_t ov_s = -1, ov_e = -1;
        if ((fl & BAM_FREAD2) && (fl & BAM_FPROPER_PAIR) && b->core.mtid == b->core.tid) {
            ov_s = b->core.mpos;
            ov_e = ov_s + qlen;
        }
        rp = rstart;
        qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            int op = bam_cigar_op(cigar[ci]);
            int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                for (int k = 0; k < ln; ++k) {
                    if (qp + k >= qlen) break;
                    int64_t g = rp + k;
                    if (g >= iv.start0 && g < iv.end0) {
                        int qb = seq4_to_idx(bam_seqi(seq, qp + k));
                        int rb = base_to_idx(ref[static_cast<size_t>(g - rs0)]);
                        if (qb >= 0 && rb >= 0) {
                            int bq = bam_bq_at(qual, qp + k, qlen, has_qual);
                            size_t off = static_cast<size_t>(g - iv.start0);
                            if (t_cnt[off * 4 + qb] < 65535) ++t_cnt[off * 4 + qb];
                            bool is_r2_ov = (ov_s >= 0 && g >= ov_s && g < ov_e);
                            if (!is_r2_ov) {
                                if (bq >= 8 && mq >= 1) st.t_cov_dpsum += 1;
                                int ed = std::min(qp + k, qlen - 1 - (qp + k));
                                int eb = bin_end(ed);
                                int qeff = std::min(bq, mq);
                                if (qeff >= 30) {
                                    if (t_ind_dp[off] < 65535) ++t_ind_dp[off];
                                    if (t_ed_tot[off * 3 + eb] < 65535) ++t_ed_tot[off * 3 + eb];
                                    if (qb != rb && t_ed_err[off * 3 + eb] < 65535) ++t_ed_err[off * 3 + eb];
                                    if (eb == 2) {
                                        if (f1r2) { if (t_f1[off * 4 + qb] < 65535) ++t_f1[off * 4 + qb]; }
                                        else { if (t_f2[off * 4 + qb] < 65535) ++t_f2[off * 4 + qb]; }
                                    }
                                }
                                if (eb == 2 && qeff >= 20) {
                                    int bt = (qeff < 30) ? 0 : ((qeff < 35) ? 1 : ((qeff < 40) ? 2 : 3));
                                    if (t_bq_tot[off * 4 + bt] < 65535) ++t_bq_tot[off * 4 + bt];
                                    if (qb != rb && t_bq_err[off * 4 + bt] < 65535) ++t_bq_err[off * 4 + bt];
                                }
                            }
                            if (rb == qb && bq >= 20 && mq >= 20) {
                                st.bg_ref_tot += 1;
                                if (f1r2) st.bg_ref_f1r2 += 1;
                                if (!is_rev) st.bg_ref_fwd += 1;
                            }
                            if (rb != qb || ((g & 63) == 0)) {
                                int ed = std::min(qp + k, qlen - 1 - (qp + k));
                                int cd = 999;
                                if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_left)));
                                if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_right)));
                                int ex_nm = std::max(0, nm_tot - (rb != qb ? 1 : 0));
                                uint8_t mask = (f1r2 ? 1 : 0)
                                    | (ed <= 5 ? 2 : 0)
                                    | (cd <= 8 ? 4 : 0)
                                    | (mq < 15 ? 8 : 0)
                                    | (bq < 15 ? 16 : 0)
                                    | (ex_nm >= 4 ? 32 : 0);
                                if (rb != qb) st.mm_feat_hist[mask] += 1;
                                else st.ref_feat_hist[mask] += 1;
                            }
                            if (has_mi && (g % 31 == 0) && (dup_probes.size() < 4000 || dup_probes.find(g) != dup_probes.end())) {
                                dup_probes[g].push_back({mih, qh, qb, mis, 1, static_cast<uint8_t>(bq), static_cast<uint8_t>(mq),
                                    static_cast<uint8_t>(f1r2), static_cast<uint8_t>(is_rev), 2, 2, 2,
                                    static_cast<uint8_t>((fl & BAM_FREAD2) != 0), static_cast<uint8_t>(!has_qual)});
                            }
                        }
                    }
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                int64_t anc = rp - 1;
                if (mq >= 30 && anc >= iv.start0 && anc < iv.end0 && !(ov_s >= 0 && anc >= ov_s && anc < ov_e)) {
                    int bq_sum = 0;
                    for (int j = 0; j < ln && qp + j < qlen; ++j) bq_sum += bam_bq_at(qual, qp + j, qlen, has_qual);
                    if (ln > 0 && bq_sum / ln >= 30) {
                        size_t off = static_cast<size_t>(anc - iv.start0);
                        if (ln == 1) { if (t_ins[off] < 65535) ++t_ins[off]; }
                        else { if (t_ins_long[off] < 65535) ++t_ins_long[off]; }
                    }
                }
                qp += ln;
            } else if (op == BAM_CDEL) {
                int64_t anc = rp - 1;
                int anc_bq = (qp > 0) ? bam_bq_at(qual, qp - 1, qlen, has_qual) : 0;
                if (mq >= 30 && anc_bq >= 30 && anc >= iv.start0 && anc < iv.end0 && !(ov_s >= 0 && anc >= ov_s && anc < ov_e)) {
                    size_t off = static_cast<size_t>(anc - iv.start0);
                    if (ln == 1) { if (t_del[off] < 65535) ++t_del[off]; }
                    else { if (t_del_long[off] < 65535) ++t_del_long[off]; }
                }
                rp += ln;
            } else if (op == BAM_CSOFT_CLIP) {
                qp += ln;
            } else if (op == BAM_CREF_SKIP) {
                rp += ln;
            }
        }
    }

    // UMI pairing stats
    if (!mi_sample.empty()) {
        std::sort(mi_sample.begin(), mi_sample.end());
        size_t i = 0;
        while (i < mi_sample.size()) {
            size_t j = i + 1;
            while (j < mi_sample.size() && mi_sample[j].first == mi_sample[i].first) ++j;
            bool ha = false, hb = false;
            for (size_t k = i; k < j; ++k) {
                if (mi_sample[k].second == 1) ha = true;
                else if (mi_sample[k].second == 2) hb = true;
            }
            if (ha && hb) st.n_dup_pairs += 1;
            else st.n_ss_mols += 1;
            i = j;
        }
    }
    if (!dup_probes.empty()) {
        LocusCollapsed lc;
        for (auto& kv : dup_probes) {
            int rb = base_to_idx(ref[static_cast<size_t>(kv.first - rs0)]);
            if (rb < 0) continue;
            collapse_observations(kv.second, 4, lc);
            if (lc.n_dup_tot <= 0) continue;
            st.dup_site_pairs += static_cast<uint64_t>(lc.n_dup_tot);
            st.dup_site_disc += static_cast<uint64_t>(lc.disc_alleles.size() / 2);
            int d_alt[4] = {0, 0, 0, 0};
            for (const auto& o : lc.obs) {
                if (o.is_duplex && o.allele != rb && o.allele >= 0 && o.allele < 4) d_alt[o.allele]++;
            }
            // Exclude sites with >=2 concordant duplex alts (likely true variants)
            for (int a = 0; a < 4; ++a) {
                if (a != rb && d_alt[a] == 1) st.dup_site_alt_bg += 1;
            }
        }
    }

    // Aggregate per-site low-VAF substitution and indel error rates
    for (int64_t off = 0; off < L; ++off) {
        int rb = base_to_idx(ref[static_cast<size_t>(iv.start0 + off - rs0)]);
        if (rb < 0) continue;
        { uint32_t tc = t_cnt[off * 4] + t_cnt[off * 4 + 1] + t_cnt[off * 4 + 2] + t_cnt[off * 4 + 3]; if (tc >= 5) st.t_call_sites += 1; }
        uint32_t dp1 = 0, dp2 = 0;
        for (int b_i = 0; b_i < 4; ++b_i) {
            dp1 += t_f1[off * 4 + b_i];
            dp2 += t_f2[off * 4 + b_i];
        }
        uint32_t dp = dp1 + dp2;
        if (dp < 10) continue;
        uint32_t r1 = t_f1[off * 4 + rb];
        uint32_t r2 = t_f2[off * 4 + rb];
        uint32_t alt_tot = dp - (r1 + r2);
        if (alt_tot * 20 >= dp * 3) continue; // skip >=15% VAF (germline / strong somatic)
        int rbin = tandem_repeat_bin(ref, iv.start0 + off - rs0);
        st.rep_snv_tot[rbin] += dp;
        st.rep_snv_err[rbin] += alt_tot;
        // Repeat-bin dispersion concentrations remain fixed (no tail-trimmed overdispersion fit).
        if (rbin == 0) {
            st.ref_f1r2[rb] += r1;
            st.ref_f2r1[rb] += r2;
            for (int a = 0; a < 4; ++a) {
                if (a == rb) continue;
                int si = sub_idx(rb, a);
                uint32_t e1 = t_f1[off * 4 + a];
                uint32_t e2 = t_f2[off * 4 + a];
                st.err_f1r2[si] += e1;
                st.err_f2r1[si] += e2;
            }
            for (int eb = 0; eb < 3; ++eb) {
                st.ed_tot[eb] += t_ed_tot[off * 3 + eb];
                st.ed_err[eb] += t_ed_err[off * 3 + eb];
            }
            for (int bt = 0; bt < 4; ++bt) {
                st.bq_tot[bt] += t_bq_tot[off * 4 + bt];
                st.bq_err[bt] += t_bq_err[off * 4 + bt];
            }
        }
        uint32_t idp_t = t_ind_dp[off];
        uint32_t ti_tot = static_cast<uint32_t>(t_ins[off]) + static_cast<uint32_t>(t_ins_long[off]);
        uint32_t td_tot = static_cast<uint32_t>(t_del[off]) + static_cast<uint32_t>(t_del_long[off]);
        if (idp_t >= 10 && ti_tot * 5 < idp_t && td_tot * 5 < idp_t) {
            int rbin_i = tandem_repeat_bin(ref, iv.start0 + off - rs0, 4);
            st.hp_tot[rbin_i] += idp_t;
            st.hp_ins[rbin_i] += t_ins[off];
            st.hp_del[rbin_i] += t_del[off];
            st.hp_ins_long[rbin_i] += t_ins_long[off];
            st.hp_del_long[rbin_i] += t_del_long[off];
        }
    }

    // Normal calibration (if present)
    if (h.nf && h.ni) {
        int ntid = sam_hdr_name2tid(h.nh.get(), iv.chrom.c_str());
        if (ntid >= 0) {
            std::vector<uint16_t> n_cnt(static_cast<size_t>(L) * 4, 0);
            std::vector<uint16_t> n_int_cnt(static_cast<size_t>(L) * 4, 0);
            std::vector<uint16_t> n_ind_dp(static_cast<size_t>(L), 0);
            std::vector<uint16_t> n_ins(static_cast<size_t>(L), 0);
            std::vector<uint16_t> n_del(static_cast<size_t>(L), 0);
            HtsItrPtr nitr(sam_itr_queryi(h.ni.get(), ntid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.end0)));
            while (nitr && safe_sam_itr_next(h.nf.get(), nitr.get(), b) >= 0) {
                uint16_t fl = b->core.flag;
                if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                parse_umi_tag(b, has_mi, mih, mis);
                if (!has_mi && (fl & BAM_FDUP)) continue;
                int nmq = effective_mapq(b);
                if (nmq < 25) continue;
                int32_t qlen = b->core.l_qseq;
                if (qlen <= 0) continue;
                if ((fl & BAM_FPROPER_PAIR) && b->core.mtid == b->core.tid && b->core.isize > 0
                    && b->core.isize < CalStats::kIsizeBins * CalStats::kIsizeBinWidth
                    && b->core.pos >= iv.start0 && b->core.pos < iv.end0) {
                    ++st.n_isize_hist[static_cast<size_t>(b->core.isize / CalStats::kIsizeBinWidth)];
                }
                int64_t ov_s = -1, ov_e = -1;
                if ((fl & BAM_FREAD2) && (fl & BAM_FPROPER_PAIR) && b->core.mtid == b->core.tid) {
                    ov_s = b->core.mpos;
                    ov_e = ov_s + qlen;
                }
                const uint8_t* seq = bam_get_seq(b);
                const uint8_t* qual = bam_get_qual(b);
                const bool has_qual = bam_has_qual(qual, qlen);
                const uint32_t* cigar = bam_get_cigar(b);
                int64_t rp = b->core.pos;
                int32_t qp = 0;
                for (uint32_t ci = 0; ci < b->core.n_cigar; ++ci) {
                    int op = bam_cigar_op(cigar[ci]);
                    int ln = bam_cigar_oplen(cigar[ci]);
                    if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                        for (int k = 0; k < ln; ++k) {
                            if (qp + k >= qlen) break;
                            int64_t g = rp + k;
                            int bq = bam_bq_at(qual, qp + k, qlen, has_qual);
                            if (g >= iv.start0 && g < iv.end0 && (!has_qual || bq >= 20)) {
                                int qb = seq4_to_idx(bam_seqi(seq, qp + k));
                                if (qb >= 0) {
                                    size_t off = static_cast<size_t>(g - iv.start0);
                                    if (n_cnt[off * 4 + qb] < 65535) ++n_cnt[off * 4 + qb];
                                    if (has_qual && nmq >= 30 && bq >= 30 && !(ov_s >= 0 && g >= ov_s && g < ov_e)) {
                                        if (n_ind_dp[off] < 65535) ++n_ind_dp[off];
                                        int ed = std::min(qp + k, qlen - 1 - (qp + k));
                                        if (ed >= 12 && n_int_cnt[off * 4 + qb] < 65535) ++n_int_cnt[off * 4 + qb];
                                    }
                                }
                            }
                        }
                        rp += ln; qp += ln;
                    } else if (op == BAM_CINS) {
                        int64_t anc = rp - 1;
                        if (nmq >= 30 && anc >= iv.start0 && anc < iv.end0 && !(ov_s >= 0 && anc >= ov_s && anc < ov_e)) {
                            int bq_sum = 0;
                            for (int j = 0; j < ln && qp + j < qlen; ++j) bq_sum += bam_bq_at(qual, qp + j, qlen, has_qual);
                            if (ln > 0 && bq_sum / ln >= 30) {
                                size_t off = static_cast<size_t>(anc - iv.start0);
                                if (n_ins[off] < 65535) ++n_ins[off];
                            }
                        }
                        qp += ln;
                    } else if (op == BAM_CDEL) {
                        int64_t anc = rp - 1;
                        int anc_bq = (qp > 0) ? bam_bq_at(qual, qp - 1, qlen, has_qual) : 0;
                        if (nmq >= 30 && anc_bq >= 30 && anc >= iv.start0 && anc < iv.end0 && !(ov_s >= 0 && anc >= ov_s && anc < ov_e)) {
                            size_t off = static_cast<size_t>(anc - iv.start0);
                            if (n_del[off] < 65535) ++n_del[off];
                        }
                        rp += ln;
                    } else if (op == BAM_CSOFT_CLIP) {
                        qp += ln;
                    } else if (op == BAM_CREF_SKIP) {
                        rp += ln;
                    }
                }
            }
            const double log25 = std::log(25.0);
            const double log_span = std::log(1000.0) - log25;
            const double log15 = std::log(15.0);
            const double log_span_ind = std::log(1000.0) - log15;
            for (int64_t off = 0; off < L; ++off) {
                int rb = base_to_idx(ref[static_cast<size_t>(iv.start0 + off - rs0)]);
                if (rb < 0) continue;
                uint32_t idp = n_int_cnt[off * 4] + n_int_cnt[off * 4 + 1] + n_int_cnt[off * 4 + 2] + n_int_cnt[off * 4 + 3];
                int rbin_cached = -1;
                int rbin_i_cached = -1;
                if (idp >= 25 && idp <= 1000) {
                    rbin_cached = tandem_repeat_bin(ref, iv.start0 + off - rs0);
                    int bi = std::clamp(static_cast<int>(((std::log(static_cast<double>(idp)) - log25) / log_span) * CalStats::kRtbbBins), 0, CalStats::kRtbbBins - 1);
                    if (rbin_cached == 0) {
                        st.n_rtbb_dpsum[bi] += idp;
                        st.n_rtbb_sites[bi] += 1;
                        for (int a = 0; a < 4; ++a) {
                            if (a == rb) continue;
                            uint32_t ka = n_int_cnt[off * 4 + a];
                            if (ka < 4) st.n_rtbb_hist[bi][ka] += 1;
                        }
                    } else {
                        int ridx = rbin_cached - 1;
                        st.n_rtbb_rsnv_dpsum[ridx][bi] += idp;
                        st.n_rtbb_rsnv_sites[ridx][bi] += 1;
                        for (int a = 0; a < 4; ++a) {
                            if (a == rb) continue;
                            uint32_t ka = n_int_cnt[off * 4 + a];
                            if (ka < 4) st.n_rtbb_rsnv_hist[ridx][bi][ka] += 1;
                        }
                    }
                }
                uint32_t idp_n_all = n_ind_dp[off];
                if (idp_n_all >= 15 && idp_n_all <= 1000) {
                    rbin_i_cached = tandem_repeat_bin(ref, iv.start0 + off - rs0, 4);
                    int bi_i = std::clamp(static_cast<int>(((std::log(static_cast<double>(idp_n_all)) - log15) / log_span_ind) * CalStats::kRtbbBins), 0, CalStats::kRtbbBins - 1);
                    st.n_rtbb_ind_dpsum[rbin_i_cached][bi_i] += idp_n_all;
                    st.n_rtbb_ind_sites[rbin_i_cached][bi_i] += 1;
                    uint32_t ki = n_ins[off];
                    uint32_t kd = n_del[off];
                    if (ki < static_cast<uint32_t>(CalStats::kRtbbIndK)) st.n_rtbb_ins_hist[rbin_i_cached][bi_i][ki] += 1;
                    if (kd < static_cast<uint32_t>(CalStats::kRtbbIndK)) st.n_rtbb_del_hist[rbin_i_cached][bi_i][kd] += 1;
                }
                uint32_t dp = n_cnt[off * 4] + n_cnt[off * 4 + 1] + n_cnt[off * 4 + 2] + n_cnt[off * 4 + 3];
                if (dp < 10) continue;
                uint32_t alt = dp - n_cnt[off * 4 + rb];
                if (alt * 20 >= dp * 3) continue;
                st.n_ref_tot[rb] += n_cnt[off * 4 + rb];
                for (int a = 0; a < 4; ++a) {
                    if (a != rb) st.n_err_tot[sub_idx(rb, a)] += n_cnt[off * 4 + a];
                }
                uint32_t idp_n = n_ind_dp[off];
                if (idp_n >= 10 && n_ins[off] * 5 < idp_n && n_del[off] * 5 < idp_n) {
                    int rbin_i = (rbin_i_cached >= 0) ? rbin_i_cached : tandem_repeat_bin(ref, iv.start0 + off - rs0, 4);
                    st.n_hp_tot[rbin_i] += idp_n;
                    st.n_hp_ins[rbin_i] += n_ins[off];
                    st.n_hp_del[rbin_i] += n_del[off];
                }
            }
        }
    }
}

inline ChannelModel fit_channel_model(const CalStats& st, const std::vector<CalStats>* cal_parts = nullptr) {
    ChannelModel ch;
    ch.has_umi = (st.n_reads > 0 && st.n_reads_mi * 20 >= st.n_reads);
    ch.tumor_no_qual = (st.n_reads_seq > 0 && st.n_reads_no_qual == st.n_reads_seq);
    ch.cal_dup_pairs = st.n_dup_pairs;
    ch.cal_ss_mols = st.n_ss_mols;
    ch.cal_disc_pairs = st.dup_site_disc;
    ch.duplex_detected = ch.has_umi && (st.n_dup_pairs >= 20) && (st.n_dup_pairs * 20 >= st.n_dup_pairs + st.n_ss_mols);
    if (st.bg_ref_tot > 0) {
        ch.bg_f1r2 = static_cast<double>(st.bg_ref_f1r2 + 5) / static_cast<double>(st.bg_ref_tot + 10);
        ch.bg_fwd = static_cast<double>(st.bg_ref_fwd + 5) / static_cast<double>(st.bg_ref_tot + 10);
    }

    // Exact 2-component (Right-Truncated Beta-Binomial + pi_germ * Bin(n, 0.5)) MAP on k=0..3
    // computed strictly on the matched normal (interior ed >= 12, unique rep_bin == 0, overlap-deduped),
    // so kappa_sub / kappa_n are 100% invariant to tumor LOH and purity, with no null-tail trimming.
    // When multiple calibration chunks are supplied, pool them via Student-t4 profile-deviance IRLS
    // initialized at the site-count-weighted median (50% breakdown point) so pericentromeric or
    // subtelomeric outlier chunks cannot drag kappa_sub down across an entire interval.
    double kap_sub_hat = kRtbbPriorKappa;
    double kap_n_hat = 0.6 * kRtbbPriorKappa;
    {
        const double pi_g = ch.pi_germ_het / 3.0;
        const double log_1mp = std::log1p(-pi_g);
        const double log_pg = std::log(pi_g);
        const double lkap0 = std::log(kRtbbPriorKappa);
        const double lmu0 = std::log(6e-5);
        const double lmu_lo = std::log(2e-6), lmu_hi = std::log(1e-2);
        const double lmu_glo = std::log(5e-6), lmu_ghi = std::log(5e-3);
        const double lkap_lo = std::log(150.0), lkap_hi = std::log(40000.0);

        struct WtRtbb {
            double hist[CalStats::kRtbbBins][4]{};
            double dpsum[CalStats::kRtbbBins]{};
            double sites[CalStats::kRtbbBins]{};
            int bin_n[CalStats::kRtbbBins]{};
            double bin_lg[CalStats::kRtbbBins][4]{};
            double tot_sites = 0.0;
            void finalize(double log_pg_v) {
                tot_sites = 0.0;
                for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) {
                    tot_sites += sites[bi];
                    if (sites[bi] <= 0.0) { bin_n[bi] = 0; continue; }
                    int n = static_cast<int>(std::llround(dpsum[bi] / sites[bi]));
                    bin_n[bi] = std::max(1, n);
                    for (int k = 0; k < 4; ++k) bin_lg[bi][k] = log_pg_v + log_binom_pmf(k, bin_n[bi], 0.5);
                }
            }
        };

        auto from_cal = [&](const CalStats& cs) -> WtRtbb {
            WtRtbb w;
            for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) {
                w.sites[bi] = static_cast<double>(cs.n_rtbb_sites[bi]);
                w.dpsum[bi] = static_cast<double>(cs.n_rtbb_dpsum[bi]);
                for (int k = 0; k < 4; ++k) w.hist[bi][k] = static_cast<double>(cs.n_rtbb_hist[bi][k]);
            }
            w.finalize(log_pg);
            return w;
        };

        auto eval_ll = [&](const WtRtbb& w, double lmu, double lkap, double prior_w) -> double {
            double mu = std::exp(lmu);
            double kap = std::exp(lkap);
            double a = kap * mu;
            double b = kap * (1.0 - mu);
            double z_k = (lkap - lkap0) / kRtbbPriorSigma;
            double z_m = (lmu - lmu0) / 2.0;
            double ll = prior_w * (-0.5 * z_k * z_k - 0.5 * z_m * z_m);
            for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) {
                if (w.sites[bi] <= 0.0) continue;
                int n = w.bin_n[bi];
                double lp[4];
                for (int k = 0; k < 4; ++k) {
                    lp[k] = logsumexp2(log_1mp + log_betabinom(k, n, a, b), w.bin_lg[bi][k]);
                }
                double lz = logsumexp_arr(lp, 4);
                for (int k = 0; k < 4; ++k) {
                    if (w.hist[bi][k] > 0.0) ll += w.hist[bi][k] * (lp[k] - lz);
                }
            }
            return ll;
        };

        auto fit_2d = [&](const WtRtbb& w, double& best_lmu, double& best_lkap) {
            double best_ll = kNegInf;
            best_lmu = std::log(5e-5);
            best_lkap = lkap0;
            for (int im = 0; im <= 36; ++im) {
                double lmu = lmu_glo + static_cast<double>(im) * ((lmu_ghi - lmu_glo) / 36.0);
                for (int ik = 0; ik <= 32; ++ik) {
                    double lkap = lkap_lo + static_cast<double>(ik) * ((lkap_hi - lkap_lo) / 32.0);
                    double v = eval_ll(w, lmu, lkap, 1.0);
                    if (v > best_ll) { best_ll = v; best_lmu = lmu; best_lkap = lkap; }
                }
            }
            double sm = 0.20, sk = 0.20;
            for (int r = 0; r < 6; ++r) {
                for (int dm = -1; dm <= 1; ++dm) {
                    for (int dk = -1; dk <= 1; ++dk) {
                        if (dm == 0 && dk == 0) continue;
                        double cm = std::clamp(best_lmu + dm * sm, lmu_lo, lmu_hi);
                        double ck = std::clamp(best_lkap + dk * sk, lkap_lo, lkap_hi);
                        double v = eval_ll(w, cm, ck, 1.0);
                        if (v > best_ll) { best_ll = v; best_lmu = cm; best_lkap = ck; }
                    }
                }
                sm *= 0.5; sk *= 0.5;
            }
        };

        auto fit_mu_1d = [&](const WtRtbb& w, double lmu_init, double lkap) -> double {
            double bm = std::clamp(lmu_init, lmu_lo, lmu_hi);
            double bv = eval_ll(w, bm, lkap, 1.0);
            double step = 0.25;
            for (int r = 0; r < 8; ++r) {
                for (int d : {-1, 1}) {
                    double cm = std::clamp(bm + d * step, lmu_lo, lmu_hi);
                    double cv = eval_ll(w, cm, lkap, 1.0);
                    if (cv > bv) { bv = cv; bm = cm; }
                }
                step *= 0.5;
            }
            return bm;
        };

        auto profile_deviance = [&](const WtRtbb& w, double lmu_c, double lkap) -> double {
            double mu = std::exp(lmu_c);
            double kap = std::exp(lkap);
            double a = kap * mu;
            double b = kap * (1.0 - mu);
            double obs[4] = {0.0, 0.0, 0.0, 0.0};
            double exp_c[4] = {0.0, 0.0, 0.0, 0.0};
            for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) {
                if (w.sites[bi] <= 0.0) continue;
                double m_bi = w.hist[bi][0] + w.hist[bi][1] + w.hist[bi][2] + w.hist[bi][3];
                if (m_bi <= 0.0) continue;
                int n = w.bin_n[bi];
                double lp[4];
                for (int k = 0; k < 4; ++k) {
                    lp[k] = logsumexp2(log_1mp + log_betabinom(k, n, a, b), w.bin_lg[bi][k]);
                }
                double lz = logsumexp_arr(lp, 4);
                for (int k = 0; k < 4; ++k) {
                    obs[k] += w.hist[bi][k];
                    exp_c[k] += m_bi * std::exp(lp[k] - lz);
                }
            }
            double dev = 0.0;
            for (int k = 0; k < 4; ++k) {
                if (obs[k] > 0.0) {
                    dev += 2.0 * obs[k] * std::log(obs[k] / std::max(exp_c[k], 1e-12));
                }
            }
            return std::max(0.0, dev);
        };

        std::vector<WtRtbb> valid_chunks;
        if (cal_parts) {
            for (const auto& cp : *cal_parts) {
                uint64_t cs = 0;
                for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) cs += cp.n_rtbb_sites[bi];
                if (cs >= kMinCalChunkSites) valid_chunks.push_back(from_cal(cp));
            }
        }

        if (valid_chunks.size() >= 3) {
            const size_t nc = valid_chunks.size();
            std::vector<double> c_lmu(nc), c_lkap(nc);
            std::vector<std::pair<double, double>> kap_wt(nc);
            double tot_wt = 0.0;
            for (size_t i = 0; i < nc; ++i) {
                fit_2d(valid_chunks[i], c_lmu[i], c_lkap[i]);
                kap_wt[i] = {c_lkap[i], valid_chunks[i].tot_sites};
                tot_wt += valid_chunks[i].tot_sites;
            }
            std::sort(kap_wt.begin(), kap_wt.end());
            double acc_w = 0.0;
            double cur_lkap = kap_wt[nc / 2].first;
            for (const auto& kv : kap_wt) {
                acc_w += kv.second;
                if (acc_w >= 0.5 * tot_wt) { cur_lkap = kv.first; break; }
            }
            double cur_lmu = lmu0;
            // Student-t4 IRLS over per-chunk profile deviance (df_cells = 2 after profiling mu_c and total)
            for (int it = 0; it < 10; ++it) {
                WtRtbb pooled;
                for (size_t i = 0; i < nc; ++i) {
                    double lm_i = fit_mu_1d(valid_chunks[i], c_lmu[i], cur_lkap);
                    double dev = profile_deviance(valid_chunks[i], lm_i, cur_lkap);
                    double wc = std::min(1.0, (kRtbbChunkDf + 2.0) / (kRtbbChunkDf + dev));
                    for (int bi = 0; bi < CalStats::kRtbbBins; ++bi) {
                        pooled.sites[bi] += wc * valid_chunks[i].sites[bi];
                        pooled.dpsum[bi] += wc * valid_chunks[i].dpsum[bi];
                        for (int k = 0; k < 4; ++k) pooled.hist[bi][k] += wc * valid_chunks[i].hist[bi][k];
                    }
                }
                pooled.finalize(log_pg);
                if (pooled.tot_sites <= 0.0) break;
                double next_lmu = cur_lmu, next_lkap = cur_lkap;
                fit_2d(pooled, next_lmu, next_lkap);
                double diff = std::abs(next_lkap - cur_lkap);
                cur_lmu = next_lmu;
                cur_lkap = next_lkap;
                if (diff < 1e-3) break;
            }
            double k_mle = std::exp(cur_lkap);
            kap_sub_hat = std::clamp(k_mle, kMinKappaSub, kMaxKappaSub);
            kap_n_hat = std::clamp(0.6 * k_mle, kMinKappaN, kMaxKappaN);
        } else {
            WtRtbb pooled = from_cal(st);
            if (pooled.tot_sites > 0.0) {
                double best_lmu = lmu0, best_lkap = lkap0;
                fit_2d(pooled, best_lmu, best_lkap);
                double k_mle = std::exp(best_lkap);
                kap_sub_hat = std::clamp(k_mle, kMinKappaSub, kMaxKappaSub);
                kap_n_hat = std::clamp(0.6 * k_mle, kMinKappaN, kMaxKappaN);
            }
        }
    }

    // Per-substitution orientation-resolved error rates & Beta-Binomial overdispersion
    for (int r = 0; r < 4; ++r) {
        double d1 = static_cast<double>(st.ref_f1r2[r]);
        double d2 = static_cast<double>(st.ref_f2r1[r]);
        double dn = static_cast<double>(st.n_ref_tot[r]);
        for (int a = 0; a < 4; ++a) {
            if (a == r) continue;
            int si = sub_idx(r, a);
            double e1 = (static_cast<double>(st.err_f1r2[si]) + 1.0) / (d1 + 10000.0);
            double e2 = (static_cast<double>(st.err_f2r1[si]) + 1.0) / (d2 + 10000.0);
            ch.eps_f1r2[si] = std::clamp(e1, 2.5e-5, 0.08);
            ch.eps_f2r1[si] = std::clamp(e2, 2.5e-5, 0.08);

            double en = (dn > 100.0)
                ? (static_cast<double>(st.n_err_tot[si]) + 1.0) / (dn + 10000.0)
                : 0.5 * (ch.eps_f1r2[si] + ch.eps_f2r1[si]);
            ch.eps_n[si] = std::clamp(en, 1.0e-4, 0.08);

            ch.kappa_sub[si] = kap_sub_hat;
            ch.kappa_n[si] = kap_n_hat;

            // Continuous orientation-damage prior boost (captures FFPE C>T/G>A and 8-oxoG G>T/C>A automatically)
            double min_e = std::min(ch.eps_f1r2[si], ch.eps_f2r1[si]);
            double ratio1 = ch.eps_f1r2[si] / std::max(min_e, 1e-4);
            double ratio2 = ch.eps_f2r1[si] / std::max(min_e, 1e-4);
            double exc1 = std::max(0.0, ch.eps_f1r2[si] - min_e);
            double exc2 = std::max(0.0, ch.eps_f2r1[si] - min_e);
            double base_lp = std::log(ch.pi_art_base);
            double boost1 = (d1 > 5000.0 && d2 > 5000.0)
                ? std::clamp(3.0 * std::log(std::max(1.0, ratio1)) + 1.5 * std::max(0.0, std::log10(std::max(1e-4, exc1) / 2e-4)), 0.0, 7.0)
                : 0.0;
            double boost2 = (d1 > 5000.0 && d2 > 5000.0)
                ? std::clamp(3.0 * std::log(std::max(1.0, ratio2)) + 1.5 * std::max(0.0, std::log10(std::max(1e-4, exc2) / 2e-4)), 0.0, 7.0)
                : 0.0;
            ch.log_prior_orient_f1r2[si] = base_lp + boost1;
            ch.log_prior_orient_f2r1[si] = base_lp + boost2;
        }
    }

    // Empirical read-end (0:0..3, 1:4..11, 2:>=12) error multipliers at q_eff >= 30 (monotone, shrunk toward {3.0, 1.4, 1.0})
    {
        const double int_tot = static_cast<double>(st.ed_tot[2]);
        const double int_err = static_cast<double>(st.ed_err[2]);
        const double base_r = (int_tot > 10000.0) ? std::max(3e-5, (int_err + 1.5) / (int_tot + 10000.0)) : 2e-4;
        const double ps_ed = 100000.0;
        double r0 = (static_cast<double>(st.ed_err[0]) + ps_ed * base_r * 3.0) / (static_cast<double>(st.ed_tot[0]) + ps_ed);
        double r1 = (static_cast<double>(st.ed_err[1]) + ps_ed * base_r * 1.4) / (static_cast<double>(st.ed_tot[1]) + ps_ed);
        double m1 = std::clamp(r1 / base_r, 1.0, 20.0);
        double m0 = std::clamp(r0 / base_r, m1, 20.0);
        ch.end_err_mult = {m0, m1, 1.0};
    }

    // Empirical interior q_eff-tier multipliers (30..34, 35..39, >=40) relative to pooled interior q_eff >= 30 mean,
    // plus empirical per-alt error rate for q_eff in 20..29.
    {
        const double q3_tot = static_cast<double>(st.bq_tot[1] + st.bq_tot[2] + st.bq_tot[3]);
        const double q3_err = static_cast<double>(st.bq_err[1] + st.bq_err[2] + st.bq_err[3]);
        const double base_q3 = (q3_tot > 10000.0) ? std::max(3e-5, (q3_err + 1.5) / (q3_tot + 10000.0)) : 2e-4;
        const double ps_bq = 100000.0;
        const double prior_m[3] = {2.5, 1.0, 0.6};
        double mults[3] = {1.0, 1.0, 1.0};
        for (int b = 0; b < 3; ++b) {
            double rb = (static_cast<double>(st.bq_err[b + 1]) + ps_bq * base_q3 * prior_m[b])
                      / (static_cast<double>(st.bq_tot[b + 1]) + ps_bq);
            mults[b] = std::clamp(rb / base_q3, 0.30, 25.0);
        }
        // Enforce monotone non-increasing error with higher base quality
        mults[1] = std::max(mults[1], mults[2]);
        mults[0] = std::max(mults[0], mults[1]);
        ch.bq_err_mult = {mults[0], mults[1], mults[2]};

        const double ps_q20 = 50000.0;
        double r20_tot = (static_cast<double>(st.bq_err[0]) + ps_q20 * 0.012)
                       / (static_cast<double>(st.bq_tot[0]) + ps_q20);
        ch.eps_q20 = std::clamp(r20_tot / 3.0, 2e-4, 0.05);
    }

    // Tandem-repeat-stratified SNV & indel calibration (0=unique, 1=mild, 2=moderate, 3=long STR/homopolymer)
    double base_snv_e = (st.rep_snv_tot[0] > 1000)
        ? std::max(2e-4, static_cast<double>(st.rep_snv_err[0] + 10) / static_cast<double>(st.rep_snv_tot[0] + 20000))
        : 6e-4;
    const double snv_m0[4] = {1.0, 2.0, 8.0, 25.0};
    // Conservative log-normal hyperprior centers for normal-only RT-BB MAP dispersion fitting.
    const double snv_k0[4] = {2500.0, 800.0, 60.0, 15.0};
    const double ind_p0_i[4] = {1.0e-5, 5.0e-5, 5.0e-4, 5.0e-3};
    const double ind_p0_d[4] = {1.2e-5, 6.0e-5, 6.0e-4, 6.0e-3};
    const double ind_k0_i[4] = {600.0, 140.0, 18.0, 5.0};
    const double ind_k0_d[4] = {550.0, 120.0, 16.0, 4.5};
    const double pseudo_rep[4] = {20000.0, 5000.0, 1500.0, 500.0};
    // Empirical indel Q30 error-rate floor (matched normal keeps a higher floor against single-read noise).
    constexpr double kIndelEpsFloor = 2.0e-6; // Empirical Q30 indel error floor (ablation: 1e-6/2e-6/5e-6).
    constexpr double kIndelEpsNormalFloor = 5.0e-5; // Matched-normal floor buffering single-read noise.
    const double pi_g_snv = ch.pi_germ_het / 3.0;
    const double pi_g_indel = 0.08 * ch.pi_germ_het;
    for (int h = 0; h < 4; ++h) {
        double stot = static_cast<double>(st.rep_snv_tot[h]);
        double ps = pseudo_rep[h];
        double er = (static_cast<double>(st.rep_snv_err[h]) + ps * base_snv_e * snv_m0[h]) / (stot + ps);
        ch.rep_snv_mult[h] = (h == 0) ? 1.0 : std::clamp(std::max(snv_m0[h] * 0.6, er / base_snv_e), 1.0, 80.0);
        if (h == 0 || h == 3) {
            // Bin 0 is covered by kappa_sub; bin 3 retains its conservative STR dispersion (15.0).
            ch.rep_snv_kappa[h] = snv_k0[h];
        } else {
            auto [mu_s, k_s] = fit_rtbb_map<CalStats::kRtbbBins>(
                st.n_rtbb_rsnv_hist[h - 1], st.n_rtbb_rsnv_dpsum[h - 1], st.n_rtbb_rsnv_sites[h - 1],
                pi_g_snv, base_snv_e * snv_m0[h] / 3.0, snv_k0[h], 1.0e-6, 0.25, 2.0, 40000.0, 1.0, 2.0);
            (void)mu_s;
            ch.rep_snv_kappa[h] = k_s;
        }

        double dt = static_cast<double>(st.hp_tot[h]);
        double ei = (static_cast<double>(st.hp_ins[h]) + ps * ind_p0_i[h]) / (dt + ps);
        double ed = (static_cast<double>(st.hp_del[h]) + ps * ind_p0_d[h]) / (dt + ps);
        double ei_l = (static_cast<double>(st.hp_ins_long[h]) + ps * ind_p0_i[h]) / (dt + ps);
        double ed_l = (static_cast<double>(st.hp_del_long[h]) + ps * ind_p0_d[h]) / (dt + ps);
        ch.eps_ins[h] = std::clamp(ei, kIndelEpsFloor, 0.25);
        ch.eps_del[h] = std::clamp(ed, kIndelEpsFloor, 0.30);
        ch.eps_ins_long[h] = std::clamp(ei_l, kIndelEpsFloor, 0.25);
        ch.eps_del_long[h] = std::clamp(ed_l, kIndelEpsFloor, 0.30);
        double dn = static_cast<double>(st.n_hp_tot[h]);
        ch.eps_ins_n[h] = (dn > 100.0)
            ? std::clamp((static_cast<double>(st.n_hp_ins[h]) + ps * ind_p0_i[h]) / (dn + ps), kIndelEpsNormalFloor, 0.25)
            : std::max(kIndelEpsNormalFloor, ch.eps_ins[h]);
        ch.eps_del_n[h] = (dn > 100.0)
            ? std::clamp((static_cast<double>(st.n_hp_del[h]) + ps * ind_p0_d[h]) / (dn + ps), kIndelEpsNormalFloor, 0.30)
            : std::max(kIndelEpsNormalFloor, ch.eps_del[h]);
        auto fi = fit_rtbb3_map<CalStats::kRtbbBins>(
            st.n_rtbb_ins_hist[h], st.n_rtbb_ind_dpsum[h], st.n_rtbb_ind_sites[h],
            pi_g_indel, ind_p0_i[h], ind_k0_i[h], 1.0e-7, 0.25, 0.5, 40000.0, 1.5, 2.5);
        auto fd = fit_rtbb3_map<CalStats::kRtbbBins>(
            st.n_rtbb_del_hist[h], st.n_rtbb_ind_dpsum[h], st.n_rtbb_ind_sites[h],
            pi_g_indel, ind_p0_d[h], ind_k0_d[h], 1.0e-7, 0.25, 0.5, 40000.0, 1.5, 2.5);
        ch.kappa_ins[h] = fi.kappa;
        ch.kappa_del[h] = fd.kappa;
    }
    // Empirical paired-end insert-size median and MAD-based sigma (normal preferred, else tumor).
    {
        uint64_t n_tot_is = 0, t_tot_is = 0;
        for (int i = 0; i < CalStats::kIsizeBins; ++i) {
            n_tot_is += st.n_isize_hist[i];
            t_tot_is += st.t_isize_hist[i];
        }
        const auto& ih = (n_tot_is >= 200) ? st.n_isize_hist : st.t_isize_hist;
        const uint64_t itot = (n_tot_is >= 200) ? n_tot_is : t_tot_is;
        if (itot >= 50) {
            uint64_t half = itot / 2, acc = 0;
            double med = 350.0;
            for (int i = 0; i < CalStats::kIsizeBins; ++i) {
                acc += ih[i];
                if (acc > half) { med = (i + 0.5) * CalStats::kIsizeBinWidth; break; }
            }
            std::array<uint32_t, CalStats::kIsizeBins> dev_h{};
            for (int i = 0; i < CalStats::kIsizeBins; ++i) {
                if (!ih[i]) continue;
                double x = (i + 0.5) * CalStats::kIsizeBinWidth;
                int db = std::clamp(static_cast<int>(std::abs(x - med) / CalStats::kIsizeBinWidth), 0, CalStats::kIsizeBins - 1);
                dev_h[static_cast<size_t>(db)] += ih[i];
            }
            acc = 0;
            double mad = 50.0;
            for (int i = 0; i < CalStats::kIsizeBins; ++i) {
                acc += dev_h[i];
                if (acc > half) { mad = (i + 0.5) * CalStats::kIsizeBinWidth; break; }
            }
            ch.isize_median = std::clamp(med, 80.0, 1500.0); // Physical paired-end short-read fragment span (bp).
            ch.isize_sigma = std::clamp(1.4826 * mad, 15.0, 400.0); // Robust Gaussian-equivalent MAD spread (bp).
        }
    }

    // Duplex / single-strand empirical error rate calibration
    if (st.dup_site_pairs > 0) {
        // Two independent strands can be discordant -> per-strand rate ~ disc / (2 * pairs)
        double ess = (static_cast<double>(st.dup_site_disc) + 2.0) / (2.0 * static_cast<double>(st.dup_site_pairs) + 1000.0);
        ch.eps_ss = std::clamp(ess, 1e-4, 0.05);
        double mu_dup = std::max(1e-7, (ch.eps_ss * ch.eps_ss) / 3.0);
        double beta_p = 0.05 / mu_dup;
        double edup = (static_cast<double>(st.dup_site_alt_bg) + 0.05) / (static_cast<double>(st.dup_site_pairs) + beta_p);
        ch.eps_dup = std::clamp(edup, 1e-7, 1e-3);
        ch.kappa_dup = 1e5;
    } else {
        double mean_e = 0.0;
        for (int i = 0; i < 12; ++i) mean_e += 0.5 * (ch.eps_f1r2[i] + ch.eps_f2r1[i]);
        ch.eps_ss = std::clamp(mean_e / 4.0, 2e-4, 0.05);
        ch.eps_dup = std::clamp((ch.eps_ss * ch.eps_ss) / 3.0, 1e-7, 1e-3);
    }

    // Closed-form Dirichlet-Multinomial EM over the 7 read-level latent mismatch channels
    // [true_mol, seq_err, orient_F1R2, orient_F2R1, end_err, map_err, clip_err]
    // Feature bits: 0:f1r2, 1:end_near, 2:clip_near, 3:mq_low, 4:bq_low, 5:nm_high
    double ref_tot = 1.0;
    double ref_p[6] = {0.5, 0.08, 0.03, 0.02, 0.02, 0.01};
    {
        uint64_t rt = 0;
        uint64_t rc[6] = {0};
        for (int m = 0; m < 64; ++m) {
            rt += st.ref_feat_hist[m];
            for (int f = 0; f < 6; ++f) if (m & (1 << f)) rc[f] += st.ref_feat_hist[m];
        }
        if (rt > 0) {
            ref_tot = static_cast<double>(rt);
            for (int f = 0; f < 6; ++f) {
                ref_p[f] = std::clamp((static_cast<double>(rc[f]) + 1.0) / (ref_tot + 2.0), 0.005, 0.995);
            }
        }
    }
    // Emission probabilities P(bit_f = 1 | z = k) for k=0..6
    double em_p[7][6] = {
        {ref_p[0], ref_p[1], ref_p[2], ref_p[3], ref_p[4], ref_p[5]}, // true_mol
        {ref_p[0], ref_p[1], ref_p[2], ref_p[3], std::max(0.50, ref_p[4]), ref_p[5]}, // seq_err
        {0.94,     ref_p[1], ref_p[2], ref_p[3], ref_p[4], ref_p[5]}, // orient_F1R2
        {0.06,     ref_p[1], ref_p[2], ref_p[3], ref_p[4], ref_p[5]}, // orient_F2R1
        {ref_p[0], 0.88,     ref_p[2], ref_p[3], ref_p[4], ref_p[5]}, // end_err
        {ref_p[0], ref_p[1], ref_p[2], 0.70,     ref_p[4], 0.65},     // map_err (MQ + NM)
        {ref_p[0], ref_p[1], 0.88,     ref_p[3], ref_p[4], ref_p[5]}, // clip_err
    };
    const double dir_alpha[7] = {1.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    std::array<double, 7> pi = {0.05, 0.35, 0.12, 0.12, 0.12, 0.14, 0.10};
    for (int it = 0; it < 20; ++it) {
        std::array<double, 7> acc{};
        for (int k = 0; k < 7; ++k) acc[k] = dir_alpha[k];
        for (int m = 0; m < 64; ++m) {
            if (st.mm_feat_hist[m] == 0) continue;
            double cnt = static_cast<double>(st.mm_feat_hist[m]);
            double lp[7];
            for (int k = 0; k < 7; ++k) {
                double s = std::log(std::max(1e-9, pi[k]));
                for (int f = 0; f < 6; ++f) {
                    s += (m & (1 << f)) ? std::log(em_p[k][f]) : std::log1p(-em_p[k][f]);
                }
                lp[k] = s;
            }
            double lz = logsumexp_arr(lp, 7);
            for (int k = 0; k < 7; ++k) acc[k] += cnt * std::exp(lp[k] - lz);
        }
        double tot = 0.0;
        for (int k = 0; k < 7; ++k) tot += acc[k];
        for (int k = 0; k < 7; ++k) pi[k] = acc[k] / tot;
    }
    ch.em_pi = pi;
    return ch;
}

struct ChunkOut {
    int64_t callable_bp = 0;
    std::vector<CandidateCall> candidates;
    std::vector<HetSnpObs> het_snps;
    std::vector<DepthBin> depth_bins;
};

struct IndelTable {
    // allele 0 is reserved for "ref (no indel)"
    // entries encode (is_del, del_len, ins_seq)
    std::vector<std::string> keys; // "D:<len>" or "I:<seq>"
    int32_t intern(const std::string& key) {
        for (size_t i = 0; i < keys.size(); ++i) {
            if (keys[i] == key) return static_cast<int32_t>(i + 1);
        }
        if (keys.size() >= 64) return -1;
        keys.push_back(key);
        return static_cast<int32_t>(keys.size());
    }
};

inline void process_chunk(
    ThreadHandles& h,
    const Interval& iv,
    const ChannelModel& ch,
    bool has_normal,
    ChunkOut& out
) {
    int tid = sam_hdr_name2tid(h.th.get(), iv.chrom.c_str());
    if (tid < 0) return;
    int64_t L = iv.end0 - iv.start0;
    if (L <= 0) return;
    constexpr int64_t kPad = 512;
    constexpr int64_t kRightIndelPad = 260;
    int64_t Lext = L + kRightIndelPad;
    int64_t Lclip = Lext + kMaxIndelLen;
    int64_t Lsv = Lext + kMaxSvDelLen;
    int64_t rs0 = std::max<int64_t>(0, iv.start0 - kPad);
    std::string ref = fetch_ref_upper(h.fai.get(), iv.chrom, rs0, iv.start0 + Lsv + kPad);
    int64_t rlen = static_cast<int64_t>(ref.size());

    // Depth bins (100 kb) for GC-corrected LRR
    constexpr int64_t kBinBp = 100000;
    int n_bins = static_cast<int>((L + kBinBp - 1) / kBinBp);
    out.depth_bins.resize(static_cast<size_t>(n_bins));
    for (int bi = 0; bi < n_bins; ++bi) {
        auto& db = out.depth_bins[static_cast<size_t>(bi)];
        db.seg_id = iv.seg_id;
        db.chrom = iv.chrom;
        db.start0 = iv.start0 + static_cast<int64_t>(bi) * kBinBp;
        db.end0 = std::min(iv.end0, db.start0 + kBinBp);
        uint32_t gc = 0, acgt = 0;
        for (int64_t g = db.start0; g < db.end0; ++g) {
            int rb = base_to_idx(ref[static_cast<size_t>(g - rs0)]);
            if (rb >= 0) {
                ++acgt;
                if (rb == 1 || rb == 2) ++gc;
            }
        }
        db.gc_bases = gc;
        db.acgt_bases = acgt;
    }

    // Pass 1: flat count arrays
    std::vector<uint16_t> t_cnt(static_cast<size_t>(L) * 4, 0);
    std::vector<uint16_t> t_clean_cnt(static_cast<size_t>(L) * 4, 0);
    std::vector<uint16_t> t_hq_alt(static_cast<size_t>(L), 0);
    std::vector<uint16_t> t_indel(static_cast<size_t>(Lext), 0);
    std::vector<uint16_t> t_rclip(static_cast<size_t>(Lext), 0);
    std::vector<uint16_t> t_lclip(static_cast<size_t>(Lclip), 0);

    std::vector<uint16_t> n_cnt;
    std::vector<uint16_t> n_clean_cnt;
    std::vector<uint16_t> n_indel;
    std::vector<uint16_t> n_rclip;
    std::vector<uint16_t> n_lclip;
    if (has_normal) {
        n_cnt.assign(static_cast<size_t>(L) * 4, 0);
        n_clean_cnt.assign(static_cast<size_t>(L) * 4, 0);
        n_indel.assign(static_cast<size_t>(Lext), 0);
        n_rclip.assign(static_cast<size_t>(Lext), 0);
        n_lclip.assign(static_cast<size_t>(Lclip), 0);
    }

    std::map<std::pair<int64_t, int>, std::vector<RawReadObs>> t_sv_sa;
    std::vector<SvSaHit> sv_hits_buf;
    bam1_t* b = h.b.get();
    {
        HtsItrPtr itr(sam_itr_queryi(h.ti.get(), tid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.start0 + Lsv)));
        while (itr && safe_sam_itr_next(h.tf.get(), itr.get(), b) >= 0) {
            uint16_t fl = b->core.flag;
            if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
            bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
            if (ch.has_umi) parse_umi_tag(b, has_mi, mih, mis);
            if (!has_mi && (fl & BAM_FDUP)) continue;
            int mq = effective_mapq(b);
            if (mq >= 25 && b->core.pos >= iv.start0 && b->core.pos < iv.end0) {
                int bi = static_cast<int>((b->core.pos - iv.start0) / kBinBp);
                out.depth_bins[static_cast<size_t>(bi)].t_reads += 1;
            }
            int32_t qlen = b->core.l_qseq;
            if (qlen <= 0) continue;
            const uint8_t* seq = bam_get_seq(b);
            const uint8_t* qual = bam_get_qual(b);
            const bool has_qual = bam_has_qual(qual, qlen);
            const uint32_t* cigar = bam_get_cigar(b);
            bool has_sv_clip = false;
            int64_t rp = b->core.pos;
            int32_t qp = 0;
            for (uint32_t ci = 0; ci < b->core.n_cigar; ++ci) {
                int op = bam_cigar_op(cigar[ci]);
                int ln = bam_cigar_oplen(cigar[ci]);
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                    int64_t k_start = std::max<int64_t>(0, iv.start0 - rp);
                    int64_t k_end = std::min<int64_t>(ln, iv.end0 - rp);
                    for (int64_t k = k_start; k < k_end; ++k) {
                        int32_t qidx = qp + static_cast<int32_t>(k);
                        if (qidx >= qlen) break;
                        int64_t g = rp + k;
                        int qb = seq4_to_idx(bam_seqi(seq, qidx));
                        if (qb >= 0) {
                            size_t off = static_cast<size_t>(g - iv.start0);
                            if (t_cnt[off * 4 + qb] < 65535) ++t_cnt[off * 4 + qb];
                            int bq = bam_bq_at(qual, qidx, qlen, has_qual);
                            if (mq >= 30 && bq >= 20 && t_clean_cnt[off * 4 + qb] < 65535) ++t_clean_cnt[off * 4 + qb];
                            if (bq >= 8 && mq >= 1) {
                                int rb = base_to_idx(ref[static_cast<size_t>(g - rs0)]);
                                if (rb >= 0 && qb != rb && t_hq_alt[off] < 65535) ++t_hq_alt[off];
                            }
                        }
                    }
                    rp += ln; qp += ln;
                } else if (op == BAM_CINS) {
                    int64_t anc = rp - 1;
                    if (mq >= 5 && anc >= iv.start0 && anc < iv.start0 + Lext && t_indel[anc - iv.start0] < 65535) {
                        ++t_indel[anc - iv.start0];
                    }
                    qp += ln;
                } else if (op == BAM_CDEL) {
                    int64_t anc = rp - 1;
                    if (mq >= 5 && anc >= iv.start0 && anc < iv.start0 + Lext && t_indel[anc - iv.start0] < 65535) {
                        ++t_indel[anc - iv.start0];
                    }
                    rp += ln;
                } else if (op == BAM_CSOFT_CLIP) {
                    if (ln >= kMinClipLen && mq >= 5) {
                        uint32_t nc_t = b->core.n_cigar;
                        bool is_lead = (ci == 0) || (ci == 1 && bam_cigar_op(cigar[0]) == BAM_CHARD_CLIP);
                        bool is_trail = (ci + 1 == nc_t) || (ci + 2 == nc_t && bam_cigar_op(cigar[ci + 1]) == BAM_CHARD_CLIP);
                        if (is_lead && rp >= iv.start0 && rp < iv.start0 + Lclip && t_lclip[static_cast<size_t>(rp - iv.start0)] < 65535) {
                            ++t_lclip[static_cast<size_t>(rp - iv.start0)];
                        }
                        if (is_trail && rp - 1 >= iv.start0 && rp - 1 < iv.start0 + Lext && t_rclip[static_cast<size_t>(rp - 1 - iv.start0)] < 65535) {
                            ++t_rclip[static_cast<size_t>(rp - 1 - iv.start0)];
                        }
                    }
                    if (ln >= kMinClipLen) {
                        uint32_t nc_t2 = b->core.n_cigar;
                        bool il = (ci == 0) || (ci == 1 && bam_cigar_op(cigar[0]) == BAM_CHARD_CLIP);
                        bool ir = (ci + 1 == nc_t2) || (ci + 2 == nc_t2 && bam_cigar_op(cigar[ci + 1]) == BAM_CHARD_CLIP);
                        if (il || ir) has_sv_clip = true;
                    }
                    qp += ln;
                } else if (op == BAM_CREF_SKIP) {
                    rp += ln;
                }
            }
            if (has_sv_clip && b->core.l_qseq > 0) {
                extract_sa_del_hits(b, iv.chrom.c_str(), iv.chrom.size(), sv_hits_buf);
                if (!sv_hits_buf.empty()) {
                    int mq_sp = effective_mapq_split(b);
                    const char* qn = bam_get_qname(b);
                    Hash128 qh = hash_bytes_128(qn, std::strlen(qn));
                    Hash128 mol_h = has_mi ? mih : qh;
                    uint8_t f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
                    uint8_t is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
                    uint8_t is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
                    const uint8_t* nm_tag = bam_aux_get(b, "NM");
                    int p_nm = nm_tag ? std::max(0, static_cast<int>(bam_aux2i(nm_tag))) : 0;
                    int32_t ql = b->core.l_qseq;
                    int bs = 0;
                    for (int32_t j = 0; j < ql; ++j) bs += bam_bq_at(qual, j, ql, has_qual);
                    uint8_t mbq = static_cast<uint8_t>(std::clamp(bs / ql, 0, kMaxPhredScore));
                    for (const auto& ht : sv_hits_buf) {
                        if (ht.anc < rs0 || ht.anc + 1 + ht.dlen > rs0 + rlen) continue;
                        int64_t npos = ht.anc;
                        while (npos > rs0 && ref[static_cast<size_t>(npos - rs0)] == ref[static_cast<size_t>(npos + ht.dlen - rs0)]) --npos;
                        if (npos < iv.start0 || npos >= iv.end0) continue;
                        uint8_t mq_u = static_cast<uint8_t>(std::clamp(std::min(mq_sp, ht.sa_mq), 0, kMaxSamMapq));
                        int ed = std::min(ht.q_split, std::max(0, ql - 1 - ht.q_split));
                        uint8_t nmb = bin_nm(p_nm + ht.sa_nm, std::max(1, ht.p_aln + ht.sa_aln));
                        t_sv_sa[{npos, ht.dlen}].push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi),
                            mbq, mq_u, f1r2, is_rev, bin_end(ed), bin_clip(999, false), nmb, is_r2, static_cast<uint8_t>(!has_qual)});
                    }
                }
            }
        }
    }

    if (has_normal && h.nf && h.ni) {
        int ntid = sam_hdr_name2tid(h.nh.get(), iv.chrom.c_str());
        if (ntid >= 0) {
            HtsItrPtr itr(sam_itr_queryi(h.ni.get(), ntid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.start0 + Lclip)));
            while (itr && safe_sam_itr_next(h.nf.get(), itr.get(), b) >= 0) {
                uint16_t fl = b->core.flag;
                if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                if (ch.has_umi) parse_umi_tag(b, has_mi, mih, mis);
                if (!has_mi && (fl & BAM_FDUP)) continue;
                int mq = effective_mapq(b);
                int raw_mq = std::clamp(static_cast<int>(b->core.qual), 0, kMaxSamMapq);
                if (mq >= 25 && b->core.pos >= iv.start0 && b->core.pos < iv.end0) {
                    int bi = static_cast<int>((b->core.pos - iv.start0) / kBinBp);
                    out.depth_bins[static_cast<size_t>(bi)].n_reads += 1;
                }
                int32_t qlen = b->core.l_qseq;
                if (qlen <= 0) continue;
                const uint8_t* seq = bam_get_seq(b);
                const uint8_t* qual = bam_get_qual(b);
                const bool has_qual = bam_has_qual(qual, qlen);
                const uint32_t* cigar = bam_get_cigar(b);
                int64_t rp = b->core.pos;
                int32_t qp = 0;
                for (uint32_t ci = 0; ci < b->core.n_cigar; ++ci) {
                    int op = bam_cigar_op(cigar[ci]);
                    int ln = bam_cigar_oplen(cigar[ci]);
                    if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                        int64_t k_start = std::max<int64_t>(0, iv.start0 - rp);
                        int64_t k_end = std::min<int64_t>(ln, iv.end0 - rp);
                        for (int64_t k = k_start; k < k_end; ++k) {
                            int32_t qidx = qp + static_cast<int32_t>(k);
                            if (qidx >= qlen) break;
                            int bq = bam_bq_at(qual, qidx, qlen, has_qual);
                            if (raw_mq >= 5 && (!has_qual || bq >= 10)) {
                                int qb = seq4_to_idx(bam_seqi(seq, qidx));
                                if (qb >= 0) {
                                    size_t off = static_cast<size_t>(rp + k - iv.start0);
                                    if (n_cnt[off * 4 + qb] < 65535) ++n_cnt[off * 4 + qb];
                                    if (mq >= 30 && bq >= 20 && n_clean_cnt[off * 4 + qb] < 65535) ++n_clean_cnt[off * 4 + qb];
                                }
                            }
                        }
                        rp += ln; qp += ln;
                    } else if (op == BAM_CINS) {
                        int64_t anc = rp - 1;
                        if (raw_mq >= 5 && anc >= iv.start0 && anc < iv.start0 + Lext && n_indel[anc - iv.start0] < 65535) {
                            ++n_indel[anc - iv.start0];
                        }
                        qp += ln;
                    } else if (op == BAM_CDEL) {
                        int64_t anc = rp - 1;
                        if (raw_mq >= 5 && anc >= iv.start0 && anc < iv.start0 + Lext && n_indel[anc - iv.start0] < 65535) {
                            ++n_indel[anc - iv.start0];
                        }
                        rp += ln;
                    } else if (op == BAM_CSOFT_CLIP) {
                        if (ln >= kMinClipLen && raw_mq >= 5) {
                            uint32_t nc_n = b->core.n_cigar;
                            bool is_lead = (ci == 0) || (ci == 1 && bam_cigar_op(cigar[0]) == BAM_CHARD_CLIP);
                            bool is_trail = (ci + 1 == nc_n) || (ci + 2 == nc_n && bam_cigar_op(cigar[ci + 1]) == BAM_CHARD_CLIP);
                            if (is_lead && rp >= iv.start0 && rp < iv.start0 + Lclip && n_lclip[static_cast<size_t>(rp - iv.start0)] < 65535) {
                                ++n_lclip[static_cast<size_t>(rp - iv.start0)];
                            }
                            if (is_trail && rp - 1 >= iv.start0 && rp - 1 < iv.start0 + Lext && n_rclip[static_cast<size_t>(rp - 1 - iv.start0)] < 65535) {
                                ++n_rclip[static_cast<size_t>(rp - 1 - iv.start0)];
                            }
                        }
                        qp += ln;
                    } else if (op == BAM_CREF_SKIP) {
                        rp += ln;
                    }
                }
            }
        }
    }

    // Collect candidate SNV loci, candidate indel anchors, and germline het SNPs
    std::vector<int64_t> snv_cands;
    std::vector<int64_t> ind_cands;
    std::vector<int32_t> snv_id(static_cast<size_t>(L), -1);
    std::vector<int32_t> ind_id(static_cast<size_t>(Lext), -1);
    std::vector<uint8_t> is_germ_alt(static_cast<size_t>(L), 255);

    for (int64_t off = 0; off < L; ++off) {
        int rb = base_to_idx(ref[static_cast<size_t>(iv.start0 + off - rs0)]);
        if (rb < 0) continue;
        {
            uint32_t tdp_c = t_cnt[off * 4] + t_cnt[off * 4 + 1] + t_cnt[off * 4 + 2] + t_cnt[off * 4 + 3];
            uint32_t ndp_c = has_normal ? (n_cnt[off * 4] + n_cnt[off * 4 + 1] + n_cnt[off * 4 + 2] + n_cnt[off * 4 + 3]) : 10u;
            if (tdp_c >= 5 && ndp_c >= 5) ++out.callable_bp;
            if (has_normal && ndp_c >= 12) {
                int ga = -1; uint32_t gc = 0;
                for (int a = 0; a < 4; ++a) {
                    if (a != rb && n_cnt[off * 4 + a] > gc) { gc = n_cnt[off * 4 + a]; ga = a; }
                }
                if (ga >= 0 && gc * 4 >= ndp_c) is_germ_alt[static_cast<size_t>(off)] = static_cast<uint8_t>(ga);
            }
        }
        // Germline het SNP collection for CNV/BAF (uniquely mapped, non-repeat diploid het in normal)
        if (has_normal && t_indel[off] == 0 && n_indel[off] == 0) {
            uint32_t ndp = n_clean_cnt[off * 4] + n_clean_cnt[off * 4 + 1] + n_clean_cnt[off * 4 + 2] + n_clean_cnt[off * 4 + 3];
            if (ndp >= 15) {
                uint32_t nref = n_clean_cnt[off * 4 + rb];
                int best_a = -1; uint32_t nalt = 0, noth = 0;
                for (int a = 0; a < 4; ++a) {
                    if (a == rb) continue;
                    uint32_t c = n_clean_cnt[off * 4 + a];
                    if (c > nalt) { noth += nalt; nalt = c; best_a = a; }
                    else { noth += c; }
                }
                if (best_a >= 0 && noth == 0 && nalt * 20 >= ndp * 7 && nalt * 20 <= ndp * 13 && nref >= 5
                    && tandem_repeat_bin(ref, iv.start0 + off - rs0) == 0) {
                    uint32_t tdp = t_clean_cnt[off * 4 + rb] + t_clean_cnt[off * 4 + best_a];
                    uint32_t talt = t_clean_cnt[off * 4 + best_a];
                    if (tdp >= 8) {
                        out.het_snps.push_back({iv.seg_id, iv.start0 + off,
                            static_cast<int32_t>(tdp), static_cast<int32_t>(talt),
                            static_cast<int32_t>(ndp), static_cast<int32_t>(nalt)});
                    }
                }
            }
        }
        // Candidate SNV
        if (t_hq_alt[off] >= 2) {
            uint32_t ndp = 0, nalt_max = 0;
            if (has_normal) {
                for (int a = 0; a < 4; ++a) {
                    uint32_t c = n_cnt[off * 4 + a];
                    ndp += c;
                    if (a != rb && c > nalt_max) nalt_max = c;
                }
                if (ndp >= 15 && nalt_max * 10 >= ndp * 3) continue; // clear germline
            }
            snv_id[static_cast<size_t>(off)] = static_cast<int32_t>(snv_cands.size());
            snv_cands.push_back(iv.start0 + off);
        }
    }
    for (int64_t off = 0; off < Lext; ++off) {
        if (static_cast<uint32_t>(t_indel[off]) + static_cast<uint32_t>(t_rclip[off]) >= 2u) {
            if (has_normal && off < L) {
                uint32_t ndp = n_cnt[off * 4] + n_cnt[off * 4 + 1] + n_cnt[off * 4 + 2] + n_cnt[off * 4 + 3];
                if (ndp >= 15 && n_indel[off] * 10 >= ndp * 3) continue;
            }
            ind_id[static_cast<size_t>(off)] = static_cast<int32_t>(ind_cands.size());
            ind_cands.push_back(iv.start0 + off);
        }
    }
    std::vector<int64_t> lclip_cands;
    for (int64_t off = 0; off < Lclip; ++off) {
        if (t_lclip[static_cast<size_t>(off)] >= 2) {
            lclip_cands.push_back(iv.start0 + off);
        }
    }

    if (snv_cands.empty() && ind_cands.empty() && lclip_cands.empty() && t_sv_sa.empty()) return;

    // Build merged candidate fetch list
    std::vector<int64_t> all_pos;
    all_pos.reserve(snv_cands.size() + ind_cands.size());
    all_pos.insert(all_pos.end(), snv_cands.begin(), snv_cands.end());
    all_pos.insert(all_pos.end(), ind_cands.begin(), ind_cands.end());
    std::sort(all_pos.begin(), all_pos.end());
    all_pos.erase(std::unique(all_pos.begin(), all_pos.end()), all_pos.end());

    std::vector<std::pair<int64_t, int64_t>> fetch_wins;
    if (all_pos.size() <= 160) {
        for (int64_t p : all_pos) {
            if (!fetch_wins.empty() && p <= fetch_wins.back().second + 250) {
                fetch_wins.back().second = std::max(fetch_wins.back().second, p + 1);
            } else {
                fetch_wins.emplace_back(p, p + 1);
            }
        }
    } else if (!all_pos.empty()) {
        fetch_wins.emplace_back(all_pos.front(), all_pos.back() + 1);
    }

    std::vector<std::vector<RawReadObs>> t_snv_obs(snv_cands.size());
    std::vector<std::vector<RawReadObs>> n_snv_obs(has_normal ? snv_cands.size() : 0);
    std::vector<IndelTable> ind_tables(ind_cands.size());
    std::vector<std::vector<RawReadObs>> t_ind_obs(ind_cands.size());
    std::vector<std::vector<RawReadObs>> n_ind_obs(has_normal ? ind_cands.size() : 0);

    auto collect_bam = [&](samFile* sf, sam_hdr_t* hdr, hts_idx_t* idx, bool is_tumor) {
        int qtid = sam_hdr_name2tid(hdr, iv.chrom.c_str());
        if (qtid < 0) return;
        for (const auto& w : fetch_wins) {
            HtsItrPtr itr(sam_itr_queryi(idx, qtid, static_cast<hts_pos_t>(w.first), static_cast<hts_pos_t>(w.second)));
            while (itr && safe_sam_itr_next(sf, itr.get(), b) >= 0) {
                uint16_t fl = b->core.flag;
                if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                if (ch.has_umi) parse_umi_tag(b, has_mi, mih, mis);
                if (!has_mi && (fl & BAM_FDUP)) continue;
                int64_t rstart = b->core.pos;
                int64_t rend = bam_endpos(b);
                // Restrict to candidates strictly inside current window w so adjacent wins never double-count
                int64_t lo = std::max(rstart, w.first);
                int64_t hi = std::min(rend, w.second);
                if (lo >= hi) continue;
                auto it_p = std::lower_bound(all_pos.begin(), all_pos.end(), lo);
                if (it_p == all_pos.end() || *it_p >= hi) continue;

                int32_t qlen = b->core.l_qseq;
                if (qlen <= 0) continue;
                const uint8_t* seq = bam_get_seq(b);
                const uint8_t* qual = bam_get_qual(b);
                const bool has_qual = bam_has_qual(qual, qlen);
                const uint32_t* cigar = bam_get_cigar(b);
                uint32_t nc = b->core.n_cigar;
                uint8_t mq = static_cast<uint8_t>(is_tumor ? effective_mapq(b) : std::clamp(static_cast<int>(b->core.qual), 0, kMaxSamMapq));
                uint8_t f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
                uint8_t is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
                uint8_t is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
                const char* qn = bam_get_qname(b);
                Hash128 qh = hash_bytes_128(qn, std::strlen(qn));
                Hash128 mol_h = has_mi ? mih : qh;

                // Soft-clip & direct mismatch count
                int64_t sc_left = -1, sc_right = -1;
                bool has_clip = false;
                int nm_tot = 0, aln_len = 0;
                int64_t rp = rstart;
                int32_t qp = 0;
                for (uint32_t ci = 0; ci < nc; ++ci) {
                    int op = bam_cigar_op(cigar[ci]);
                    int ln = bam_cigar_oplen(cigar[ci]);
                    if (op == BAM_CSOFT_CLIP) {
                        has_clip = true;
                        if (ci == 0) sc_left = rstart;
                        else sc_right = rp;
                        qp += ln;
                    } else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                        if (is_tumor) {
                            for (int k = 0; k < ln; ++k) {
                                if (qp + k >= qlen) break;
                                int64_t g = rp + k;
                                if (g >= rs0 && g < rs0 + rlen) {
                                    int rb = base_to_idx(ref[static_cast<size_t>(g - rs0)]);
                                    int qb = seq4_to_idx(bam_seqi(seq, qp + k));
                                    if (rb >= 0 && qb >= 0) {
                                        ++aln_len;
                                        if (rb != qb) {
                                            bool gmask = (g >= iv.start0 && g < iv.end0 && is_germ_alt[static_cast<size_t>(g - iv.start0)] == static_cast<uint8_t>(qb));
                                            if (!gmask) ++nm_tot;
                                        }
                                    }
                                }
                            }
                        }
                        rp += ln; qp += ln;
                    } else if (op == BAM_CINS) {
                        if (is_tumor) nm_tot += ln;
                        qp += ln;
                    } else if (op == BAM_CDEL) {
                        if (is_tumor) nm_tot += ln;
                        rp += ln;
                    } else if (op == BAM_CREF_SKIP) {
                        rp += ln;
                    }
                }

                // Walk CIGAR once emitting observations at candidate sites in [lo, hi)
                rp = rstart;
                qp = 0;
                auto make_obs = [&](int64_t g, int32_t qidx, int32_t allele, uint8_t bq, bool is_alt) -> RawReadObs {
                    int ed = std::min(qidx, qlen - 1 - qidx);
                    int cd = 999;
                    if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_left)));
                    if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_right)));
                    int ex_nm = std::max(0, nm_tot - (is_alt ? 1 : 0));
                    return {mol_h, qh, allele, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                            bin_end(ed), bin_clip(cd, has_clip), bin_nm(ex_nm, aln_len), is_r2, static_cast<uint8_t>(!has_qual)};
                };

                for (uint32_t ci = 0; ci < nc; ++ci) {
                    int op = bam_cigar_op(cigar[ci]);
                    int ln = bam_cigar_oplen(cigar[ci]);
                    if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                        int64_t k_s = std::max<int64_t>(0, lo - rp);
                        int64_t k_e = std::min<int64_t>(ln, hi - rp);
                        if (k_s < k_e) {
                            auto ip = std::lower_bound(it_p, all_pos.end(), rp + k_s);
                            while (ip != all_pos.end() && *ip < rp + k_e) {
                                int64_t g = *ip;
                                int32_t k = static_cast<int32_t>(g - rp);
                                int64_t off = g - iv.start0;
                                // SNV observation
                                if (off >= 0 && off < L && qp + k < qlen) {
                                    int32_t sid = snv_id[static_cast<size_t>(off)];
                                    if (sid >= 0) {
                                        int qb = seq4_to_idx(bam_seqi(seq, qp + k));
                                        if (qb >= 0) {
                                            int rb = base_to_idx(ref[static_cast<size_t>(g - rs0)]);
                                            uint8_t bq = bam_bq_at(qual, qp + k, qlen, has_qual);
                                            auto obs = make_obs(g, qp + k, qb, bq, qb != rb);
                                            if (is_tumor) t_snv_obs[static_cast<size_t>(sid)].push_back(obs);
                                            else n_snv_obs[static_cast<size_t>(sid)].push_back(obs);
                                        }
                                    }
                                }
                                // Indel anchor observation (g is anchor base; check if next CIGAR op right after g is I/D)
                                if (off >= 0 && off < Lext && qp + k < qlen) {
                                    int32_t iid = ind_id[static_cast<size_t>(off)];
                                    if (iid >= 0) {
                                        int32_t ial = 0; // ref (no indel)
                                        uint8_t bq = bam_bq_at(qual, qp + k, qlen, has_qual);
                                        bool resolved_rclip = false;
                                        int clip_mm = 0;
                                        int clip_chk = 0;
                                        if (k == ln - 1 && ci + 1 < nc) {
                                            int nop = bam_cigar_op(cigar[ci + 1]);
                                            int nln = bam_cigar_oplen(cigar[ci + 1]);
                                            if (nop == BAM_CINS && nln >= 1 && nln <= kMaxIndelLen) {
                                                if (qp + ln + nln > qlen) {
                                                    ial = -1;
                                                } else {
                                                    std::string key = "I:";
                                                    key.reserve(2 + static_cast<size_t>(nln));
                                                    int bq_sum = 0;
                                                    bool ok = true;
                                                    for (int j = 0; j < nln; ++j) {
                                                        int ib = seq4_to_idx(bam_seqi(seq, qp + ln + j));
                                                        if (ib < 0) { ok = false; break; }
                                                        key.push_back(idx_to_base(ib));
                                                        bq_sum += bam_bq_at(qual, qp + ln + j, qlen, has_qual);
                                                    }
                                                    if (ok) {
                                                        ial = ind_tables[static_cast<size_t>(iid)].intern(key);
                                                        bq = static_cast<uint8_t>(std::clamp(bq_sum / nln, 0, kMaxPhredScore));
                                                    }
                                                }
                                            } else if (nop == BAM_CDEL && nln >= 1 && nln <= kMaxIndelLen) {
                                                std::string key = "D:" + std::to_string(nln);
                                                ial = ind_tables[static_cast<size_t>(iid)].intern(key);
                                            } else if (nop == BAM_CSOFT_CLIP && nln >= kMinClipLen && mq >= 5
                                                       && (ci + 2 == nc || (ci + 3 == nc && bam_cigar_op(cigar[ci + 2]) == BAM_CHARD_CLIP))) {
                                                if (qp + ln + nln > qlen) {
                                                    ial = -1;
                                                } else {
                                                    std::string cseq(static_cast<size_t>(nln), 'N');
                                                    for (int j = 0; j < nln; ++j) {
                                                        int ib = seq4_to_idx(bam_seqi(seq, qp + ln + j));
                                                        if (ib >= 0) cseq[static_cast<size_t>(j)] = idx_to_base(ib);
                                                    }
                                                    auto hit = resolve_right_clip_indel(cseq.data(), nln, ref, (g + 1) - rs0);
                                                    if (hit.valid) {
                                                        std::string key;
                                                        int bq_len = 0;
                                                        bool ok = true;
                                                        if (hit.is_del) {
                                                            key = "D:" + std::to_string(hit.len);
                                                            bq_len = hit.checked;
                                                        } else {
                                                            for (int j = 0; j < hit.len; ++j) {
                                                                if (cseq[static_cast<size_t>(j)] == 'N') { ok = false; break; }
                                                            }
                                                            if (ok) {
                                                                key = "I:" + cseq.substr(0, static_cast<size_t>(hit.len));
                                                                bq_len = hit.len + hit.checked;
                                                            }
                                                        }
                                                        if (ok) {
                                                            ial = ind_tables[static_cast<size_t>(iid)].intern(key);
                                                            if (ial > 0 && bq_len > 0) {
                                                                int bq_sum = 0;
                                                                for (int j = 0; j < bq_len; ++j) bq_sum += bam_bq_at(qual, qp + ln + j, qlen, has_qual);
                                                                bq = static_cast<uint8_t>(std::clamp(bq_sum / bq_len, 0, 60));
                                                                resolved_rclip = true;
                                                                clip_mm = hit.checked - hit.matches;
                                                                clip_chk = hit.checked;
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                        if (ial >= 0) {
                                            int ed = std::min(qp + k, qlen - 1 - (qp + k));
                                            int cd = 999;
                                            bool eff_clip = has_clip;
                                            int ex_nm = nm_tot;
                                            int eff_aln = aln_len;
                                            if (resolved_rclip) {
                                                // The resolved right soft-clip IS the indel junction, not an unresolved clip artifact
                                                if (sc_left >= 0) cd = static_cast<int>(std::abs(g - sc_left));
                                                eff_clip = (sc_left >= 0);
                                                ex_nm = nm_tot + clip_mm;
                                                eff_aln = aln_len + clip_chk;
                                            } else {
                                                int own_len = 0;
                                                if (ial > 0 && k == ln - 1 && ci + 1 < nc) {
                                                    own_len = bam_cigar_oplen(cigar[ci + 1]);
                                                }
                                                if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_left)));
                                                if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_right)));
                                                ex_nm = std::max(0, nm_tot - own_len);
                                            }
                                            RawReadObs obs{mol_h, qh, ial, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                                                bin_end(ed), bin_clip(cd, eff_clip), bin_nm(ex_nm, eff_aln), is_r2, static_cast<uint8_t>(!has_qual)};
                                            if (is_tumor) t_ind_obs[static_cast<size_t>(iid)].push_back(obs);
                                            else n_ind_obs[static_cast<size_t>(iid)].push_back(obs);
                                        }
                                    }
                                }
                                ++ip;
                            }
                        }
                        rp += ln; qp += ln;
                    } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                        qp += ln;
                    } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                        rp += ln;
                    }
                }
            }
        }
    };

    collect_bam(h.tf.get(), h.th.get(), h.ti.get(), true);
    if (has_normal && h.nf && h.ni) {
        collect_bam(h.nf.get(), h.nh.get(), h.ni.get(), false);
    }

    auto accumulate_cov = [](LocusCounts& lc, const CollapsedObs& o, bool is_alt) {
        uint8_t qb = bin_bq(o.bq);
        uint8_t mb = bin_mq(o.mq);
        if (is_alt) {
            lc.end_alt[o.end_b]++;
            lc.clip_alt[o.clip_b]++;
            lc.bq_alt[qb]++;
            lc.mq_alt[mb]++;
            lc.nm_alt[o.nm_b]++;
            if (!o.is_duplex) {
                lc.t_ss_alt++;
                if (o.f1r2) lc.t_alt_f1r2++; else lc.t_alt_f2r1++;
                if (!o.is_rev) lc.t_alt_fwd++; else lc.t_alt_rev++;
                int qeff = std::min<int>(o.bq, o.mq);
                if (qeff < 10) { lc.k_q[0]++; lc.n_q[0]++; }
                else if (qeff < 20) { lc.k_q[1]++; lc.n_q[1]++; }
                else if (qeff < 30) { lc.k_q[2]++; lc.n_q[2]++; }
                else {
                    int bt = (qeff < 35) ? 0 : ((qeff < 40) ? 1 : 2);
                    int gi = bt * 3 + std::min<int>(o.end_b, 2);
                    if (o.f1r2) { lc.k_q3_f1r2++; lc.n_q3_f1r2++; lc.k_q3_f1_g[gi]++; lc.n_q3_f1_g[gi]++; }
                    else { lc.k_q3_f2r1++; lc.n_q3_f2r1++; lc.k_q3_f2_g[gi]++; lc.n_q3_f2_g[gi]++; }
                }
            } else {
                lc.t_k_dup++;
                lc.t_n_dup++;
            }
        } else {
            lc.end_ref[o.end_b]++;
            lc.clip_ref[o.clip_b]++;
            lc.bq_ref[qb]++;
            lc.mq_ref[mb]++;
            lc.nm_ref[o.nm_b]++;
            if (!o.is_duplex) {
                lc.t_ss_ref++;
                if (o.f1r2) lc.t_ref_f1r2++; else lc.t_ref_f2r1++;
                if (!o.is_rev) lc.t_ref_fwd++; else lc.t_ref_rev++;
                int qeff = std::min<int>(o.bq, o.mq);
                if (qeff < 10) lc.n_q[0]++;
                else if (qeff < 20) lc.n_q[1]++;
                else if (qeff < 30) lc.n_q[2]++;
                else {
                    int bt = (qeff < 35) ? 0 : ((qeff < 40) ? 1 : 2);
                    int gi = bt * 3 + std::min<int>(o.end_b, 2);
                    if (o.f1r2) { lc.n_q3_f1r2++; lc.n_q3_f1_g[gi]++; }
                    else { lc.n_q3_f2r1++; lc.n_q3_f2_g[gi]++; }
                }
            } else {
                lc.t_n_dup++;
            }
        }
    };

    LocusCollapsed t_lc, n_lc;
    // Build SNV CandidateCalls
    for (size_t sid = 0; sid < snv_cands.size(); ++sid) {
        int64_t g = snv_cands[sid];
        int rb = base_to_idx(ref[static_cast<size_t>(g - rs0)]);
        if (rb < 0) continue;
        collapse_observations(t_snv_obs[sid], 4, t_lc);
        int cnt_dup[4] = {0, 0, 0, 0};
        int cnt_all[4] = {0, 0, 0, 0};
        for (const auto& o : t_lc.obs) {
            if (o.allele >= 0 && o.allele < 4) {
                cnt_all[o.allele]++;
                if (o.is_duplex) cnt_dup[o.allele]++;
            }
        }
        int best_a = -1;
        for (int a = 0; a < 4; ++a) {
            if (a == rb) continue;
            if (best_a < 0 || cnt_dup[a] > cnt_dup[best_a]
                || (cnt_dup[a] == cnt_dup[best_a] && cnt_all[a] > cnt_all[best_a])) {
                best_a = a;
            }
        }
        if (best_a < 0 || cnt_all[best_a] < 2) continue;

        LocusCounts lc;
        lc.is_indel = false;
        lc.has_normal = has_normal;
        lc.ref_idx = rb;
        lc.alt_idx = best_a;
        lc.hplen = homopolymer_len(ref, g - rs0);
        lc.rep_bin = tandem_repeat_bin(ref, g - rs0);
        lc.t_n_dup_tot = t_lc.n_dup_tot;
        for (int32_t da : t_lc.disc_alleles) {
            if (da == best_a) lc.t_k_disc++;
        }

        // Collapse normal
        int n_all[4] = {0, 0, 0, 0};
        if (has_normal) {
            collapse_observations(n_snv_obs[sid], 4, n_lc);
            for (const auto& o : n_lc.obs) {
                if (o.allele >= 0 && o.allele < 4 && (o.is_duplex || ((o.no_qual || o.bq >= kMinNormalSnvBq) && o.mq >= 5))) n_all[o.allele]++;
            }
            lc.n_dp = n_all[0] + n_all[1] + n_all[2] + n_all[3];
            lc.n_alt = n_all[best_a];
        }
        for (const auto& o : t_lc.obs) {
            if (o.allele == best_a) accumulate_cov(lc, o, true);
            else if (o.allele == rb) accumulate_cov(lc, o, false);
            else if (o.allele >= 0 && o.allele < 4) {
                // Exclude germline-present 3rd allele from multiallelic noise count
                bool is_germ_other = has_normal && lc.n_dp >= 10 && n_all[o.allele] * 5 >= lc.n_dp;
                if (!is_germ_other && o.bq >= 20 && o.mq >= 20) lc.t_other_alt++;
            }
        }

        CandidateCall cc;
        cc.chrom = iv.chrom;
        cc.pos0 = g;
        cc.seg_id = iv.seg_id;
        cc.ref = std::string(1, idx_to_base(rb));
        cc.alt = std::string(1, idx_to_base(best_a));
        cc.counts = lc;
        out.candidates.push_back(std::move(cc));
    }

    // Build normalized Indel CandidateCalls (deduplicated by (norm_pos0, ref, alt))
    struct NormIndelKey {
        int64_t pos0;
        std::string ref;
        std::string alt;
        bool operator<(const NormIndelKey& o) const {
            if (pos0 != o.pos0) return pos0 < o.pos0;
            if (ref != o.ref) return ref < o.ref;
            return alt < o.alt;
        }
    };
    struct NormIndelRaw {
        bool is_del = false;
        bool has_ref_obs = false;
        int32_t t_alt_raw = 0;
        int32_t n_nearby_indel = 0;
        int32_t t_other_alt = 0;
        std::vector<RawReadObs> t_obs; // 0=ref, 1=this alt, 2=other alt allele
        std::vector<RawReadObs> n_obs;
    };
    auto make_norm_key = [&](int64_t anc, bool is_del, int dlen, const std::string& iseq, NormIndelKey& nk) -> bool {
        if (anc < rs0 || anc >= rs0 + rlen) return false;
        int64_t npos = anc;
        std::string ra, aa;
        if (is_del) {
            if (dlen < 1 || dlen > kMaxIndelLen || anc + 1 + dlen > rs0 + rlen) return false;
            ra = ref.substr(static_cast<size_t>(anc - rs0), static_cast<size_t>(1 + dlen));
            aa = ref.substr(static_cast<size_t>(anc - rs0), 1);
        } else {
            if (iseq.empty() || static_cast<int>(iseq.size()) > kMaxIndelLen) return false;
            ra = ref.substr(static_cast<size_t>(anc - rs0), 1);
            aa = ra + iseq;
        }
        for (char c : ra) if (base_to_idx(c) < 0) return false;
        for (char c : aa) if (base_to_idx(c) < 0) return false;
        if (ra == aa) return false;
        normalize_indel(ref, rs0, npos, ra, aa);
        if (npos < iv.start0 || npos >= iv.end0) return false; // owned by adjacent chunk!
        nk = {npos, std::move(ra), std::move(aa)};
        return true;
    };
    auto nearby_n_indel = [&](int64_t p0) -> int32_t {
        if (!has_normal) return 0;
        int32_t mx = 0;
        int64_t off = p0 - iv.start0;
        for (int d = -3; d <= 3; ++d) {
            if (off + d >= 0 && off + d < Lext) {
                mx = std::max<int32_t>(mx, static_cast<int32_t>(n_indel[static_cast<size_t>(off + d)]));
            }
        }
        return mx;
    };
    auto dedup_read_obs = [](std::vector<RawReadObs>& v) {
        if (v.size() <= 1) return;
        auto prio = [](int32_t a) noexcept -> int { return (a == 1) ? 0 : ((a == 2) ? 1 : 2); };
        std::sort(v.begin(), v.end(), [&](const RawReadObs& a, const RawReadObs& b_o) {
            if (a.has_mi != b_o.has_mi) return a.has_mi < b_o.has_mi;
            if (a.mol_h != b_o.mol_h) return a.mol_h < b_o.mol_h;
            if (a.mi_strand != b_o.mi_strand) return a.mi_strand < b_o.mi_strand;
            if (a.qh != b_o.qh) return a.qh < b_o.qh;
            if (a.is_r2 != b_o.is_r2) return a.is_r2 < b_o.is_r2;
            return prio(a.allele) < prio(b_o.allele);
        });
        size_t w = 1;
        for (size_t i = 1; i < v.size(); ++i) {
            const auto& p = v[w - 1];
            const auto& c = v[i];
            if (c.has_mi == p.has_mi && c.mol_h == p.mol_h && c.mi_strand == p.mi_strand
                && c.qh == p.qh && c.is_r2 == p.is_r2) {
                continue; // same physical read: keep alt (1) over other (2) over ref (0)
            }
            v[w++] = c;
        }
        v.resize(w);
    };
    // Helper to build read-level mismatch/clip metadata for targeted soft-clip/anchor queries
    auto build_read_meta = [&](const bam1_t* rb, bool is_tumor, bool& has_mi, Hash128& mih, uint8_t& mis,
                               Hash128& qh, Hash128& mol_h, uint8_t& mq, uint8_t& f1r2, uint8_t& is_rev, uint8_t& is_r2,
                               int64_t& sc_left, int64_t& sc_right, bool& has_clip, int& nm_tot, int& aln_len) {
        uint16_t fl = rb->core.flag;
        has_mi = false; mih = {}; mis = 0;
        if (ch.has_umi) parse_umi_tag(rb, has_mi, mih, mis);
        mq = static_cast<uint8_t>(is_tumor ? effective_mapq(rb) : std::clamp(static_cast<int>(rb->core.qual), 0, 254));
        f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
        is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
        is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
        const char* qn = bam_get_qname(rb);
        qh = hash_bytes_128(qn, std::strlen(qn));
        mol_h = has_mi ? mih : qh;
        sc_left = -1; sc_right = -1; has_clip = false; nm_tot = 0; aln_len = 0;
        const uint8_t* seq = bam_get_seq(rb);
        const int32_t qlen_m = rb->core.l_qseq;
        const uint32_t* cig = bam_get_cigar(rb);
        uint32_t nc = rb->core.n_cigar;
        int64_t rp = rb->core.pos;
        int32_t qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            int op = bam_cigar_op(cig[ci]);
            int ln = bam_cigar_oplen(cig[ci]);
            if (op == BAM_CSOFT_CLIP) {
                has_clip = true;
                if (ci == 0) sc_left = rb->core.pos;
                else sc_right = rp;
                qp += ln;
            } else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                if (is_tumor && qlen_m > 0) {
                    for (int k = 0; k < ln; ++k) {
                        if (qp + k >= qlen_m) break;
                        int64_t g = rp + k;
                        if (g >= rs0 && g < rs0 + rlen) {
                            int rbi = base_to_idx(ref[static_cast<size_t>(g - rs0)]);
                            int qbi = seq4_to_idx(bam_seqi(seq, qp + k));
                            if (rbi >= 0 && qbi >= 0) {
                                ++aln_len;
                                if (rbi != qbi) {
                                    bool gmask = (g >= iv.start0 && g < iv.end0 && is_germ_alt[static_cast<size_t>(g - iv.start0)] == static_cast<uint8_t>(qbi));
                                    if (!gmask) ++nm_tot;
                                }
                            }
                        }
                    }
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                if (is_tumor) nm_tot += ln;
                qp += ln;
            } else if (op == BAM_CDEL) {
                if (is_tumor) nm_tot += ln;
                rp += ln;
            } else if (op == BAM_CREF_SKIP) {
                rp += ln;
            }
        }
    };

    std::map<NormIndelKey, LocusCounts> norm_indels;
    std::map<NormIndelKey, NormIndelRaw> raw_indels; // only for |idiff| >= kMinClipIndelLen (split-read mergeable)
    // 1. Ingest Pass-2 ind_cands: collapse short indels (< kMinClipIndelLen) once per anchor (fast path),
    //    and collect >= kMinClipIndelLen indels into raw_indels for cross-breakpoint split-read deduplication.
    for (size_t iid = 0; iid < ind_cands.size(); ++iid) {
        const auto& tbl = ind_tables[iid];
        if (tbl.keys.empty()) continue;
        int64_t anc = ind_cands[iid];
        if (anc < rs0 || anc >= rs0 + rlen) continue;
        int n_al = static_cast<int>(tbl.keys.size()) + 1;

        std::vector<int> t_raw_cnt(static_cast<size_t>(n_al), 0);
        for (const auto& o : t_ind_obs[iid]) {
            if (o.allele >= 0 && o.allele < n_al) ++t_raw_cnt[static_cast<size_t>(o.allele)];
        }
        bool has_short = false;
        bool has_long = false;
        for (int a = 1; a < n_al; ++a) {
            if (t_raw_cnt[static_cast<size_t>(a)] < 1) continue;
            const std::string& key = tbl.keys[static_cast<size_t>(a - 1)];
            int idiff_a = (key[0] == 'D') ? std::stoi(key.substr(2)) : static_cast<int>(key.size() - 2);
            if (idiff_a < kMinClipIndelLen) {
                if (t_raw_cnt[static_cast<size_t>(a)] >= 2) has_short = true;
            } else {
                has_long = true;
            }
        }
        if (!has_short && !has_long) continue;

        int32_t n_near_anc = nearby_n_indel(anc);
        if (has_short) {
            collapse_observations(t_ind_obs[iid], n_al, t_lc);
            std::vector<int> n_al_cnt;
            int n_dp_loc = 0;
            int n_any_ind = n_near_anc;
            if (has_normal) {
                collapse_observations(n_ind_obs[iid], n_al, n_lc);
                n_al_cnt.assign(static_cast<size_t>(n_al), 0);
                int n_nonref = 0;
                for (const auto& o : n_lc.obs) {
                    if (o.allele >= 0 && o.allele < n_al) {
                        n_al_cnt[static_cast<size_t>(o.allele)]++;
                        n_dp_loc++;
                        if (o.allele > 0) ++n_nonref;
                    }
                }
                n_any_ind = std::max(n_any_ind, n_nonref);
            }
            std::vector<int> t_al_cnt(static_cast<size_t>(n_al), 0);
            for (const auto& o : t_lc.obs) {
                if (o.allele >= 0 && o.allele < n_al) t_al_cnt[static_cast<size_t>(o.allele)]++;
            }
            int tot_alt_ind = 0;
            for (int a = 1; a < n_al; ++a) tot_alt_ind += t_al_cnt[static_cast<size_t>(a)];
            for (int a = 1; a < n_al; ++a) {
                if (t_al_cnt[static_cast<size_t>(a)] < 2) continue;
                const std::string& key = tbl.keys[static_cast<size_t>(a - 1)];
                bool is_del = (key[0] == 'D');
                int dlen = is_del ? std::stoi(key.substr(2)) : 0;
                std::string iseq = is_del ? std::string{} : key.substr(2);
                int idiff_a = is_del ? dlen : static_cast<int>(iseq.size());
                if (idiff_a >= kMinClipIndelLen) continue;
                NormIndelKey nk;
                if (!make_norm_key(anc, is_del, dlen, iseq, nk)) continue;
                auto& lc = norm_indels[nk];
                bool first = (lc.t_ss_alt + lc.t_k_dup == 0);
                if (first) {
                    lc.is_indel = true;
                    lc.is_del = is_del;
                    lc.has_normal = has_normal;
                    lc.hplen = homopolymer_len(ref, nk.pos0 - rs0);
                    lc.rep_bin = tandem_repeat_bin(ref, nk.pos0 - rs0, 4);
                    lc.indel_len = std::max(1, std::abs(static_cast<int>(nk.alt.size()) - static_cast<int>(nk.ref.size())));
                    lc.t_n_dup_tot = t_lc.n_dup_tot;
                    lc.n_dp = n_dp_loc;
                    lc.n_alt = has_normal ? n_al_cnt[static_cast<size_t>(a)] : 0;
                    lc.n_nearby_indel = n_any_ind;
                    lc.t_other_alt = std::max(0, tot_alt_ind - t_al_cnt[static_cast<size_t>(a)]);
                    for (const auto& o : t_lc.obs) {
                        if (o.allele == a) accumulate_cov(lc, o, true);
                        else if (o.allele == 0) accumulate_cov(lc, o, false);
                    }
                } else {
                    for (const auto& o : t_lc.obs) {
                        if (o.allele == a) accumulate_cov(lc, o, true);
                    }
                    if (has_normal) lc.n_alt += n_al_cnt[static_cast<size_t>(a)];
                }
            }
        }
        if (has_long) {
            for (int a = 1; a < n_al; ++a) {
                if (t_raw_cnt[static_cast<size_t>(a)] < 1) continue;
                const std::string& key = tbl.keys[static_cast<size_t>(a - 1)];
                bool is_del = (key[0] == 'D');
                int dlen = is_del ? std::stoi(key.substr(2)) : 0;
                std::string iseq = is_del ? std::string{} : key.substr(2);
                int idiff_a = is_del ? dlen : static_cast<int>(iseq.size());
                if (idiff_a < kMinClipIndelLen) continue;
                NormIndelKey nk;
                if (!make_norm_key(anc, is_del, dlen, iseq, nk)) continue;
                auto& ri = raw_indels[nk];
                ri.is_del = is_del;
                ri.t_alt_raw += t_raw_cnt[static_cast<size_t>(a)];
                ri.n_nearby_indel = std::max(ri.n_nearby_indel, std::max(n_near_anc, nearby_n_indel(nk.pos0)));
                int64_t noff = nk.pos0 - iv.start0;
                bool canon_in_cands = (noff >= 0 && noff < Lext && ind_id[static_cast<size_t>(noff)] >= 0);
                bool copy_ref = !ri.has_ref_obs && (anc == nk.pos0 || !canon_in_cands);
                if (copy_ref) ri.has_ref_obs = true;
                for (const auto& o : t_ind_obs[iid]) {
                    if (o.allele == a) {
                        RawReadObs c = o; c.allele = 1; ri.t_obs.push_back(c);
                    } else if (copy_ref && o.allele == 0) {
                        ri.t_obs.push_back(o);
                    } else if (copy_ref && o.allele > 0) {
                        RawReadObs c = o; c.allele = 2; ri.t_obs.push_back(c);
                    }
                }
                if (has_normal) {
                    for (const auto& o : n_ind_obs[iid]) {
                        if (o.allele == a) {
                            RawReadObs c = o; c.allele = 1; ri.n_obs.push_back(c);
                        } else if (copy_ref && o.allele == 0) {
                            ri.n_obs.push_back(o);
                        } else if (copy_ref && o.allele > 0) {
                            RawReadObs c = o; c.allele = 2; ri.n_obs.push_back(c);
                        }
                    }
                }
            }
        }
    }

    // 2. Discover deletions/insertions anchored by leading (left) soft-clip clusters in tumor
    if (!lclip_cands.empty()) {
        std::vector<std::pair<int64_t, int64_t>> lc_wins;
        if (lclip_cands.size() <= 160) {
            for (int64_t p : lclip_cands) {
                if (!lc_wins.empty() && p <= lc_wins.back().second + 250) {
                    lc_wins.back().second = std::max(lc_wins.back().second, p + 1);
                } else {
                    lc_wins.emplace_back(p, p + 1);
                }
            }
        } else {
            lc_wins.emplace_back(lclip_cands.front(), lclip_cands.back() + 1);
        }
        auto scan_lclips = [&](samFile* sf, sam_hdr_t* hdr, hts_idx_t* idx, bool is_tumor,
                               const std::vector<std::pair<int64_t, int64_t>>& wins) {
            int qtid = sam_hdr_name2tid(hdr, iv.chrom.c_str());
            if (qtid < 0) return;
            for (const auto& w : wins) {
                HtsItrPtr it(sam_itr_queryi(idx, qtid, static_cast<hts_pos_t>(w.first), static_cast<hts_pos_t>(w.second)));
                while (it && safe_sam_itr_next(sf, it.get(), b) >= 0) {
                    uint16_t fl = b->core.flag;
                    if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                    bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                    if (ch.has_umi) parse_umi_tag(b, has_mi, mih, mis);
                    if (!has_mi && (fl & BAM_FDUP)) continue;
                    int64_t rstart = b->core.pos;
                    if (rstart < w.first || rstart >= w.second) continue;
                    if (!std::binary_search(lclip_cands.begin(), lclip_cands.end(), rstart)) continue;
                    int mq_i = is_tumor ? effective_mapq(b) : normal_raw_mapq(b);
                    if (mq_i < 5) continue;
                    const uint32_t* cig = bam_get_cigar(b);
                    uint32_t nc = b->core.n_cigar;
                    if (nc == 0) continue;
                    uint32_t sc_ci = (bam_cigar_op(cig[0]) == BAM_CHARD_CLIP && nc > 1) ? 1u : 0u;
                    if (bam_cigar_op(cig[sc_ci]) != BAM_CSOFT_CLIP) continue;
                    int slen = bam_cigar_oplen(cig[sc_ci]);
                    if (slen < kMinClipLen) continue;
                    const uint8_t* seq = bam_get_seq(b);
                    const uint8_t* qual = bam_get_qual(b);
                    const int32_t qlen = b->core.l_qseq;
                    if (qlen < slen) continue;
                    const bool has_qual = bam_has_qual(qual, qlen);
                    std::string cseq(static_cast<size_t>(slen), 'N');
                    for (int j = 0; j < slen; ++j) {
                        int ib = seq4_to_idx(bam_seqi(seq, j));
                        if (ib >= 0) cseq[static_cast<size_t>(j)] = idx_to_base(ib);
                    }
                    auto hit = resolve_left_clip_indel(cseq.data(), slen, ref, rstart - rs0);
                    if (!hit.valid) continue;
                    int64_t anc = hit.is_del ? (rstart - hit.len - 1) : (rstart - 1);
                    std::string iseq = hit.is_del ? std::string{} : cseq.substr(static_cast<size_t>(slen - hit.len), static_cast<size_t>(hit.len));
                    NormIndelKey nk;
                    if (!make_norm_key(anc, hit.is_del, hit.is_del ? hit.len : 0, iseq, nk)) continue;
                    if (!is_tumor && raw_indels.find(nk) == raw_indels.end()) continue;
                    Hash128 qh{}, mol_h{}; uint8_t mq = 0, f1r2 = 0, is_rev = 0, is_r2 = 0;
                    int64_t sc_left = -1, sc_right = -1; bool has_clip = false; int nm_tot = 0, aln_len = 0;
                    build_read_meta(b, is_tumor, has_mi, mih, mis, qh, mol_h, mq, f1r2, is_rev, is_r2, sc_left, sc_right, has_clip, nm_tot, aln_len);
                    int bq_start = hit.is_del ? (slen - hit.checked) : (slen - hit.len - hit.checked);
                    int bq_end = slen;
                    int bq_sum = 0;
                    for (int j = std::max(0, bq_start); j < bq_end; ++j) bq_sum += bam_bq_at(qual, j, qlen, has_qual);
                    int bq_cnt = std::max(1, bq_end - std::max(0, bq_start));
                    uint8_t bq = static_cast<uint8_t>(std::clamp(bq_sum / bq_cnt, 0, 60));
                    int qidx = slen;
                    int ed = std::min(qidx, std::max(0, qlen - 1 - qidx));
                    // Resolved left soft-clip IS the indel junction, not an unresolved clip artifact
                    int cd = (sc_right >= 0) ? static_cast<int>(std::abs(rstart - sc_right)) : 999;
                    bool eff_clip = (sc_right >= 0);
                    int ex_nm = nm_tot + (hit.checked - hit.matches);
                    RawReadObs obs{mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                        bin_end(ed), bin_clip(cd, eff_clip), bin_nm(ex_nm, aln_len + hit.checked), is_r2, static_cast<uint8_t>(!has_qual)};
                    auto& ri = raw_indels[nk];
                    ri.is_del = hit.is_del;
                    if (is_tumor) {
                        ri.t_alt_raw += 1;
                        ri.n_nearby_indel = std::max(ri.n_nearby_indel, nearby_n_indel(nk.pos0));
                        ri.t_obs.push_back(obs);
                    } else {
                        ri.n_obs.push_back(obs);
                    }
                }
            }
        };
        scan_lclips(h.tf.get(), h.th.get(), h.ti.get(), true, lc_wins);
        if (has_normal && h.nf && h.ni && !raw_indels.empty()) {
            // Only query normal windows that sit near a tumor-discovered indel
            std::vector<std::pair<int64_t, int64_t>> n_lc_wins;
            for (const auto& w : lc_wins) {
                bool needed = false;
                for (const auto& kv : raw_indels) {
                    int64_t rb_end = kv.first.pos0 + static_cast<int64_t>(kv.first.ref.size());
                    if (rb_end + kMaxIndelLen >= w.first && kv.first.pos0 <= w.second + 16) { needed = true; break; }
                }
                if (needed) n_lc_wins.push_back(w);
            }
            if (!n_lc_wins.empty()) scan_lclips(h.nf.get(), h.nh.get(), h.ni.get(), false, n_lc_wins);
        }
    }

    // 3-4. Batched single-pass augmentation of split-read and canonical-anchor evidence for |idiff| >= kMinClipIndelLen
    if (!raw_indels.empty()) {
        struct AugTask {
            const NormIndelKey* nk = nullptr;
            NormIndelRaw* ri = nullptr;
            int idiff = 0;
            int mhom = 0;
            bool need_ref = false;
            bool do_left = false;
            bool need_cigar = false;
            bool do_right = false;
            int64_t rbp_lo = 0;
            int64_t rbp_hi = 0;
            int t_alt_cnt = 0;
            int t_oth_cnt = 0;
            int32_t t_n_dup_tot = 0;
            bool keep = false;
            std::vector<CollapsedObs> t_collapsed;
        };
        auto has_unseen_clip = [](const std::vector<uint16_t>& cnt, int64_t base, int64_t lo, int64_t hi,
                                  const auto& already_seen) -> bool {
            int64_t sz = static_cast<int64_t>(cnt.size());
            for (int64_t p = lo; p <= hi; ++p) {
                int64_t o = p - base;
                if (o >= 0 && o < sz && cnt[static_cast<size_t>(o)] > 0 && !already_seen(p, o)) return true;
            }
            return false;
        };
        auto seen_ind = [&](int64_t, int64_t o) { return ind_id[static_cast<size_t>(o)] >= 0; };
        auto seen_lc = [&](int64_t p, int64_t) { return std::binary_search(lclip_cands.begin(), lclip_cands.end(), p); };

        std::vector<AugTask> tasks;
        tasks.reserve(raw_indels.size());
        std::vector<AugTask*> t_batch;
        for (auto& kv : raw_indels) {
            const auto& nk = kv.first;
            auto& ri = kv.second;
            if (ri.t_alt_raw < 1) continue;
            int idiff = std::abs(static_cast<int>(nk.alt.size()) - static_cast<int>(nk.ref.size()));
            bool need_ref = !ri.has_ref_obs;
            int64_t noff = nk.pos0 - iv.start0;
            if (need_ref && noff >= 0 && noff < Lext && ind_id[static_cast<size_t>(noff)] >= 0) {
                size_t ciid = static_cast<size_t>(ind_id[static_cast<size_t>(noff)]);
                for (const auto& o : t_ind_obs[ciid]) {
                    if (o.allele == 0) ri.t_obs.push_back(o);
                    else if (o.allele > 0) { RawReadObs c = o; c.allele = 2; ri.t_obs.push_back(c); }
                }
                if (has_normal) {
                    const std::string target_key = ri.is_del ? ("D:" + std::to_string(idiff)) : ("I:" + nk.alt.substr(1));
                    const auto& ctbl = ind_tables[ciid];
                    for (const auto& o : n_ind_obs[ciid]) {
                        if (o.allele == 0) ri.n_obs.push_back(o);
                        else if (o.allele > 0 && static_cast<size_t>(o.allele - 1) < ctbl.keys.size()) {
                            RawReadObs c = o;
                            c.allele = (ctbl.keys[static_cast<size_t>(o.allele - 1)] == target_key) ? 1 : 2;
                            ri.n_obs.push_back(c);
                        }
                    }
                }
                need_ref = false;
                ri.has_ref_obs = true;
            }
            int mhom = 0;
            if (ri.is_del) {
                while (mhom < idiff && nk.pos0 + 1 >= rs0 && nk.pos0 + 1 + mhom + idiff < rs0 + rlen
                       && ref[static_cast<size_t>(nk.pos0 + 1 + mhom - rs0)] == ref[static_cast<size_t>(nk.pos0 + 1 + idiff + mhom - rs0)]) {
                    ++mhom;
                }
            } else if (!ri.is_del && idiff > 0 && nk.alt.size() >= static_cast<size_t>(idiff) + 1) {
                const size_t isz = static_cast<size_t>(idiff);
                while (mhom < idiff && nk.pos0 + 1 >= rs0 && nk.pos0 + 1 + mhom < rs0 + rlen
                       && ref[static_cast<size_t>(nk.pos0 + 1 + mhom - rs0)] == nk.alt[1 + (static_cast<size_t>(mhom) % isz)]) {
                    ++mhom;
                }
            }
            const bool allow_split = ri.is_del || (idiff >= kMinClipIndelLen);
            const int64_t rbp_lo = ri.is_del ? (nk.pos0 + idiff + 1) : (nk.pos0 + 1);
            const int64_t rbp_hi = rbp_lo + mhom;
            bool t_has_rc = allow_split && has_unseen_clip(t_rclip, iv.start0, nk.pos0, nk.pos0 + mhom, seen_ind);
            bool t_has_lc = allow_split && has_unseen_clip(t_lclip, iv.start0, rbp_lo, rbp_hi, seen_lc);
            bool t_has_lone_ind = (noff >= 0 && noff < Lext && t_indel[static_cast<size_t>(noff)] > 0 && ind_id[static_cast<size_t>(noff)] < 0);
            if (ri.t_alt_raw == 1 && !t_has_rc && !t_has_lc && !t_has_lone_ind) continue;
            AugTask tk;
            tk.nk = &nk;
            tk.ri = &ri;
            tk.idiff = idiff;
            tk.mhom = mhom;
            tk.need_ref = need_ref;
            tk.do_left = need_ref || t_has_rc || t_has_lone_ind;
            tk.need_cigar = t_has_lone_ind;
            tk.do_right = t_has_lc;
            tk.rbp_lo = rbp_lo;
            tk.rbp_hi = rbp_hi;
            tasks.push_back(tk);
        }
        for (auto& tk : tasks) {
            if (tk.do_left || tk.do_right) t_batch.push_back(&tk);
        }

        auto run_aug_batch = [&](samFile* sf, sam_hdr_t* hdr, hts_idx_t* idx, bool is_tumor, const std::vector<AugTask*>& batch) {
            if (batch.empty() || !sf || !hdr || !idx) return;
            int qtid = sam_hdr_name2tid(hdr, iv.chrom.c_str());
            if (qtid < 0) return;
            std::vector<AugTask*> ltasks, rtasks;
            std::vector<std::pair<int64_t, int64_t>> raw_wins;
            int max_lmhom = 0, max_rmhom = 0;
            for (AugTask* tk : batch) {
                if (tk->do_left) {
                    ltasks.push_back(tk);
                    max_lmhom = std::max(max_lmhom, tk->mhom);
                    raw_wins.emplace_back(tk->nk->pos0, tk->nk->pos0 + tk->mhom + 1);
                }
                if (tk->do_right) {
                    rtasks.push_back(tk);
                    max_rmhom = std::max(max_rmhom, tk->mhom);
                    raw_wins.emplace_back(tk->rbp_lo, tk->rbp_hi + 1);
                }
            }
            if (raw_wins.empty()) return;
            std::sort(ltasks.begin(), ltasks.end(), [](const AugTask* a, const AugTask* c) { return a->nk->pos0 < c->nk->pos0; });
            std::sort(rtasks.begin(), rtasks.end(), [](const AugTask* a, const AugTask* c) { return a->rbp_lo < c->rbp_lo; });
            std::sort(raw_wins.begin(), raw_wins.end());
            std::vector<std::pair<int64_t, int64_t>> wins;
            for (const auto& rw : raw_wins) {
                if (!wins.empty() && rw.first <= wins.back().second + 500) {
                    wins.back().second = std::max(wins.back().second, rw.second);
                } else {
                    wins.push_back(rw);
                }
            }
            if (wins.size() > 32) {
                int64_t lo = wins.front().first, hi = wins.back().second;
                wins.assign({{lo, hi}});
            }

            std::string cseq;
            for (const auto& w : wins) {
                HtsItrPtr it(sam_itr_queryi(idx, qtid, static_cast<hts_pos_t>(w.first), static_cast<hts_pos_t>(w.second)));
                while (it && safe_sam_itr_next(sf, it.get(), b) >= 0) {
                    uint16_t fl = b->core.flag;
                    if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                    bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                    if (ch.has_umi) parse_umi_tag(b, has_mi, mih, mis);
                    if (!has_mi && (fl & BAM_FDUP)) continue;
                    int32_t qlen = b->core.l_qseq;
                    uint32_t nc = b->core.n_cigar;
                    if (qlen <= 0 || nc == 0) continue;
                    int64_t rstart = b->core.pos;
                    int64_t rend = bam_endpos(b);

                    // Quick range lookups on sorted left/right tasks
                    auto lit = std::lower_bound(ltasks.begin(), ltasks.end(), rstart - max_lmhom,
                        [](const AugTask* tk, int64_t v) { return tk->nk->pos0 < v; });
                    bool any_left = (lit != ltasks.end() && (*lit)->nk->pos0 < rend);

                    const uint32_t* cig = bam_get_cigar(b);
                    uint32_t lsc_ci = (bam_cigar_op(cig[0]) == BAM_CHARD_CLIP && nc > 1) ? 1u : 0u;
                    int lead_slen = (bam_cigar_op(cig[lsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[lsc_ci])) : 0;
                    uint32_t rsc_ci = (bam_cigar_op(cig[nc - 1]) == BAM_CHARD_CLIP && nc > 1) ? (nc - 2u) : (nc - 1u);
                    int trail_slen = (bam_cigar_op(cig[rsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[rsc_ci])) : 0;

                    auto rit = (lead_slen >= kMinClipLen && !rtasks.empty())
                        ? std::lower_bound(rtasks.begin(), rtasks.end(), rstart - max_rmhom,
                            [](const AugTask* tk, int64_t v) { return tk->rbp_lo < v; })
                        : rtasks.end();
                    bool any_right = (rit != rtasks.end() && (*rit)->rbp_lo <= rstart);
                    if (!any_left && !any_right) continue;

                    // Lazy per-read metadata and soft-clip resolution (computed at most once per read)
                    bool meta_ready = false;
                    Hash128 qh{}, mol_h{}; uint8_t mq = 0, f1r2 = 0, is_rev = 0, is_r2 = 0;
                    int64_t sc_left = -1, sc_right = -1; bool has_clip = false; int nm_tot = 0, aln_len = 0;
                    auto ensure_meta = [&]() {
                        if (!meta_ready) {
                            build_read_meta(b, is_tumor, has_mi, mih, mis, qh, mol_h, mq, f1r2, is_rev, is_r2, sc_left, sc_right, has_clip, nm_tot, aln_len);
                            meta_ready = true;
                        }
                    };
                    const uint8_t* seq = bam_get_seq(b);
                    const uint8_t* qual = bam_get_qual(b);
                    const bool has_qual = bam_has_qual(qual, qlen);
                    int mq_cached = -1;
                    auto get_mq = [&]() -> int {
                        if (mq_cached < 0) mq_cached = is_tumor ? effective_mapq(b) : std::clamp(static_cast<int>(b->core.qual), 0, 254);
                        return mq_cached;
                    };

                    if (any_right && get_mq() >= 5 && qlen >= lead_slen) {
                        bool lhit_done = false;
                        ClipIndelHit lhit{};
                        NormIndelKey lhit_nk{};
                        bool lhit_ok = false;
                        for (auto it2 = rit; it2 != rtasks.end() && (*it2)->rbp_lo <= rstart; ++it2) {
                            AugTask* tk = *it2;
                            if (rstart < tk->rbp_lo || rstart > tk->rbp_hi) continue;
                            if (!lhit_done) {
                                lhit_done = true;
                                cseq.assign(static_cast<size_t>(lead_slen), 'N');
                                for (int j = 0; j < lead_slen; ++j) {
                                    int ib = seq4_to_idx(bam_seqi(seq, j));
                                    if (ib >= 0) cseq[static_cast<size_t>(j)] = idx_to_base(ib);
                                }
                                lhit = resolve_left_clip_indel(cseq.data(), lead_slen, ref, rstart - rs0);
                                if (lhit.valid && lhit.checked >= 0) {
                                    const bool bounds_ok = lhit.is_del
                                        ? (lhit.checked <= lead_slen)
                                        : (lhit.len > 0 && lhit.len <= lead_slen && lhit.len + lhit.checked <= lead_slen);
                                    if (bounds_ok) {
                                        int64_t lanc = lhit.is_del ? (rstart - lhit.len - 1) : (rstart - 1);
                                        std::string liseq = lhit.is_del
                                            ? std::string{}
                                            : cseq.substr(static_cast<size_t>(lead_slen - lhit.len), static_cast<size_t>(lhit.len));
                                        lhit_ok = make_norm_key(lanc, lhit.is_del, lhit.is_del ? lhit.len : 0, liseq, lhit_nk);
                                    }
                                }
                            }
                            if (!lhit_ok || lhit.is_del != tk->ri->is_del || lhit.len != tk->idiff) continue;
                            if (lhit_nk.pos0 != tk->nk->pos0 || lhit_nk.ref != tk->nk->ref || lhit_nk.alt != tk->nk->alt) continue;
                            ensure_meta();
                            int bq_start = lhit.is_del ? (lead_slen - lhit.checked) : (lead_slen - lhit.len - lhit.checked);
                            int bqs = 0;
                            for (int j = bq_start; j < lead_slen; ++j) bqs += bam_bq_at(qual, j, qlen, has_qual);
                            int bq_cnt = std::max(1, lead_slen - bq_start);
                            uint8_t bq = static_cast<uint8_t>(std::clamp(bqs / bq_cnt, 0, 60));
                            int ed = std::min(lead_slen, std::max(0, qlen - 1 - lead_slen));
                            int cd = (sc_right >= 0) ? static_cast<int>(std::abs(rstart - sc_right)) : 999;
                            auto& dst = is_tumor ? tk->ri->t_obs : tk->ri->n_obs;
                            dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                                bin_end(ed), bin_clip(cd, sc_right >= 0), bin_nm(nm_tot + (lhit.checked - lhit.matches), aln_len + lhit.checked), is_r2, static_cast<uint8_t>(!has_qual)});
                        }
                    }

                    if (any_left) {
                        bool rhit_done = false;
                        ClipIndelHit rhit{};
                        NormIndelKey rhit_nk{};
                        bool rhit_ok = false;
                        int rhit_qpos = 0;
                        int64_t rhit_anc = rend - 1;
                        bool has_indel_op = false;
                        bool scanned_ops = false;
                        auto check_read_has_indel = [&]() -> bool {
                            if (!scanned_ops) {
                                scanned_ops = true;
                                for (uint32_t ci = 0; ci < nc; ++ci) {
                                    int op = bam_cigar_op(cig[ci]);
                                    if (op == BAM_CINS || op == BAM_CDEL) { has_indel_op = true; break; }
                                }
                            }
                            return has_indel_op;
                        };
                        for (auto it2 = lit; it2 != ltasks.end() && (*it2)->nk->pos0 < rend; ++it2) {
                            AugTask* tk = *it2;
                            const int64_t pos0 = tk->nk->pos0;
                            if (pos0 + tk->mhom < rstart) continue;
                            const bool want_rc = (trail_slen >= kMinClipLen && rhit_anc >= pos0 && rhit_anc <= pos0 + tk->mhom);
                            const bool want_rc_or_ref = tk->need_ref || (tk->need_cigar && check_read_has_indel()) || want_rc;
                            if (!want_rc_or_ref) continue;

                            int32_t matched_al = -1;
                            int32_t matched_qidx = 0;
                            uint8_t matched_bq = 0;
                            bool resolved_rc = false;
                            int own_len = 0;
                            int64_t matched_g = pos0;

                            if (want_rc && get_mq() >= 5) {
                                if (!rhit_done) {
                                    rhit_done = true;
                                    // Compute query offset of trailing soft-clip
                                    int32_t qp = 0;
                                    for (uint32_t ci = 0; ci < rsc_ci; ++ci) {
                                        int op = bam_cigar_op(cig[ci]);
                                        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                                            qp += bam_cigar_oplen(cig[ci]);
                                        }
                                    }
                                    rhit_qpos = qp;
                                    if (qp > 0 && qp + trail_slen <= qlen) {
                                        cseq.assign(static_cast<size_t>(trail_slen), 'N');
                                        for (int j = 0; j < trail_slen; ++j) {
                                            int ib = seq4_to_idx(bam_seqi(seq, qp + j));
                                            if (ib >= 0) cseq[static_cast<size_t>(j)] = idx_to_base(ib);
                                        }
                                        rhit = resolve_right_clip_indel(cseq.data(), trail_slen, ref, (rhit_anc + 1) - rs0);
                                        if (rhit.valid) {
                                            std::string iseq = rhit.is_del ? std::string{} : cseq.substr(0, static_cast<size_t>(rhit.len));
                                            rhit_ok = make_norm_key(rhit_anc, rhit.is_del, rhit.is_del ? rhit.len : 0, iseq, rhit_nk);
                                        }
                                    }
                                }
                                if (rhit_ok && rhit.is_del == tk->ri->is_del && rhit.len == tk->idiff
                                    && rhit_nk.pos0 == tk->nk->pos0 && rhit_nk.ref == tk->nk->ref && rhit_nk.alt == tk->nk->alt) {
                                    int bq_len = rhit.is_del ? rhit.checked : (rhit.len + rhit.checked);
                                    int bqs = 0;
                                    for (int j = 0; j < bq_len; ++j) bqs += bam_bq_at(qual, rhit_qpos + j, qlen, has_qual);
                                    matched_al = 1;
                                    matched_qidx = rhit_qpos - 1;
                                    matched_bq = static_cast<uint8_t>(std::clamp(bqs / std::max(1, bq_len), 0, 60));
                                    matched_g = rhit_anc;
                                    resolved_rc = true;
                                }
                            }
                            if (matched_al < 0 && (tk->need_ref || (tk->need_cigar && check_read_has_indel())) && pos0 >= rstart && pos0 < rend) {
                                int64_t rp = rstart;
                                int32_t qp = 0;
                                for (uint32_t ci = 0; ci < nc; ++ci) {
                                    int op = bam_cigar_op(cig[ci]);
                                    int ln = bam_cigar_oplen(cig[ci]);
                                    if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                                        if (pos0 >= rp && pos0 < rp + ln) {
                                            int32_t k = static_cast<int32_t>(pos0 - rp);
                                            if (qp + k >= qlen) break;
                                            if (tk->need_ref) matched_al = 0;
                                            matched_qidx = qp + k;
                                            matched_bq = bam_bq_at(qual, qp + k, qlen, has_qual);
                                            if (k == ln - 1 && ci + 1 < nc) {
                                                int nop = bam_cigar_op(cig[ci + 1]);
                                                int nln = bam_cigar_oplen(cig[ci + 1]);
                                                if (nop == BAM_CDEL && tk->ri->is_del && nln == tk->idiff) {
                                                    matched_al = 1; own_len = nln;
                                                } else if (nop == BAM_CINS && !tk->ri->is_del && nln == tk->idiff && qp + ln + nln <= qlen) {
                                                    bool ok = true; int bqs = 0;
                                                    for (int j = 0; j < nln; ++j) {
                                                        int ib = seq4_to_idx(bam_seqi(seq, qp + ln + j));
                                                        if (ib < 0 || idx_to_base(ib) != tk->nk->alt[static_cast<size_t>(1 + j)]) { ok = false; break; }
                                                        bqs += bam_bq_at(qual, qp + ln + j, qlen, has_qual);
                                                    }
                                                    if (ok) { matched_al = 1; own_len = nln; matched_bq = static_cast<uint8_t>(std::clamp(bqs / nln, 0, 60)); }
                                                    else { matched_al = 2; own_len = nln; }
                                                } else if (nop == BAM_CDEL || nop == BAM_CINS) {
                                                    matched_al = 2; own_len = nln;
                                                }
                                            }
                                            break;
                                        }
                                        rp += ln; qp += ln;
                                    } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                                        qp += ln;
                                    } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) {
                                        rp += ln;
                                    }
                                    if (rp > pos0) break;
                                }
                            }
                            if (matched_al >= 0) {
                                ensure_meta();
                                int ed = std::min(matched_qidx, std::max(0, qlen - 1 - matched_qidx));
                                int cd = 999; bool eff_clip = has_clip; int ex_nm = nm_tot; int eff_aln = aln_len;
                                if (resolved_rc) {
                                    if (sc_left >= 0) cd = static_cast<int>(std::abs(matched_g - sc_left));
                                    eff_clip = (sc_left >= 0);
                                    ex_nm = nm_tot + (rhit.checked - rhit.matches);
                                    eff_aln = aln_len + rhit.checked;
                                } else {
                                    if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(matched_g - sc_left)));
                                    if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(matched_g - sc_right)));
                                    ex_nm = std::max(0, nm_tot - own_len);
                                }
                                auto& dst = is_tumor ? tk->ri->t_obs : tk->ri->n_obs;
                                dst.push_back({mol_h, qh, matched_al, mis, static_cast<uint8_t>(has_mi), matched_bq, mq, f1r2, is_rev,
                                    bin_end(ed), bin_clip(cd, eff_clip), bin_nm(ex_nm, eff_aln), is_r2, static_cast<uint8_t>(!has_qual)});
                            }
                        }
                    }
                }
            }
        };

        run_aug_batch(h.tf.get(), h.th.get(), h.ti.get(), true, t_batch);

        std::vector<AugTask*> n_batch;
        for (auto& tk : tasks) {
            dedup_read_obs(tk.ri->t_obs);
            collapse_observations(tk.ri->t_obs, 3, t_lc);
            int ta = 0, to = 0;
            for (const auto& o : t_lc.obs) {
                if (o.allele == 1) ++ta;
                else if (o.allele == 2) ++to;
            }
            if (ta < 2) continue;
            tk.keep = true;
            tk.t_alt_cnt = ta;
            tk.t_oth_cnt = to;
            tk.t_n_dup_tot = t_lc.n_dup_tot;
            tk.t_collapsed = t_lc.obs;
            if (has_normal && h.nf && h.ni) {
                int64_t noff = tk.nk->pos0 - iv.start0;
                const bool allow_split = tk.ri->is_del || (tk.idiff >= kMinClipIndelLen);
                bool n_has_rc = allow_split && has_unseen_clip(n_rclip, iv.start0, tk.nk->pos0, tk.nk->pos0 + tk.mhom, seen_ind);
                bool n_has_lc = allow_split && has_unseen_clip(n_lclip, iv.start0, tk.rbp_lo, tk.rbp_hi, seen_lc);
                bool n_has_lone_ind = (noff >= 0 && noff < Lext && n_indel[static_cast<size_t>(noff)] > 0 && ind_id[static_cast<size_t>(noff)] < 0);
                tk.do_left = tk.need_ref || n_has_rc || n_has_lone_ind;
                tk.need_cigar = n_has_lone_ind;
                tk.do_right = n_has_lc;
                if (tk.do_left || tk.do_right) n_batch.push_back(&tk);
            }
        }
        if (has_normal && !n_batch.empty()) {
            run_aug_batch(h.nf.get(), h.nh.get(), h.ni.get(), false, n_batch);
        }

        for (auto& tk : tasks) {
            if (!tk.keep) continue;
            const auto& nk = *tk.nk;
            auto& ri = *tk.ri;
            LocusCounts lc;
            lc.is_indel = true;
            lc.is_del = ri.is_del;
            lc.has_normal = has_normal;
            lc.hplen = homopolymer_len(ref, nk.pos0 - rs0);
            lc.rep_bin = tandem_repeat_bin(ref, nk.pos0 - rs0, 4);
            lc.indel_len = std::max(1, std::abs(static_cast<int>(nk.alt.size()) - static_cast<int>(nk.ref.size())));
            lc.t_n_dup_tot = tk.t_n_dup_tot;
            lc.t_other_alt = std::max(ri.t_other_alt, tk.t_oth_cnt);
            if (has_normal) {
                dedup_read_obs(ri.n_obs);
                collapse_observations(ri.n_obs, 3, n_lc);
                int n_dp_loc = 0, n_alt_loc = 0, n_nonref = 0;
                for (const auto& o : n_lc.obs) {
                    if (o.allele >= 0 && o.allele < 3) {
                        ++n_dp_loc;
                        if (o.allele == 1) ++n_alt_loc;
                        if (o.allele > 0) ++n_nonref;
                    }
                }
                lc.n_dp = n_dp_loc;
                lc.n_alt = n_alt_loc;
                lc.n_nearby_indel = std::max(ri.n_nearby_indel, n_nonref);
            }
            for (const auto& o : tk.t_collapsed) {
                if (o.allele == 1) accumulate_cov(lc, o, true);
                else if (o.allele == 0) accumulate_cov(lc, o, false);
            }
            norm_indels.emplace(nk, std::move(lc));
        }
    }


    // 5. Discover and score structural deletions (kMaxIndelLen < dlen <= kMaxSvDelLen) from SA split alignments
    //    and concordant discordant-insert FR read pairs, strictly scoped to [iv.start0, iv.end0) chunk ownership
    //    and deduplicated per physical molecule before unified 16-hypothesis scoring.
    if (!t_sv_sa.empty()) {
        auto dedup_mol_obs = [](std::vector<RawReadObs>& v) {
            if (v.size() <= 1) return;
            auto prio = [](int32_t a) noexcept -> int { return (a == 1) ? 0 : ((a == 2) ? 1 : 2); };
            std::sort(v.begin(), v.end(), [&](const RawReadObs& a, const RawReadObs& c) {
                if (a.has_mi != c.has_mi) return a.has_mi < c.has_mi;
                if (a.mol_h != c.mol_h) return a.mol_h < c.mol_h;
                if (a.mi_strand != c.mi_strand) return a.mi_strand < c.mi_strand;
                return prio(a.allele) < prio(c.allele);
            });
            size_t w = 1;
            for (size_t i = 1; i < v.size(); ++i) {
                const auto& p = v[w - 1];
                const auto& c = v[i];
                if (c.has_mi == p.has_mi && c.mol_h == p.mol_h && c.mi_strand == p.mi_strand) continue;
                v[w++] = c;
            }
            v.resize(w);
        };
        struct SvWork {
            int64_t pos0 = 0;
            int dlen = 0;
            int64_t bp2 = 0;
            std::vector<RawReadObs> t_obs;
            std::vector<RawReadObs> n_obs;
        };
        std::vector<SvWork> sv_work;
        for (auto& kv : t_sv_sa) {
            dedup_mol_obs(kv.second);
            if (kv.second.size() < 2) continue; // require >= 2 distinct split-read molecules
            SvWork sw;
            sw.pos0 = kv.first.first;
            sw.dlen = kv.first.second;
            sw.bp2 = sw.pos0 + 1 + sw.dlen;
            sw.t_obs = std::move(kv.second);
            sv_work.push_back(std::move(sw));
        }
        if (!sv_work.empty()) {
            const int64_t isize_pad = std::clamp(
                static_cast<int64_t>(std::llround(ch.isize_median + 6.0 * ch.isize_sigma)),
                int64_t(400), int64_t(1500));
            const int64_t isize_disc_lo = static_cast<int64_t>(std::llround(ch.isize_median + std::max(200.0, 5.0 * ch.isize_sigma)));
            const int64_t isize_prop_hi = static_cast<int64_t>(std::llround(ch.isize_median + 4.0 * ch.isize_sigma));
            std::vector<std::pair<int64_t, int64_t>> sv_wins;
            for (const auto& sw : sv_work) {
                int64_t lo = std::max<int64_t>(0, sw.pos0 - isize_pad);
                int64_t hi = sw.bp2 + isize_pad;
                if (!sv_wins.empty() && lo <= sv_wins.back().second + 500) {
                    sv_wins.back().second = std::max(sv_wins.back().second, hi);
                } else {
                    sv_wins.emplace_back(lo, hi);
                }
            }
            auto scan_sv_bam = [&](samFile* sf, sam_hdr_t* hdr, hts_idx_t* idx, bool is_tumor) {
                if (!sf || !hdr || !idx) return;
                int qtid = sam_hdr_name2tid(hdr, iv.chrom.c_str());
                if (qtid < 0) return;
                std::vector<SvSaHit> hits;
                for (const auto& w : sv_wins) {
                    HtsItrPtr it(sam_itr_queryi(idx, qtid, static_cast<hts_pos_t>(w.first), static_cast<hts_pos_t>(w.second)));
                    while (it && safe_sam_itr_next(sf, it.get(), b) >= 0) {
                        uint16_t fl = b->core.flag;
                        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                        bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                        if (ch.has_umi) parse_umi_tag(b, has_mi, mih, mis);
                        if (!has_mi && (fl & BAM_FDUP)) continue;
                        int32_t ql = b->core.l_qseq;
                        uint32_t nc = b->core.n_cigar;
                        if (ql <= 0 || nc == 0) continue;
                        int64_t rstart = b->core.pos;
                        int64_t rend = bam_endpos(b);
                        const uint32_t* cig = bam_get_cigar(b);
                        uint32_t lci = (bam_cigar_op(cig[0]) == BAM_CHARD_CLIP && nc > 1) ? 1u : 0u;
                        int lead_s = (bam_cigar_op(cig[lci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[lci])) : 0;
                        uint32_t rci = (bam_cigar_op(cig[nc - 1]) == BAM_CHARD_CLIP && nc > 1) ? (nc - 2u) : (nc - 1u);
                        int trail_s = (bam_cigar_op(cig[rci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[rci])) : 0;
                        const bool has_sc = (lead_s >= kMinClipLen || trail_s >= kMinClipLen);
                        const bool is_fr_left = ((fl & BAM_FPAIRED) != 0) && ((fl & BAM_FREVERSE) == 0)
                            && ((fl & BAM_FMREVERSE) != 0) && ((fl & BAM_FMUNMAP) == 0)
                            && (b->core.mtid == b->core.tid) && (b->core.isize > 0);
                        const int64_t tlen = static_cast<int64_t>(b->core.isize);
                        const int64_t mpos = static_cast<int64_t>(b->core.mpos);

                        // Normal SA split-read check (once per clipped normal read)
                        if (!is_tumor && has_sc) {
                            extract_sa_del_hits(b, iv.chrom.c_str(), iv.chrom.size(), hits);
                        } else {
                            hits.clear();
                        }

                        bool meta_ok = false;
                        Hash128 qh{}, mol_h{};
                        uint8_t f1r2 = 0, is_rev = 0, is_r2 = 0, mbq = 30, no_qual_f = 0;
                        int mq_std = 0, mq_sp = 0, nm_val = 0;
                        auto load_meta = [&]() {
                            if (meta_ok) return;
                            meta_ok = true;
                            const char* qn = bam_get_qname(b);
                            qh = hash_bytes_128(qn, std::strlen(qn));
                            mol_h = has_mi ? mih : qh;
                            f1r2 = static_cast<uint8_t>(is_f1r2_read(fl));
                            is_rev = static_cast<uint8_t>((fl & BAM_FREVERSE) != 0);
                            is_r2 = static_cast<uint8_t>((fl & BAM_FREAD2) != 0);
                            mq_std = is_tumor ? effective_mapq(b) : normal_raw_mapq(b);
                            mq_sp = is_tumor ? effective_mapq_split(b) : normal_raw_mapq(b);
                            const uint8_t* nm_tag = bam_aux_get(b, "NM");
                            nm_val = nm_tag ? std::max(0, static_cast<int>(bam_aux2i(nm_tag))) : 0;
                            const uint8_t* qq = bam_get_qual(b);
                            const bool has_q_sa = bam_has_qual(qq, ql);
                            no_qual_f = static_cast<uint8_t>(!has_q_sa);
                            int bs = 0;
                            for (int32_t j = 0; j < ql; ++j) bs += bam_bq_at(qq, j, ql, has_q_sa);
                            mbq = static_cast<uint8_t>(std::clamp(bs / ql, 0, kMaxPhredScore));
                        };

                        for (auto& sw : sv_work) {
                            if (rstart > sw.bp2 + 32) continue;
                            if (rend < sw.pos0 - isize_pad && (!is_fr_left || mpos < sw.pos0 - 32)) break;
                            auto& dst = is_tumor ? sw.t_obs : sw.n_obs;

                            // (a) Normal SA split read matching candidate within +-25 bp tolerance
                            if (!is_tumor && !hits.empty()) {
                                int best_mq = -1;
                                for (const auto& ht : hits) {
                                    int64_t np = ht.anc;
                                    if (np >= rs0 && np + ht.dlen < rs0 + rlen) {
                                        while (np > rs0 && ref[static_cast<size_t>(np - rs0)] == ref[static_cast<size_t>(np + ht.dlen - rs0)]) --np;
                                    }
                                    if ((std::abs(np - sw.pos0) <= 25 || std::abs(ht.anc - sw.pos0) <= 25)
                                        && std::abs(ht.dlen - sw.dlen) <= 25) {
                                        best_mq = std::max(best_mq, std::min(static_cast<int>(b->core.qual), ht.sa_mq));
                                    }
                                }
                                if (best_mq >= 0) {
                                    load_meta();
                                    dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), mbq,
                                        static_cast<uint8_t>(std::clamp(best_mq, 0, kMaxSamMapq)), f1r2, is_rev, 2, 2, 2, is_r2, no_qual_f});
                                    continue;
                                }
                            }

                            // (b) Normal soft-clip anchored directly at either deletion breakpoint (+-5 bp)
                            if (!is_tumor && has_sc) {
                                bool at_l = (trail_s >= kMinClipLen && std::abs(rend - (sw.pos0 + 1)) <= 5);
                                bool at_r = (lead_s >= kMinClipLen && std::abs(rstart - sw.bp2) <= 5);
                                if ((at_l || at_r) && static_cast<int>(b->core.qual) >= 5) {
                                    load_meta();
                                    dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), mbq,
                                        static_cast<uint8_t>(mq_sp), f1r2, is_rev, 2, 2, 2, is_r2, no_qual_f});
                                    continue;
                                }
                            }

                            // (c) Discordant FR read pair spanning [pos0, bp2) consistent with dlen
                            if (is_fr_left && rstart < sw.pos0 + 1 && rend <= sw.bp2 && mpos >= sw.bp2 - 15) {
                                const int64_t disc_hi = static_cast<int64_t>(std::llround(
                                    ch.isize_median + static_cast<double>(sw.dlen) + std::max(600.0, 10.0 * ch.isize_sigma)));
                                if (tlen >= isize_disc_lo && tlen <= disc_hi) {
                                    load_meta();
                                    if (mq_sp >= (is_tumor ? 20 : 5)) {
                                        // A spanning FR pair carries both a forward and reverse mate; assign strand symmetrically from mol_h.
                                        uint8_t pair_rev = static_cast<uint8_t>(mol_h.h1 & 1ULL);
                                        dst.push_back({mol_h, qh, 1, mis, static_cast<uint8_t>(has_mi), mbq,
                                            static_cast<uint8_t>(mq_sp), f1r2, pair_rev, 2, 2, bin_nm(nm_val, ql), is_r2, no_qual_f});
                                        continue;
                                    }
                                }
                            }

                            // (d) Clean ref-spanning read crossing pos0 without a breakpoint-adjacent soft-clip
                            if (rstart <= sw.pos0 - 5 && rend >= sw.pos0 + 6) {
                                bool clip_at_bp = (trail_s >= kMinClipLen && std::abs(rend - (sw.pos0 + 1)) <= 5)
                                               || (lead_s >= kMinClipLen && std::abs(rstart - (sw.pos0 + 1)) <= 5);
                                if (!clip_at_bp) {
                                    load_meta();
                                    int qidx = static_cast<int>(std::clamp<int64_t>(sw.pos0 - rstart, 0, ql - 1));
                                    int ed = std::min(qidx, ql - 1 - qidx);
                                    dst.push_back({mol_h, qh, 0, mis, static_cast<uint8_t>(has_mi), mbq,
                                        static_cast<uint8_t>(mq_std), f1r2, is_rev, bin_end(ed), bin_clip(999, has_sc), bin_nm(nm_val, ql), is_r2, no_qual_f});
                                    continue;
                                }
                            }

                            // (e) Proper FR pair whose inner gap strictly straddles pos0 (ref-supporting fragment)
                            if (is_fr_left && (fl & BAM_FPROPER_PAIR) && rend <= sw.pos0 && mpos > sw.pos0 && tlen <= isize_prop_hi) {
                                load_meta();
                                uint8_t pair_rev = static_cast<uint8_t>(mol_h.h1 & 1ULL);
                                dst.push_back({mol_h, qh, 0, mis, static_cast<uint8_t>(has_mi), mbq,
                                    static_cast<uint8_t>(mq_std), f1r2, pair_rev, 2, 2, bin_nm(nm_val, ql), is_r2, no_qual_f});
                            }
                        }
                    }
                }
            };
            scan_sv_bam(h.tf.get(), h.th.get(), h.ti.get(), true);
            if (has_normal && h.nf && h.ni) {
                scan_sv_bam(h.nf.get(), h.nh.get(), h.ni.get(), false);
            }
            for (auto& sw : sv_work) {
                if (sw.pos0 < rs0 || sw.pos0 + 1 + sw.dlen > rs0 + rlen) continue;
                std::string ra = ref.substr(static_cast<size_t>(sw.pos0 - rs0), static_cast<size_t>(1 + sw.dlen));
                std::string aa = ref.substr(static_cast<size_t>(sw.pos0 - rs0), 1);
                bool bases_ok = (base_to_idx(aa[0]) >= 0);
                for (size_t i = 0; i < ra.size() && bases_ok; ++i) {
                    if (base_to_idx(ra[i]) < 0) bases_ok = false;
                }
                if (!bases_ok) continue;
                int64_t npos = sw.pos0;
                normalize_indel(ref, rs0, npos, ra, aa);
                if (npos < iv.start0 || npos >= iv.end0) continue;
                NormIndelKey nk{npos, std::move(ra), std::move(aa)};
                if (norm_indels.find(nk) != norm_indels.end()) continue;
                dedup_mol_obs(sw.t_obs);
                collapse_observations(sw.t_obs, 2, t_lc);
                int ta = 0;
                for (const auto& o : t_lc.obs) if (o.allele == 1) ++ta;
                if (ta < 2) continue;
                LocusCounts lc;
                lc.is_indel = true;
                lc.is_del = true;
                lc.has_normal = has_normal;
                lc.hplen = homopolymer_len(ref, nk.pos0 - rs0);
                lc.rep_bin = tandem_repeat_bin(ref, nk.pos0 - rs0, 4);
                lc.indel_len = sw.dlen;
                lc.t_n_dup_tot = t_lc.n_dup_tot;
                if (has_normal) {
                    dedup_mol_obs(sw.n_obs);
                    collapse_observations(sw.n_obs, 2, n_lc);
                    int ndp = 0, nalt = 0;
                    for (const auto& o : n_lc.obs) {
                        if (o.allele == 0 || o.allele == 1) {
                            ++ndp;
                            if (o.allele == 1) ++nalt;
                        }
                    }
                    lc.n_dp = ndp;
                    lc.n_alt = nalt;
                    lc.n_nearby_indel = nalt;
                }
                for (const auto& o : t_lc.obs) {
                    if (o.allele == 1) accumulate_cov(lc, o, true);
                    else if (o.allele == 0) accumulate_cov(lc, o, false);
                }
                norm_indels.emplace(std::move(nk), std::move(lc));
            }
        }
    }

    // Surgical local haplotype micro-realignment for promising indel candidates (exact semi-global affine-gap Viterbi)
    {
        RealignScratch rsc;
        int ntid_ra = (has_normal && h.nf && h.ni) ? sam_hdr_name2tid(h.nh.get(), iv.chrom.c_str()) : -1;
        for (auto& kv : norm_indels) {
            auto& lc = kv.second;
            if (lc.t_ss_alt + lc.t_k_dup < 2 || lc.t_k_dup > 0) continue;
            auto sc0 = score_somatic_locus(lc, ch);
            if (sc0.ll_somatic - sc0.ll_null < 3.5) continue;
            // Keep GERMLINE/ARTIFACT_SHARED candidates with t_alt >= 3 and low normal VAF (< 0.20) for realignment ahead of TiN EM.
            const bool clear_germ_n = (lc.n_dp >= 15 && lc.n_alt * 5 >= lc.n_dp);
            const bool skip_gs = (sc0.filter == FilterCode::GERMLINE || sc0.filter == FilterCode::ARTIFACT_SHARED)
                && (lc.t_ss_alt + lc.t_k_dup < 3 || clear_germ_n);
            if (sc0.post < 1e-4 && (skip_gs || sc0.filter == FilterCode::ARTIFACT_MAPQ || sc0.filter == FilterCode::LOW_EV)) continue;
            int64_t pos0 = kv.first.pos0;
            const std::string& ra = kv.first.ref;
            const std::string& aa = kv.first.alt;
            int idiff = std::abs(static_cast<int>(aa.size()) - static_cast<int>(ra.size()));
            if (idiff <= 0 || idiff > kMaxIndelLen) continue;
            const bool is_del_ra = (ra.size() > aa.size());
            const bool split_del = (is_del_ra && idiff >= kMinClipIndelLen);
            const bool split_ins = (!is_del_ra && idiff >= kMinClipIndelLen);
            int mhom_ra = 0;
            if (split_del && pos0 + 1 >= rs0) {
                while (mhom_ra < idiff && pos0 + 1 + mhom_ra + idiff < rs0 + rlen
                       && ref[static_cast<size_t>(pos0 + 1 + mhom_ra - rs0)] == ref[static_cast<size_t>(pos0 + 1 + idiff + mhom_ra - rs0)]) {
                    ++mhom_ra;
                }
            } else if (split_ins && pos0 + 1 >= rs0 && aa.size() >= static_cast<size_t>(idiff) + 1) {
                const size_t isz = static_cast<size_t>(idiff);
                while (mhom_ra < idiff && pos0 + 1 + mhom_ra < rs0 + rlen
                       && ref[static_cast<size_t>(pos0 + 1 + mhom_ra - rs0)] == aa[1 + (static_cast<size_t>(mhom_ra) % isz)]) {
                    ++mhom_ra;
                }
            }
            const int64_t rbp_base = split_del ? (pos0 + idiff) : pos0;
            const int64_t ah_shift = split_del ? -static_cast<int64_t>(idiff) : static_cast<int64_t>(idiff);
            const int64_t flank = std::max<int64_t>(200, static_cast<int64_t>(idiff) + mhom_ra + 120);
            int64_t h_beg = std::max(rs0, pos0 - flank);
            int64_t h_end = std::min(rs0 + rlen, pos0 + static_cast<int64_t>(ra.size()) + flank);
            if (pos0 < h_beg + 20 || pos0 + static_cast<int64_t>(ra.size()) + 20 > h_end) continue;
            std::string rh_s = ref.substr(static_cast<size_t>(h_beg - rs0), static_cast<size_t>(h_end - h_beg));
            size_t loff = static_cast<size_t>(pos0 - h_beg);
            std::string ah_s = rh_s.substr(0, loff) + aa + rh_s.substr(loff + ra.size());
            std::vector<uint8_t> rh(rh_s.size()), ah(ah_s.size());
            for (size_t i = 0; i < rh_s.size(); ++i) rh[i] = encode_base(rh_s[i]);
            for (size_t i = 0; i < ah_s.size(); ++i) ah[i] = encode_base(ah_s[i]);
            auto rh_hp = homopolymer_runs(rh_s);
            auto ah_hp = homopolymer_runs(ah_s);
            int band = realign_band_half(idiff);
            auto realign_bam = [&](samFile* sf, hts_idx_t* si_idx, int tid_use, bool is_tum,
                                   int32_t& out_ref, int32_t& out_alt, int32_t& a_f1, int32_t& a_f2,
                                   int32_t& a_fw, int32_t& a_rv, int32_t& r_f1, int32_t& r_f2,
                                   int32_t& r_fw, int32_t& r_rv) {
                out_ref = out_alt = a_f1 = a_f2 = a_fw = a_rv = r_f1 = r_f2 = r_fw = r_rv = 0;
                if (!sf || !si_idx || tid_use < 0) return;
                std::vector<uint64_t> seen_mol;
                std::vector<uint8_t> rseq, rqual;
                int seen_cnt = 0;
                auto eval_region = [&](int64_t qbeg, int64_t qend, bool rbp_lclip_only) {
                    HtsItrPtr it(sam_itr_queryi(si_idx, tid_use, static_cast<hts_pos_t>(std::max<int64_t>(0, qbeg)), static_cast<hts_pos_t>(qend)));
                    while (it && safe_sam_itr_next(sf, it.get(), b) >= 0 && seen_cnt < 400) {
                        uint16_t fl = b->core.flag;
                        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                        bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                        if (ch.has_umi) parse_umi_tag(b, has_mi, mih, mis);
                        if (!has_mi && (fl & BAM_FDUP)) continue;
                        int mq = is_tum ? effective_mapq(b) : normal_raw_mapq(b);
                        if (mq < 20) continue;
                        const char* qn = bam_get_qname(b);
                        uint64_t mh = has_mi ? (mih.h1 ^ (mih.h2 * 0x9e3779b97f4a7c15ULL)) : hash_bytes_128(qn, std::strlen(qn)).h1;
                        if (std::find(seen_mol.begin(), seen_mol.end(), mh) != seen_mol.end()) continue;
                        int32_t ql = b->core.l_qseq;
                        if (ql < 25) continue;
                        const uint32_t* cig = bam_get_cigar(b);
                        uint32_t nc = b->core.n_cigar;
                        uint32_t lsc_ci = (nc > 1 && bam_cigar_op(cig[0]) == BAM_CHARD_CLIP) ? 1u : 0u;
                        int lead_sc = (nc > 0 && bam_cigar_op(cig[lsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[lsc_ci])) : 0;
                        uint32_t rsc_ci = (nc > 1 && bam_cigar_op(cig[nc - 1]) == BAM_CHARD_CLIP) ? (nc - 2u) : (nc - 1u);
                        int tail_sc = (nc > 0 && bam_cigar_op(cig[rsc_ci]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[rsc_ci])) : 0;
                        int center_rh = 0, center_ah = 0;
                        if (rbp_lclip_only) {
                            if (lead_sc < kMinClipLen || b->core.pos < rbp_base || b->core.pos > rbp_base + 2 + mhom_ra) continue;
                            center_rh = static_cast<int>((b->core.pos - lead_sc) - h_beg);
                            center_ah = static_cast<int>((b->core.pos + ah_shift - lead_sc) - h_beg);
                        } else {
                            int64_t est_s = b->core.pos - lead_sc;
                            int64_t est_e = bam_endpos(b) + tail_sc;
                            int64_t req_end = split_del ? (pos0 + 1) : (pos0 + static_cast<int64_t>(ra.size()));
                            if (pos0 < est_s + 2 || req_end > est_e - 2) continue;
                            center_rh = static_cast<int>(est_s - h_beg);
                            center_ah = (split_ins && lead_sc >= kMinClipLen && b->core.pos >= pos0 && b->core.pos <= pos0 + 2 + mhom_ra)
                                ? static_cast<int>((b->core.pos + ah_shift - lead_sc) - h_beg)
                                : center_rh;
                        }
                        int q_lo = 0;
                        if (center_rh < 4) q_lo = std::max(q_lo, 4 - center_rh);
                        if (center_ah < 4) q_lo = std::max(q_lo, 4 - center_ah);
                        int q_hi = ql;
                        if (center_rh + q_hi > static_cast<int>(rh.size()) - 4) q_hi = std::max(q_lo, static_cast<int>(rh.size()) - 4 - center_rh);
                        if ((split_del || split_ins || rbp_lclip_only) && center_ah + q_hi > static_cast<int>(ah.size()) - 4) {
                            q_hi = std::max(q_lo, static_cast<int>(ah.size()) - 4 - center_ah);
                        }
                        int sl = q_hi - q_lo;
                        if (sl < 20) continue;
                        rseq.resize(static_cast<size_t>(sl));
                        rqual.resize(static_cast<size_t>(sl));
                        const uint8_t* sq = bam_get_seq(b);
                        const uint8_t* qq = bam_get_qual(b);
                        const bool has_q = bam_has_qual(qq, ql);
                        for (int i = 0; i < sl; ++i) {
                            int bi = seq4_to_idx(bam_seqi(sq, q_lo + i));
                            rseq[static_cast<size_t>(i)] = (bi >= 0) ? static_cast<uint8_t>(bi) : 4u;
                            rqual[static_cast<size_t>(i)] = bam_bq_at(qq, q_lo + i, ql, has_q);
                        }
                        float sr = align_read_to_hap(rseq.data(), rqual.data(), sl, rh.data(), rh_hp.data(), static_cast<int>(rh.size()), center_rh + q_lo, band, -6.9f, -1.386f, rsc);
                        float sa = align_read_to_hap(rseq.data(), rqual.data(), sl, ah.data(), ah_hp.data(), static_cast<int>(ah.size()), center_ah + q_lo, band, -6.9f, -1.386f, rsc);
                        if (std::abs(sa - sr) < 1.5f) continue;
                        if (rbp_lclip_only && sa <= sr) continue; // avoid double-counting ref reads at right breakpoint
                        seen_mol.push_back(mh);
                        ++seen_cnt;
                        bool f1 = is_f1r2_read(fl);
                        bool fw = ((fl & BAM_FREVERSE) == 0);
                        if (sa > sr) {
                            ++out_alt;
                            if (is_tum) { if (f1) ++a_f1; else ++a_f2; if (fw) ++a_fw; else ++a_rv; }
                        } else {
                            ++out_ref;
                            if (is_tum) { if (f1) ++r_f1; else ++r_f2; if (fw) ++r_fw; else ++r_rv; }
                        }
                    }
                };
                eval_region(pos0 - 2, pos0 + 3, false);
                if (split_del || split_ins) eval_region(rbp_base, rbp_base + 3 + mhom_ra, true);
            };
            int32_t tr, ta, af1, af2, afw, arv, rf1, rf2, rfw, rrv;
            realign_bam(h.tf.get(), h.ti.get(), tid, true, tr, ta, af1, af2, afw, arv, rf1, rf2, rfw, rrv);
            int32_t orig_t_dp = lc.t_ss_ref + lc.t_ss_alt;
            int32_t orig_t_alt = lc.t_ss_alt;
            (void)rf1; (void)rf2; (void)rfw; (void)rrv;
            const int32_t eff_dp = std::min<int32_t>(orig_t_dp, 400);
            if (eff_dp > 0 && tr + ta >= (eff_dp * 7) / 10) {
                // Only prune alt reads when >= 70% of spanning reads resolve unambiguously (prevents repeat survivorship bias)
                int32_t new_alt = std::min(orig_t_alt, ta);
                int32_t new_ref = std::max(tr, orig_t_dp - new_alt);
                if (new_alt < orig_t_alt) {
                    lc.t_ss_ref = new_ref;
                    lc.t_ss_alt = new_alt;
                    lc.t_alt_f1r2 = std::min(lc.t_alt_f1r2, af1);
                    lc.t_alt_f2r1 = std::min(lc.t_alt_f2r1, af2);
                    lc.t_alt_fwd = std::min(lc.t_alt_fwd, afw);
                    lc.t_alt_rev = std::min(lc.t_alt_rev, arv);
                    const double keep_frac = static_cast<double>(new_alt) / static_cast<double>(std::max(1, orig_t_alt));
                    for (int qb = 0; qb < 3; ++qb) {
                        lc.k_q[qb] = static_cast<int32_t>(std::floor(lc.k_q[qb] * keep_frac + 1e-9));
                        lc.n_q[qb] = std::max(lc.n_q[qb], lc.k_q[qb]);
                    }
                    lc.k_q3_f1r2 = std::min(lc.k_q3_f1r2, lc.t_alt_f1r2);
                    lc.k_q3_f2r1 = std::min(lc.k_q3_f2r1, lc.t_alt_f2r1);
                    lc.n_q3_f1r2 = std::max(lc.n_q3_f1r2, lc.k_q3_f1r2);
                    lc.n_q3_f2r1 = std::max(lc.n_q3_f2r1, lc.k_q3_f2r1);
                }
            }
            if (has_normal && ntid_ra >= 0) {
                int32_t nr, na, d1, d2, d3, d4, d5, d6, d7, d8;
                realign_bam(h.nf.get(), h.ni.get(), ntid_ra, false, nr, na, d1, d2, d3, d4, d5, d6, d7, d8);
                if (nr + na >= 4) {
                    lc.n_dp = std::max(lc.n_dp, nr + na);
                    lc.n_alt = std::max(lc.n_alt, na);
                }
            }
        }
    }

    for (auto& kv : norm_indels) {
        if (kv.second.t_ss_alt + kv.second.t_k_dup < 2) continue;
        CandidateCall cc;
        cc.chrom = iv.chrom;
        cc.pos0 = kv.first.pos0;
        cc.seg_id = iv.seg_id;
        cc.ref = kv.first.ref;
        cc.alt = kv.first.alt;
        cc.counts = kv.second;
        out.candidates.push_back(std::move(cc));
    }

    std::sort(out.candidates.begin(), out.candidates.end(), [](const CandidateCall& a, const CandidateCall& b) {
        if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
        if (a.ref != b.ref) return a.ref < b.ref;
        return a.alt < b.alt;
    });
}

inline ScanResult scan_and_call_htslib(
    const std::string& tumor_bam,
    const std::string& normal_bam,
    const std::string& ref_fasta,
    const std::vector<Interval>& intervals,
    int requested_threads
) {
    ScanResult res;
    if (intervals.empty()) return res;
    bool has_normal = !normal_bam.empty();

    // Compute total span (determines fixed chunk size independent of thread count!)
    int64_t total_bp = 0;
    for (const auto& iv : intervals) {
        if (iv.end0 > iv.start0) total_bp += (iv.end0 - iv.start0);
    }
    res.total_bp = total_bp;
    int64_t chunk_bp = (total_bp <= 2000000) ? 100000 : 500000;

    std::vector<Interval> chunks;
    for (const auto& iv : intervals) {
        for (int64_t s = iv.start0; s < iv.end0; s += chunk_bp) {
            int64_t e = std::min(iv.end0, s + chunk_bp);
            chunks.push_back({iv.chrom, s, e, iv.seg_id});
        }
    }
    int n_chunks = static_cast<int>(chunks.size());
    int n_threads = std::min(effective_threads(requested_threads), std::max(1, n_chunks));
    (void)n_threads;

    // Deterministic centered calibration over up to kMaxCalChunks evenly spaced chunks
    int n_cal = std::min(n_chunks, kMaxCalChunks);
    std::vector<int> cal_idx(static_cast<size_t>(n_cal));
    for (int i = 0; i < n_cal; ++i) {
        cal_idx[static_cast<size_t>(i)] = ((2 * i + 1) * n_chunks) / (2 * n_cal);
    }
    std::vector<CalStats> cal_parts(static_cast<size_t>(n_cal));
    std::string err_msg;

#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads)
    {
        ThreadHandles th;
        bool ok = true;
        try {
            th.open(tumor_bam, normal_bam, ref_fasta);
        } catch (const std::exception& ex) {
            ok = false;
            #pragma omp critical
            { if (err_msg.empty()) err_msg = ex.what(); }
        }
        #pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < n_cal; ++i) {
            if (!ok) continue;
            try {
                calibrate_chunk(th, chunks[static_cast<size_t>(cal_idx[static_cast<size_t>(i)])], cal_parts[static_cast<size_t>(i)]);
            } catch (const std::exception& ex) {
                #pragma omp critical
                { if (err_msg.empty()) err_msg = ex.what(); }
            }
        }
    }
#else
    {
        ThreadHandles th;
        th.open(tumor_bam, normal_bam, ref_fasta);
        for (int i = 0; i < n_cal; ++i) {
            calibrate_chunk(th, chunks[static_cast<size_t>(cal_idx[static_cast<size_t>(i)])], cal_parts[static_cast<size_t>(i)]);
        }
    }
#endif
    if (!err_msg.empty()) throw std::runtime_error(err_msg);

    CalStats merged_cal;
    for (int i = 0; i < n_cal; ++i) merged_cal.add(cal_parts[static_cast<size_t>(i)]);
    res.channel = fit_channel_model(merged_cal, &cal_parts);

    // Parallel disjoint-slice main scan
    std::vector<ChunkOut> chunk_outs(static_cast<size_t>(n_chunks));
#ifdef _OPENMP
    #pragma omp parallel num_threads(n_threads)
    {
        ThreadHandles th;
        bool ok = true;
        try {
            th.open(tumor_bam, normal_bam, ref_fasta);
        } catch (const std::exception& ex) {
            ok = false;
            #pragma omp critical
            { if (err_msg.empty()) err_msg = ex.what(); }
        }
        #pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < n_chunks; ++i) {
            if (!ok) continue;
            try {
                process_chunk(th, chunks[static_cast<size_t>(i)], res.channel, has_normal, chunk_outs[static_cast<size_t>(i)]);
            } catch (const std::exception& ex) {
                #pragma omp critical
                { if (err_msg.empty()) err_msg = ex.what(); }
            }
        }
    }
#else
    {
        ThreadHandles th;
        th.open(tumor_bam, normal_bam, ref_fasta);
        for (int i = 0; i < n_chunks; ++i) {
            process_chunk(th, chunks[static_cast<size_t>(i)], res.channel, has_normal, chunk_outs[static_cast<size_t>(i)]);
        }
    }
#endif
    if (!err_msg.empty()) throw std::runtime_error(err_msg);

    // Concatenate in canonical chunk order (strictly 1t == Nt invariant!)
    size_t tot_c = 0, tot_h = 0, tot_b = 0;
    for (const auto& co : chunk_outs) {
        tot_c += co.candidates.size();
        tot_h += co.het_snps.size();
        tot_b += co.depth_bins.size();
    }
    res.candidates.reserve(tot_c);
    res.het_snps.reserve(tot_h);
    res.depth_bins.reserve(tot_b);
    for (auto& co : chunk_outs) {
        for (auto& c : co.candidates) res.candidates.push_back(std::move(c));
        for (auto& hs : co.het_snps) res.het_snps.push_back(hs);
        for (auto& db : co.depth_bins) res.depth_bins.push_back(std::move(db));
        res.callable_bp += co.callable_bp;
    }

    // Refine duplex error rate from candidate sites if calibration probes saw few duplex pairs
    if (res.channel.duplex_detected && merged_cal.dup_site_pairs < 10000) {
        uint64_t dp_p = merged_cal.dup_site_pairs;
        uint64_t dp_disc = merged_cal.dup_site_disc;
        uint64_t dp_alt1 = merged_cal.dup_site_alt_bg;
        for (const auto& cc : res.candidates) {
            if (cc.counts.t_n_dup_tot > 0) {
                dp_p += static_cast<uint64_t>(cc.counts.t_n_dup_tot);
                dp_disc += static_cast<uint64_t>(cc.counts.t_k_disc);
                if (cc.counts.t_k_dup == 1) dp_alt1 += 1;
            }
        }
        if (dp_p > 0) {
            res.channel.eps_ss = std::clamp((static_cast<double>(dp_disc) + 2.0) / (2.0 * static_cast<double>(dp_p) + 1000.0), 1e-4, 0.05);
            double mu_d = std::max(1e-7, (res.channel.eps_ss * res.channel.eps_ss) / 3.0);
            res.channel.eps_dup = std::clamp((static_cast<double>(dp_alt1) + 0.05) / (static_cast<double>(dp_p) + 0.05 / mu_d), 1e-7, 1e-3);
        }
    }

    auto score_all_candidates = [&]() {
        const int64_t nc = static_cast<int64_t>(res.candidates.size());
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(n_threads) if(nc >= 256)
#endif
        for (int64_t i = 0; i < nc; ++i) {
            auto& cc = res.candidates[static_cast<size_t>(i)];
            cc.score = score_somatic_locus(cc.counts, res.channel);
        }
    };
    // Pass 1 scoring at tin_fraction = 0
    score_all_candidates();

    // Empirical-Bayes EM for continuous Tumor-in-Normal (alpha_TiN in [0, 0.25])
    int n_iter = 1;
    if (has_normal && !res.candidates.empty()) {
        // Identify candidates with strong tumor-only somatic support and low normal VAF (<= 0.15)
        std::vector<size_t> tin_pool;
        for (size_t i = 0; i < res.candidates.size(); ++i) {
            const auto& cc = res.candidates[i];
            const auto& c = cc.counts;
            int32_t t_alt = c.t_ss_alt + c.t_k_dup;
            int32_t t_dp = t_alt + c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
            if (c.is_indel || t_alt < 6 || t_dp < 20 || c.n_dp < 15) continue;
            double f_t = static_cast<double>(t_alt) / static_cast<double>(t_dp);
            if (f_t < 0.08) continue;
            if (static_cast<double>(c.n_alt) > 0.15 * static_cast<double>(c.n_dp)) continue;
            // Check clean tumor-only covariates (no orientation/strand/end/clip/bq/mq/nm/multi artifact)
            if (cc.score.filter == FilterCode::PASS
                || cc.score.filter == FilterCode::ARTIFACT_SHARED
                || cc.score.filter == FilterCode::LOW_EV) {
                LocusCounts c_to = c;
                c_to.has_normal = false;
                auto s_to = score_somatic_locus(c_to, res.channel);
                // Require strong tumor somatic-vs-null & somatic-vs-artifact support
                if (s_to.ll_somatic - s_to.ll_null > 18.0 && s_to.ll_somatic - s_to.ll_art > 2.0) {
                    tin_pool.push_back(i);
                }
            }
        }
        if (tin_pool.size() >= 3) {
            double alpha = 0.0;
            bool tin_conv = false;
            for (int it = 0; it < 20; ++it) {
                ++n_iter;
                double num = 0.0;
                double den = 0.0;
                for (size_t idx : tin_pool) {
                    const auto& c = res.candidates[idx].counts;
                    int32_t t_alt = c.t_ss_alt + c.t_k_dup;
                    int32_t t_dp = t_alt + c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
                    double f_t = static_cast<double>(t_alt) / static_cast<double>(t_dp);
                    double e_n = res.channel.eps_n[sub_idx(c.ref_idx, c.alt_idx)];
                    // Responsibility that site is true somatic+TiN (vs shared artifact)
                    double pn = clamp_prob(e_n + std::max(alpha, 0.005) * f_t, 1e-6);
                    double ll_s = log_betabinom(c.n_alt, c.n_dp, 250.0 * pn, 250.0 * (1.0 - pn))
                                + std::log(res.channel.pi_som);
                    double ll_a = log_betabinom(c.n_alt, c.n_dp, 0.05 + 40.0 * f_t, 0.05 + 40.0 * (1.0 - f_t))
                                + std::log(res.channel.pi_art_shared);
                    double r_s = std::exp(ll_s - logsumexp2(ll_s, ll_a));
                    // Excess normal alt reads attributable to TiN (above background e_n)
                    double excess = std::max(0.0, static_cast<double>(c.n_alt) - static_cast<double>(c.n_dp) * e_n);
                    num += r_s * excess;
                    den += r_s * static_cast<double>(c.n_dp) * f_t;
                }
                // Sparsity-preserving shrinkage (Beta(0.5, 40) style) so single-read noise stays 0
                double new_alpha = (den > 50.0 && num > 1.5) ? std::clamp((num - 1.0) / (den + 40.0), 0.0, 0.25) : 0.0;
                if (std::abs(new_alpha - alpha) < 1e-5) { alpha = new_alpha; tin_conv = true; break; }
                alpha = new_alpha;
            }
            res.channel.tin_fraction = alpha;
            res.converged = res.converged && tin_conv;
            if (alpha > 1e-4) {
                score_all_candidates();
            }
        }
    }
    // Joint Empirical-Bayes EM for SNV mixture priors (pi_som, pi_art_orient, pi_art_strand, pi_art_end, pi_art_shared;
    // conjugate Beta shrinkage toward {1.5e-6, 1e-7, 5e-7}) and Hierarchical-Bayes (BMA) somatic VAF prior.
    // Instead of method-of-moments shrinkage with a fixed pseudo-count w0 (which can collapse on sparse nulls) or
    // floored Horvitz-Thompson weights for SNVs (which bias ultra-low-VAF pi_som downward; pi_som_indel retains the floored update below), we average over a canonical
    // grid of Beta(mu * conc, (1 - mu) * conc) priors plus the broad Beta(0.7, 1.4) baseline under a unit-information
    // conjugate KL prior (kVafPriorInfo = 2.0) using exact Gamma-Poisson thinned-process marginal evidence,
    // and update pi_som with the exact conjugate posterior mean (S + a0_pi) / (N * p_det_bar + n0_pi).
    // pi_som_indel and pi_art_shared_indel are updated jointly on uniquely mappable (rep_bin == 0) indels.
    if (res.callable_bp > 0 && !res.candidates.empty()) {
        const double n0_pi = 2.0e6;
        const double n_call = static_cast<double>(res.callable_bp);
        constexpr int kNumMu = 9;                        // Number of log-spaced mean nodes in the BMA Beta VAF-prior grid.
        constexpr int kNumConc = 4;                      // Number of log-spaced concentration nodes in the BMA Beta VAF-prior grid.
        constexpr int kNumVafModels = 1 + kNumMu * kNumConc; // Total BMA models: broad baseline Beta(0.7, 1.4) plus 9 x 4 grid.
        static constexpr std::array<double, kNumMu> kVafMuGrid = {
            0.005, 0.012, 0.025, 0.05, 0.10, 0.18, 0.30, 0.48, 0.70
        };
        static constexpr std::array<double, kNumConc> kVafConcGrid = {
            2.5, 6.0, 15.0, 40.0
        };
        std::array<std::array<double, kVafGrid>, kNumVafModels> lw_models{};
        std::array<std::array<double, kVafGrid>, kNumVafModels> w_models{};
        std::array<double, kNumVafModels> log_p0{};
        // Unit-information conjugate prior (1 pseudo-observation per free Beta parameter alpha, beta).
        constexpr double kVafPriorInfo = 2.0;            // Unit-information conjugate prior weight (dim = 2 for Beta alpha, beta).
        lw_models[0] = make_vaf_logw(0.7, 1.4);
        int mi = 1;
        for (int imu = 0; imu < kNumMu; ++imu) {
            for (int ic = 0; ic < kNumConc; ++ic) {
                double a_m = kVafMuGrid[imu] * kVafConcGrid[ic];
                double b_m = (1.0 - kVafMuGrid[imu]) * kVafConcGrid[ic];
                lw_models[mi] = make_vaf_logw(a_m, b_m);
                ++mi;
            }
        }
        for (int m = 0; m < kNumVafModels; ++m) {
            for (int g = 0; g < kVafGrid; ++g) w_models[m][g] = std::exp(lw_models[m][g]);
        }
        for (int m = 0; m < kNumVafModels; ++m) {
            double kl = 0.0;
            for (int g = 0; g < kVafGrid; ++g) {
                kl += w_models[0][g] * (lw_models[0][g] - lw_models[m][g]);
            }
            log_p0[m] = -kVafPriorInfo * std::max(0.0, kl);
        }
        auto binom_ge2 = [](double dn, double f) -> double {
            if (dn < 2.0) return 1.0;
            double lq = std::log1p(-f);
            double x = -dn * lq;
            double p1 = dn * f * std::exp((dn - 1.0) * lq);
            return std::clamp(-std::expm1(-x) - p1, 1e-12, 1.0);
        };
        double n_bar = (merged_cal.t_call_sites > 0)
            ? std::max(2.0, static_cast<double>(merged_cal.t_cov_dpsum) / static_cast<double>(merged_cal.t_call_sites))
            : 30.0;
        // Jeffreys prior shape a0 = 0.5 for the Poisson somatic mutation rate pi_som ~ Gamma(0.5, n0_pi).
        const double a0_pi = 0.5;
        std::array<double, kVafGrid> pdet_bar_g{};
        for (int g = 0; g < kVafGrid; ++g) pdet_bar_g[g] = binom_ge2(n_bar, kVafPts[g]);
        std::array<double, kNumVafModels> pdet_bar_m{};
        for (int m = 0; m < kNumVafModels; ++m) {
            double s = 0.0;
            for (int g = 0; g < kVafGrid; ++g) s += w_models[m][g] * pdet_bar_g[g];
            pdet_bar_m[m] = std::clamp(s, 1e-12, 1.0);
        }

        double hp_all_sum = static_cast<double>(merged_cal.hp_tot[0] + merged_cal.hp_tot[1] + merged_cal.hp_tot[2] + merged_cal.hp_tot[3]);
        const double rb0_ind_frac = (hp_all_sum > 100.0) ? std::clamp(static_cast<double>(merged_cal.hp_tot[0]) / hp_all_sum, 0.5, 1.0) : 1.0;
        std::array<double, kVafGrid> vp{};
        std::array<double, kVafGrid> lvp_minus_old{};
        bool eb_conv = false;
        for (int it = 0; it < 100; ++it) {
            const auto lw_old = res.channel.lw_som;
            std::array<double, kNumVafModels> log_ev = log_p0;
            double sum_r_or = 0.0;
            double sum_r_str = 0.0;
            double sum_r_end = 0.0;
            double sum_r_sh = 0.0;
            double sum_r_rb0 = 0.0;
            double sum_r_ind_rb0 = 0.0;
            double sum_r_ind_sh = 0.0;
            double sum_w_ind = 0.0;
            for (const auto& cc : res.candidates) {
                const auto& c = cc.counts;
                if (c.rep_bin != 0) continue;
                // Estimate mixture priors on uniquely mapped loci so paralogous/segdup regions do not inflate artifact priors.
                if (c.mq_alt[2] <= c.mq_alt[0] + c.mq_alt[1]) continue;
                if (c.is_indel) {
                    double ri = cc.score.post;
                    sum_r_ind_rb0 += ri;
                    if (c.n_alt > 0 && (c.n_dp == 0 || c.n_alt * 20 < c.n_dp * 3)) {
                        sum_r_ind_sh += static_cast<double>(cc.score.post_shared);
                    }
                    if (ri >= 1e-4) {
                        int32_t ta = c.t_ss_alt + c.t_k_dup;
                        int32_t td = ta + c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
                        score_somatic_locus(c, res.channel, vp.data());
                        double dn = static_cast<double>(std::max(1, td));
                        for (int g = 0; g < kVafGrid; ++g) {
                            double q_det = 1.0;
                            if (td >= 2) {
                                double f = kVafPts[g];
                                double log_q = std::log1p(-f);
                                double p0 = std::exp(dn * log_q);
                                double p1 = dn * f * std::exp((dn - 1.0) * log_q);
                                q_det = std::clamp(1.0 - p0 - p1, 0.20, 1.0);
                            }
                            sum_w_ind += (ri * vp[g]) / q_det;
                        }
                    }
                    continue;
                }
                double r = cc.score.post;
                sum_r_rb0 += r;
                sum_r_or += static_cast<double>(cc.score.post_orient);
                sum_r_str += static_cast<double>(cc.score.post_strand);
                sum_r_end += static_cast<double>(cc.score.post_end);
                // Exclude germline-level normal VAF (>= 0.15) already modeled by H_ghet.
                if (c.n_alt > 0 && (c.n_dp == 0 || c.n_alt * 20 < c.n_dp * 3)) {
                    sum_r_sh += static_cast<double>(cc.score.post_shared);
                }
                if (r < 1e-4) continue;
                int32_t ta = c.t_ss_alt + c.t_k_dup;
                int32_t td = ta + c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
                if (td < 2) continue;
                score_somatic_locus(c, res.channel, vp.data());
                int n_act = 0;
                int act_idx[kVafGrid];
                for (int g = 0; g < kVafGrid; ++g) {
                    if (vp[g] > 1e-250) {
                        lvp_minus_old[n_act] = std::log(vp[g]) - lw_old[g];
                        act_idx[n_act] = g;
                        ++n_act;
                    }
                }
                if (n_act == 0) continue;
                for (int m = 0; m < kNumVafModels; ++m) {
                    double mx = kNegInf;
                    for (int ai = 0; ai < n_act; ++ai) {
                        double t = lvp_minus_old[ai] + lw_models[m][act_idx[ai]];
                        if (t > mx) mx = t;
                    }
                    double s = 0.0;
                    for (int ai = 0; ai < n_act; ++ai) {
                        s += std::exp(lvp_minus_old[ai] + lw_models[m][act_idx[ai]] - mx);
                    }
                    log_ev[m] += r * (mx + std::log(s));
                }
            }
            // Exact Gamma-Poisson thinned-process marginal evidence:
            // integral pi^(S + a0 - 1) exp(-(n0_pi + n_call * p_det_m) * pi) dpi = Gamma(S + a0) / (n0_pi + n_call * p_det_m)^(S + a0)
            for (int m = 0; m < kNumVafModels; ++m) {
                log_ev[m] -= (sum_r_rb0 + a0_pi) * std::log(n0_pi + n_call * pdet_bar_m[m]);
            }
            double lz_ev = logsumexp_arr(log_ev.data(), kNumVafModels);
            std::array<double, kNumVafModels> lpost_m{};
            for (int m = 0; m < kNumVafModels; ++m) lpost_m[m] = log_ev[m] - lz_ev;
            std::array<double, kVafGrid> lw_new{};
            for (int g = 0; g < kVafGrid; ++g) {
                double buf[kNumVafModels];
                for (int m = 0; m < kNumVafModels; ++m) buf[m] = lpost_m[m] + lw_models[m][g];
                lw_new[g] = logsumexp_arr(buf, kNumVafModels);
            }
            double lz_w = logsumexp_arr(lw_new.data(), kVafGrid);
            double mean_v = 0.0, var_v = 0.0, p_det_bar = 0.0;
            for (int g = 0; g < kVafGrid; ++g) {
                lw_new[g] -= lz_w;
                double wg = std::exp(lw_new[g]);
                mean_v += wg * kVafPts[g];
                p_det_bar += wg * pdet_bar_g[g];
            }
            for (int g = 0; g < kVafGrid; ++g) {
                double wg = std::exp(lw_new[g]);
                double d = kVafPts[g] - mean_v;
                var_v += wg * d * d;
            }
            p_det_bar = std::clamp(p_det_bar, 1e-6, 1.0);
            double conc_v = std::clamp(mean_v * (1.0 - mean_v) / std::max(1e-6, var_v) - 1.0, 1.0, kVafConcGrid.back());
            double new_a = mean_v * conc_v;
            double new_b = (1.0 - mean_v) * conc_v;

            double new_pi = std::clamp((sum_r_rb0 + a0_pi) / (n_call * p_det_bar + n0_pi), 3.0e-7, 2.0e-3);
            double new_pi_or = std::clamp((0.5 * sum_r_or + 0.2) / (n_call + n0_pi), 1.0e-7, 2.0e-4);
            double new_pi_str = std::clamp((0.5 * sum_r_str + 0.2) / (n_call + n0_pi), 1.0e-7, 2.0e-4);
            double new_pi_end = std::clamp((sum_r_end + 0.2) / (n_call + n0_pi), 1.0e-7, 2.0e-4);
            double new_pi_sh = std::clamp((sum_r_sh + 1.0) / (n_call + n0_pi), 5.0e-7, 2.0e-4);
            double p_det_ind = (sum_w_ind > 1e-6) ? std::clamp(sum_r_ind_rb0 / sum_w_ind, 0.35, 1.0) : 1.0;
            double n_call_ind0 = n_call * rb0_ind_frac;
            double new_pi_ind = std::clamp((sum_r_ind_rb0 / p_det_ind + 3.0) / (n_call_ind0 + n0_pi), 3.0e-7, 2.0e-3);
            double new_pi_sh_ind = std::clamp((sum_r_ind_sh + 1.0) / (n_call + n0_pi), 5.0e-7, 2.0e-4);
            double dlp = std::abs(std::log(new_pi) - std::log(res.channel.pi_som));
            double dlpo = std::abs(std::log(new_pi_or) - std::log(res.channel.pi_art_orient));
            double dlpst = std::abs(std::log(new_pi_str) - std::log(res.channel.pi_art_strand));
            double dlpe = std::abs(std::log(new_pi_end) - std::log(res.channel.pi_art_end));
            double dlps = std::abs(std::log(new_pi_sh) - std::log(res.channel.pi_art_shared));
            double dlpi = std::abs(std::log(new_pi_ind) - std::log(res.channel.pi_som_indel));
            double dlpsi = std::abs(std::log(new_pi_sh_ind) - std::log(res.channel.pi_art_shared_indel));
            double dlw = 0.0;
            for (int g = 0; g < kVafGrid; ++g) dlw = std::max(dlw, std::abs(lw_new[g] - lw_old[g]));
            res.channel.pi_som = new_pi;
            res.channel.pi_art_orient = new_pi_or;
            res.channel.pi_art_strand = new_pi_str;
            res.channel.pi_art_end = new_pi_end;
            res.channel.pi_art_shared = new_pi_sh;
            res.channel.pi_som_indel = new_pi_ind;
            res.channel.pi_art_shared_indel = new_pi_sh_ind;
            res.channel.vaf_alpha = new_a;
            res.channel.vaf_beta = new_b;
            res.channel.lw_som = lw_new;
            if (dlp < 0.02 && dlpo < 0.05 && dlpst < 0.05 && dlpe < 0.05 && dlps < 0.05 && dlpi < 0.02 && dlpsi < 0.05 && dlw < 0.03) {
                score_all_candidates();
                eb_conv = true;
                break;
            }
            ++n_iter;
            score_all_candidates();
        }
        res.converged = res.converged && eb_conv;
    }

    res.n_iter = n_iter;
    return res;
}

#endif  // SOLVUS_HAVE_HTSLIB

}  // namespace solvus
