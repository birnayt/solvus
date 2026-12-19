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
    if (d <= 8) return 0;
    if (d <= 18) return 1;
    return 2;
}

inline int effective_mapq(const bam1_t* b) noexcept {
    int mq = static_cast<int>(b->core.qual);
    const uint8_t* as_tag = bam_aux_get(b, "AS");
    const uint8_t* xs_tag = bam_aux_get(b, "XS");
    if (as_tag && xs_tag) {
        int64_t gap = bam_aux2i(as_tag) - bam_aux2i(xs_tag);
        if (gap <= 10) {
            int sub_mq = static_cast<int>(std::max<int64_t>(0, gap * 3));
            if (sub_mq < mq) mq = sub_mq;
        }
    }
    return std::clamp(mq, 0, 254);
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
    if (m < 15) return 0;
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
    uint64_t n_reads_mi = 0;
    uint64_t n_dup_pairs = 0;
    uint64_t n_ss_mols = 0;

    std::array<uint64_t, 4> ref_f1r2{};
    std::array<uint64_t, 4> ref_f2r1{};
    std::array<uint64_t, 12> err_f1r2{};
    std::array<uint64_t, 12> err_f2r1{};

    // Overdispersion sufficient stats per directed substitution over low-VAF sites (dp>=15, k/dp<0.12)
    std::array<uint64_t, 12> od_sites{};
    std::array<uint64_t, 12> od_sum_k{};
    std::array<uint64_t, 12> od_sum_k2{};
    std::array<uint64_t, 12> od_sum_n{};
    std::array<uint64_t, 12> od_sum_n2{};

    std::array<uint64_t, 4> n_ref_tot{};
    std::array<uint64_t, 12> n_err_tot{};

    std::array<uint64_t, 4> rep_snv_tot{};
    std::array<uint64_t, 4> rep_snv_err{};
    std::array<uint64_t, 4> rep_od_sites{};
    std::array<uint64_t, 4> rep_od_k{};
    std::array<uint64_t, 4> rep_od_k2{};
    std::array<uint64_t, 4> rep_od_n{};
    std::array<uint64_t, 4> rep_od_n2{};
    std::array<uint64_t, 4> hp_tot{};
    std::array<uint64_t, 4> hp_ins{};
    std::array<uint64_t, 4> hp_del{};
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
        n_reads_mi += o.n_reads_mi;
        n_dup_pairs += o.n_dup_pairs;
        n_ss_mols += o.n_ss_mols;
        for (int i = 0; i < 4; ++i) {
            ref_f1r2[i] += o.ref_f1r2[i];
            ref_f2r1[i] += o.ref_f2r1[i];
            n_ref_tot[i] += o.n_ref_tot[i];
        }
        for (int i = 0; i < 12; ++i) {
            err_f1r2[i] += o.err_f1r2[i];
            err_f2r1[i] += o.err_f2r1[i];
            od_sites[i] += o.od_sites[i];
            od_sum_k[i] += o.od_sum_k[i];
            od_sum_k2[i] += o.od_sum_k2[i];
            od_sum_n[i] += o.od_sum_n[i];
            od_sum_n2[i] += o.od_sum_n2[i];
            n_err_tot[i] += o.n_err_tot[i];
        }
        for (int i = 0; i < 4; ++i) {
            rep_snv_tot[i] += o.rep_snv_tot[i];
            rep_snv_err[i] += o.rep_snv_err[i];
            rep_od_sites[i] += o.rep_od_sites[i];
            rep_od_k[i] += o.rep_od_k[i];
            rep_od_k2[i] += o.rep_od_k2[i];
            rep_od_n[i] += o.rep_od_n[i];
            rep_od_n2[i] += o.rep_od_n2[i];
            hp_tot[i] += o.hp_tot[i];
            hp_ins[i] += o.hp_ins[i];
            hp_del[i] += o.hp_del[i];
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
            res = {x.allele, x.bq, x.mq, x.f1r2, x.is_rev, x.end_b, x.clip_b, x.nm_b, 0};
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
        // Deterministic representative among supporting reads (highest BQ, then lowest index)
        size_t rep = l;
        uint8_t max_bq = 0, max_mq = 0;
        for (size_t i = l; i < r; ++i) {
            if (raw[i].allele != best_a) continue;
            if (raw[i].bq > max_bq) {
                max_bq = raw[i].bq;
                rep = i;
            }
            if (raw[i].mq > max_mq) max_mq = raw[i].mq;
        }
        const auto& x = raw[rep];
        res = {best_a, std::min<uint8_t>(42, max_bq), max_mq, x.f1r2, x.is_rev, x.end_b, x.clip_b, x.nm_b, 0};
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
                out.obs.push_back({x.allele, x.bq, x.mq, x.f1r2, x.is_rev, x.end_b, x.clip_b, x.nm_b, 0});
            } else {
                // Usually 2 overlapping reads (R1 and R2)
                const auto& a = raw[i];
                const auto& b = raw[i + 1];
                if (j - i == 2 && a.allele != b.allele) {
                    int diff = static_cast<int>(a.bq) - static_cast<int>(b.bq);
                    if (diff >= 15) {
                        out.obs.push_back({a.allele, a.bq, a.mq, a.f1r2, a.is_rev, a.end_b, a.clip_b, a.nm_b, 0});
                    } else if (diff <= -15) {
                        out.obs.push_back({b.allele, b.bq, b.mq, b.f1r2, b.is_rev, b.end_b, b.clip_b, b.nm_b, 0});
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
                    CollapsedObs d = (ca.bq >= cb.bq) ? ca : cb;
                    d.bq = std::min<uint8_t>(45, std::max(ca.bq, cb.bq));
                    d.mq = std::max(ca.mq, cb.mq);
                    d.is_duplex = 1;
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
    std::vector<uint16_t> t_ins(static_cast<size_t>(L), 0);
    std::vector<uint16_t> t_del(static_cast<size_t>(L), 0);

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
        const uint32_t* cigar = bam_get_cigar(b);
        uint32_t nc = b->core.n_cigar;
        int mq = effective_mapq(b);
        bool f1r2 = is_f1r2_read(fl);
        bool is_rev = (fl & BAM_FREVERSE) != 0;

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
        rp = rstart;
        qp = 0;
        for (uint32_t ci = 0; ci < nc; ++ci) {
            int op = bam_cigar_op(cigar[ci]);
            int ln = bam_cigar_oplen(cigar[ci]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                for (int k = 0; k < ln; ++k) {
                    int64_t g = rp + k;
                    if (g >= iv.start0 && g < iv.end0) {
                        int qb = seq4_to_idx(bam_seqi(seq, qp + k));
                        int rb = base_to_idx(ref[static_cast<size_t>(g - rs0)]);
                        if (qb >= 0 && rb >= 0) {
                            int bq = qual[qp + k];
                            size_t off = static_cast<size_t>(g - iv.start0);
                            if (t_cnt[off * 4 + qb] < 65535) ++t_cnt[off * 4 + qb];
                            if (bq >= 30 && mq >= 30) {
                                if (f1r2) { if (t_f1[off * 4 + qb] < 65535) ++t_f1[off * 4 + qb]; }
                                else { if (t_f2[off * 4 + qb] < 65535) ++t_f2[off * 4 + qb]; }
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
                                    static_cast<uint8_t>((fl & BAM_FREAD2) != 0)});
                            }
                        }
                    }
                }
                rp += ln; qp += ln;
            } else if (op == BAM_CINS) {
                int64_t anc = rp - 1;
                if (mq >= 20 && anc >= iv.start0 && anc < iv.end0) {
                    size_t off = static_cast<size_t>(anc - iv.start0);
                    if (t_ins[off] < 65535) ++t_ins[off];
                }
                qp += ln;
            } else if (op == BAM_CDEL) {
                int64_t anc = rp - 1;
                if (mq >= 20 && anc >= iv.start0 && anc < iv.end0) {
                    size_t off = static_cast<size_t>(anc - iv.start0);
                    if (t_del[off] < 65535) ++t_del[off];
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
        }
        if (t_ins[off] * 5 < dp && t_del[off] * 5 < dp) {
            st.hp_tot[rbin] += dp;
            st.hp_ins[rbin] += t_ins[off];
            st.hp_del[rbin] += t_del[off];
        }
    }

    // Normal calibration (if present)
    if (h.nf && h.ni) {
        int ntid = sam_hdr_name2tid(h.nh.get(), iv.chrom.c_str());
        if (ntid >= 0) {
            std::vector<uint16_t> n_cnt(static_cast<size_t>(L) * 4, 0);
            std::vector<uint16_t> n_ins(static_cast<size_t>(L), 0);
            std::vector<uint16_t> n_del(static_cast<size_t>(L), 0);
            HtsItrPtr nitr(sam_itr_queryi(h.ni.get(), ntid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.end0)));
            while (nitr && safe_sam_itr_next(h.nf.get(), nitr.get(), b) >= 0) {
                uint16_t fl = b->core.flag;
                if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                parse_umi_tag(b, has_mi, mih, mis);
                if (!has_mi && (fl & BAM_FDUP)) continue;
                if (effective_mapq(b) < 25) continue;
                const uint8_t* seq = bam_get_seq(b);
                const uint8_t* qual = bam_get_qual(b);
                const uint32_t* cigar = bam_get_cigar(b);
                int64_t rp = b->core.pos;
                int32_t qp = 0;
                for (uint32_t ci = 0; ci < b->core.n_cigar; ++ci) {
                    int op = bam_cigar_op(cigar[ci]);
                    int ln = bam_cigar_oplen(cigar[ci]);
                    if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                        for (int k = 0; k < ln; ++k) {
                            int64_t g = rp + k;
                            if (g >= iv.start0 && g < iv.end0 && qual[qp + k] >= 20) {
                                int qb = seq4_to_idx(bam_seqi(seq, qp + k));
                                if (qb >= 0) {
                                    size_t off = static_cast<size_t>(g - iv.start0);
                                    if (n_cnt[off * 4 + qb] < 65535) ++n_cnt[off * 4 + qb];
                                }
                            }
                        }
                        rp += ln; qp += ln;
                    } else if (op == BAM_CINS) {
                        int64_t anc = rp - 1;
                        if (anc >= iv.start0 && anc < iv.end0 && n_ins[anc - iv.start0] < 65535) ++n_ins[anc - iv.start0];
                        qp += ln;
                    } else if (op == BAM_CDEL) {
                        int64_t anc = rp - 1;
                        if (anc >= iv.start0 && anc < iv.end0 && n_del[anc - iv.start0] < 65535) ++n_del[anc - iv.start0];
                        rp += ln;
                    } else if (op == BAM_CSOFT_CLIP) {
                        qp += ln;
                    } else if (op == BAM_CREF_SKIP) {
                        rp += ln;
                    }
                }
            }
            for (int64_t off = 0; off < L; ++off) {
                int rb = base_to_idx(ref[static_cast<size_t>(iv.start0 + off - rs0)]);
                if (rb < 0) continue;
                uint32_t dp = n_cnt[off * 4] + n_cnt[off * 4 + 1] + n_cnt[off * 4 + 2] + n_cnt[off * 4 + 3];
                if (dp < 10) continue;
                uint32_t alt = dp - n_cnt[off * 4 + rb];
                if (alt * 20 >= dp * 3) continue;
                st.n_ref_tot[rb] += n_cnt[off * 4 + rb];
                for (int a = 0; a < 4; ++a) {
                    if (a != rb) st.n_err_tot[sub_idx(rb, a)] += n_cnt[off * 4 + a];
                }
                int rbin = tandem_repeat_bin(ref, iv.start0 + off - rs0);
                if (n_ins[off] * 5 < dp && n_del[off] * 5 < dp) {
                    st.n_hp_tot[rbin] += dp;
                    st.n_hp_ins[rbin] += n_ins[off];
                    st.n_hp_del[rbin] += n_del[off];
                }
            }
        }
    }
}

inline ChannelModel fit_channel_model(const CalStats& st) {
    ChannelModel ch;
    ch.has_umi = (st.n_reads > 0 && st.n_reads_mi * 20 >= st.n_reads);
    ch.cal_dup_pairs = st.n_dup_pairs;
    ch.cal_ss_mols = st.n_ss_mols;
    ch.cal_disc_pairs = st.dup_site_disc;
    ch.duplex_detected = ch.has_umi && (st.n_dup_pairs >= 20) && (st.n_dup_pairs * 20 >= st.n_dup_pairs + st.n_ss_mols);
    if (st.bg_ref_tot > 0) {
        ch.bg_f1r2 = static_cast<double>(st.bg_ref_f1r2 + 5) / static_cast<double>(st.bg_ref_tot + 10);
        ch.bg_fwd = static_cast<double>(st.bg_ref_fwd + 5) / static_cast<double>(st.bg_ref_tot + 10);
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
            ch.eps_f1r2[si] = std::clamp(e1, 1.0e-4, 0.08);
            ch.eps_f2r1[si] = std::clamp(e2, 1.0e-4, 0.08);

            double en = (dn > 100.0)
                ? (static_cast<double>(st.n_err_tot[si]) + 1.0) / (dn + 10000.0)
                : 0.5 * (ch.eps_f1r2[si] + ch.eps_f2r1[si]);
            ch.eps_n[si] = std::clamp(en, 1.0e-4, 0.08);

            // Fixed conservative Beta-Binomial concentrations (avoids tail-trim bias and LOH leakage from germline hets).
            ch.kappa_sub[si] = 2500.0;
            ch.kappa_n[si] = 1500.0;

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

    // Tandem-repeat-stratified SNV & indel calibration (0=unique, 1=mild, 2=moderate, 3=long STR/homopolymer)
    double base_snv_e = (st.rep_snv_tot[0] > 1000)
        ? std::max(2e-4, static_cast<double>(st.rep_snv_err[0] + 10) / static_cast<double>(st.rep_snv_tot[0] + 20000))
        : 6e-4;
    const double snv_m0[4] = {1.0, 2.0, 8.0, 25.0};
    // Fixed conservative per-repeat-bin SNV Beta-Binomial concentrations (no tail-trimmed fitting).
    const double snv_k_fixed[4] = {2500.0, 800.0, 60.0, 15.0};
    const double ind_p0_i[4] = {1e-4, 6e-4, 6e-3, 3.5e-2};
    const double ind_p0_d[4] = {1.2e-4, 8e-4, 8e-3, 4.5e-2};
    const double ind_k_i[4] = {600.0, 140.0, 18.0, 5.0};
    const double ind_k_d[4] = {550.0, 120.0, 16.0, 4.5};
    const double pseudo_rep[4] = {20000.0, 5000.0, 1500.0, 500.0};
    for (int h = 0; h < 4; ++h) {
        double stot = static_cast<double>(st.rep_snv_tot[h]);
        double ps = pseudo_rep[h];
        double er = (static_cast<double>(st.rep_snv_err[h]) + ps * base_snv_e * snv_m0[h]) / (stot + ps);
        ch.rep_snv_mult[h] = (h == 0) ? 1.0 : std::clamp(std::max(snv_m0[h] * 0.6, er / base_snv_e), 1.0, 80.0);
        ch.rep_snv_kappa[h] = snv_k_fixed[h];

        double dt = static_cast<double>(st.hp_tot[h]);
        double ei = (static_cast<double>(st.hp_ins[h]) + ps * ind_p0_i[h]) / (dt + ps);
        double ed = (static_cast<double>(st.hp_del[h]) + ps * ind_p0_d[h]) / (dt + ps);
        ch.eps_ins[h] = std::clamp(ei, 1e-4, 0.25);
        ch.eps_del[h] = std::clamp(ed, 1e-4, 0.30);
        double dn = static_cast<double>(st.n_hp_tot[h]);
        ch.eps_ins_n[h] = (dn > 100.0)
            ? std::clamp((static_cast<double>(st.n_hp_ins[h]) + ps * ind_p0_i[h]) / (dn + ps), 1e-4, 0.25)
            : ch.eps_ins[h];
        ch.eps_del_n[h] = (dn > 100.0)
            ? std::clamp((static_cast<double>(st.n_hp_del[h]) + ps * ind_p0_d[h]) / (dn + ps), 1e-4, 0.30)
            : ch.eps_del[h];
        ch.kappa_ins[h] = ind_k_i[h];
        ch.kappa_del[h] = ind_k_d[h];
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
    constexpr int64_t kPad = 256;
    constexpr int64_t kRightIndelPad = 100;
    int64_t Lext = L + kRightIndelPad;
    int64_t rs0 = std::max<int64_t>(0, iv.start0 - kPad);
    std::string ref = fetch_ref_upper(h.fai.get(), iv.chrom, rs0, iv.end0 + kPad + kRightIndelPad);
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

    std::vector<uint16_t> n_cnt;
    std::vector<uint16_t> n_clean_cnt;
    std::vector<uint16_t> n_indel;
    if (has_normal) {
        n_cnt.assign(static_cast<size_t>(L) * 4, 0);
        n_clean_cnt.assign(static_cast<size_t>(L) * 4, 0);
        n_indel.assign(static_cast<size_t>(Lext), 0);
    }

    bam1_t* b = h.b.get();
    {
        HtsItrPtr itr(sam_itr_queryi(h.ti.get(), tid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.end0 + kRightIndelPad)));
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
            const uint8_t* seq = bam_get_seq(b);
            const uint8_t* qual = bam_get_qual(b);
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
                        int64_t g = rp + k;
                        int qb = seq4_to_idx(bam_seqi(seq, qp + static_cast<int32_t>(k)));
                        if (qb >= 0) {
                            size_t off = static_cast<size_t>(g - iv.start0);
                            if (t_cnt[off * 4 + qb] < 65535) ++t_cnt[off * 4 + qb];
                            int bq = qual[qp + k];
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
                    qp += ln;
                } else if (op == BAM_CREF_SKIP) {
                    rp += ln;
                }
            }
        }
    }

    if (has_normal && h.nf && h.ni) {
        int ntid = sam_hdr_name2tid(h.nh.get(), iv.chrom.c_str());
        if (ntid >= 0) {
            HtsItrPtr itr(sam_itr_queryi(h.ni.get(), ntid, static_cast<hts_pos_t>(iv.start0), static_cast<hts_pos_t>(iv.end0 + kRightIndelPad)));
            while (itr && safe_sam_itr_next(h.nf.get(), itr.get(), b) >= 0) {
                uint16_t fl = b->core.flag;
                if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                if (ch.has_umi) parse_umi_tag(b, has_mi, mih, mis);
                if (!has_mi && (fl & BAM_FDUP)) continue;
                int mq = effective_mapq(b);
                if (mq >= 25 && b->core.pos >= iv.start0 && b->core.pos < iv.end0) {
                    int bi = static_cast<int>((b->core.pos - iv.start0) / kBinBp);
                    out.depth_bins[static_cast<size_t>(bi)].n_reads += 1;
                }
                const uint8_t* seq = bam_get_seq(b);
                const uint8_t* qual = bam_get_qual(b);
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
                            int bq = qual[qp + k];
                            if (mq >= 5 && bq >= 10) {
                                int qb = seq4_to_idx(bam_seqi(seq, qp + static_cast<int32_t>(k)));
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
                        if (mq >= 5 && anc >= iv.start0 && anc < iv.start0 + Lext && n_indel[anc - iv.start0] < 65535) {
                            ++n_indel[anc - iv.start0];
                        }
                        qp += ln;
                    } else if (op == BAM_CDEL) {
                        int64_t anc = rp - 1;
                        if (mq >= 5 && anc >= iv.start0 && anc < iv.start0 + Lext && n_indel[anc - iv.start0] < 65535) {
                            ++n_indel[anc - iv.start0];
                        }
                        rp += ln;
                    } else if (op == BAM_CSOFT_CLIP) {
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
        if (t_indel[off] >= 2) {
            if (has_normal && off < L) {
                uint32_t ndp = n_cnt[off * 4] + n_cnt[off * 4 + 1] + n_cnt[off * 4 + 2] + n_cnt[off * 4 + 3];
                if (ndp >= 15 && n_indel[off] * 10 >= ndp * 3) continue;
            }
            ind_id[static_cast<size_t>(off)] = static_cast<int32_t>(ind_cands.size());
            ind_cands.push_back(iv.start0 + off);
        }
    }

    if (snv_cands.empty() && ind_cands.empty()) return;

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
    } else {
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
                const uint32_t* cigar = bam_get_cigar(b);
                uint32_t nc = b->core.n_cigar;
                uint8_t mq = static_cast<uint8_t>(effective_mapq(b));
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
                            bin_end(ed), bin_clip(cd, has_clip), bin_nm(ex_nm, aln_len), is_r2};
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
                                if (off >= 0 && off < L) {
                                    int32_t sid = snv_id[static_cast<size_t>(off)];
                                    if (sid >= 0) {
                                        int qb = seq4_to_idx(bam_seqi(seq, qp + k));
                                        if (qb >= 0) {
                                            int rb = base_to_idx(ref[static_cast<size_t>(g - rs0)]);
                                            uint8_t bq = qual[qp + k];
                                            auto obs = make_obs(g, qp + k, qb, bq, qb != rb);
                                            if (is_tumor) t_snv_obs[static_cast<size_t>(sid)].push_back(obs);
                                            else n_snv_obs[static_cast<size_t>(sid)].push_back(obs);
                                        }
                                    }
                                }
                                // Indel anchor observation (g is anchor base; check if next CIGAR op right after g is I/D)
                                if (off >= 0 && off < Lext) {
                                    int32_t iid = ind_id[static_cast<size_t>(off)];
                                    if (iid >= 0) {
                                        int32_t ial = 0; // ref (no indel)
                                        uint8_t bq = qual[qp + k];
                                        if (k == ln - 1 && ci + 1 < nc) {
                                            int nop = bam_cigar_op(cigar[ci + 1]);
                                            int nln = bam_cigar_oplen(cigar[ci + 1]);
                                            if (nop == BAM_CINS && nln >= 1 && nln <= 80) {
                                                std::string key = "I:";
                                                key.reserve(2 + static_cast<size_t>(nln));
                                                int bq_sum = 0;
                                                bool ok = true;
                                                for (int j = 0; j < nln; ++j) {
                                                    int ib = seq4_to_idx(bam_seqi(seq, qp + ln + j));
                                                    if (ib < 0) { ok = false; break; }
                                                    key.push_back(idx_to_base(ib));
                                                    bq_sum += qual[qp + ln + j];
                                                }
                                                if (ok) {
                                                    ial = ind_tables[static_cast<size_t>(iid)].intern(key);
                                                    bq = static_cast<uint8_t>(std::clamp(bq_sum / nln, 0, 60));
                                                }
                                            } else if (nop == BAM_CDEL && nln >= 1 && nln <= 80) {
                                                std::string key = "D:" + std::to_string(nln);
                                                ial = ind_tables[static_cast<size_t>(iid)].intern(key);
                                            }
                                        }
                                        if (ial >= 0) {
                                            int own_len = 0;
                                            if (ial > 0 && k == ln - 1 && ci + 1 < nc) {
                                                own_len = bam_cigar_oplen(cigar[ci + 1]);
                                            }
                                            int ed = std::min(qp + k, qlen - 1 - (qp + k));
                                            int cd = 999;
                                            if (sc_left >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_left)));
                                            if (sc_right >= 0) cd = std::min(cd, static_cast<int>(std::abs(g - sc_right)));
                                            int ex_nm = std::max(0, nm_tot - own_len);
                                            RawReadObs obs{mol_h, qh, ial, mis, static_cast<uint8_t>(has_mi), bq, mq, f1r2, is_rev,
                                                bin_end(ed), bin_clip(cd, has_clip), bin_nm(ex_nm, aln_len), is_r2};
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
                    if (o.f1r2) { lc.k_q3_f1r2++; lc.n_q3_f1r2++; }
                    else { lc.k_q3_f2r1++; lc.n_q3_f2r1++; }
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
                    if (o.f1r2) lc.n_q3_f1r2++;
                    else lc.n_q3_f2r1++;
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
                if (o.allele >= 0 && o.allele < 4 && (o.is_duplex || (o.bq >= 8 && o.mq >= 5))) n_all[o.allele]++;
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
    std::map<NormIndelKey, LocusCounts> norm_indels;
    for (size_t iid = 0; iid < ind_cands.size(); ++iid) {
        const auto& tbl = ind_tables[iid];
        if (tbl.keys.empty()) continue;
        int64_t anc = ind_cands[iid];
        if (anc < rs0 || anc >= rs0 + rlen) continue;
        int n_al = static_cast<int>(tbl.keys.size()) + 1;
        collapse_observations(t_ind_obs[iid], n_al, t_lc);

        std::vector<int> n_al_cnt;
        int n_dp_loc = 0;
        int n_any_ind = 0;
        if (has_normal) {
            collapse_observations(n_ind_obs[iid], n_al, n_lc);
            n_al_cnt.assign(static_cast<size_t>(n_al), 0);
            for (const auto& o : n_lc.obs) {
                if (o.allele >= 0 && o.allele < n_al) {
                    n_al_cnt[static_cast<size_t>(o.allele)]++;
                    n_dp_loc++;
                    if (o.allele > 0) n_any_ind++;
                }
            }
            // Also check nearby indels within +/-3 bp in Pass-1 n_indel
            int64_t off = anc - iv.start0;
            for (int d = -3; d <= 3; ++d) {
                if (off + d >= 0 && off + d < Lext) {
                    n_any_ind = std::max(n_any_ind, static_cast<int>(n_indel[static_cast<size_t>(off + d)]));
                }
            }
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
            int64_t npos = anc;
            std::string ra, aa;
            if (is_del) {
                int dlen = std::stoi(key.substr(2));
                if (anc + 1 + dlen > rs0 + rlen) continue;
                ra = ref.substr(static_cast<size_t>(anc - rs0), static_cast<size_t>(1 + dlen));
                aa = ref.substr(static_cast<size_t>(anc - rs0), 1);
            } else {
                std::string iseq = key.substr(2);
                ra = ref.substr(static_cast<size_t>(anc - rs0), 1);
                aa = ra + iseq;
            }
            // Reject IUPAC codes in REF/ALT
            bool valid_seq = true;
            for (char c : ra) if (base_to_idx(c) < 0) valid_seq = false;
            for (char c : aa) if (base_to_idx(c) < 0) valid_seq = false;
            if (!valid_seq || ra == aa) continue;

            normalize_indel(ref, rs0, npos, ra, aa);
            if (npos < iv.start0 || npos >= iv.end0) continue; // owned by adjacent chunk!

            NormIndelKey nk{npos, ra, aa};
            auto& lc = norm_indels[nk];
            bool first = (lc.t_ss_alt + lc.t_k_dup == 0);
            if (first) {
                lc.is_indel = true;
                lc.is_del = is_del;
                lc.has_normal = has_normal;
                lc.hplen = homopolymer_len(ref, npos - rs0);
                lc.rep_bin = tandem_repeat_bin(ref, npos - rs0, 4);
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
                // Merge additional shifted representation's alt reads without double-counting ref
                for (const auto& o : t_lc.obs) {
                    if (o.allele == a) accumulate_cov(lc, o, true);
                }
                if (has_normal) lc.n_alt += n_al_cnt[static_cast<size_t>(a)];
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
            int64_t pos0 = kv.first.pos0;
            const std::string& ra = kv.first.ref;
            const std::string& aa = kv.first.alt;
            int idiff = std::abs(static_cast<int>(aa.size()) - static_cast<int>(ra.size()));
            if (idiff <= 0 || idiff > 80) continue;
            int64_t h_beg = std::max(rs0, pos0 - 200);
            int64_t h_end = std::min(rs0 + rlen, pos0 + static_cast<int64_t>(ra.size()) + 200);
            if (pos0 < h_beg + 20 || pos0 + static_cast<int64_t>(ra.size()) + 20 > h_end) continue;
            std::string rh_s = ref.substr(static_cast<size_t>(h_beg - rs0), static_cast<size_t>(h_end - h_beg));
            size_t loff = static_cast<size_t>(pos0 - h_beg);
            std::string ah_s = rh_s.substr(0, loff) + aa + rh_s.substr(loff + ra.size());
            std::vector<uint8_t> rh(rh_s.size()), ah(ah_s.size());
            for (size_t i = 0; i < rh_s.size(); ++i) rh[i] = encode_base(rh_s[i]);
            for (size_t i = 0; i < ah_s.size(); ++i) ah[i] = encode_base(ah_s[i]);
            auto rh_hp = homopolymer_runs(rh_s);
            auto ah_hp = homopolymer_runs(ah_s);
            int band = std::min(64, std::max(10, idiff + 6));
            auto realign_bam = [&](samFile* sf, hts_idx_t* si_idx, int tid_use, bool is_tum,
                                   int32_t& out_ref, int32_t& out_alt, int32_t& a_f1, int32_t& a_f2,
                                   int32_t& a_fw, int32_t& a_rv, int32_t& r_f1, int32_t& r_f2,
                                   int32_t& r_fw, int32_t& r_rv) {
                out_ref = out_alt = a_f1 = a_f2 = a_fw = a_rv = r_f1 = r_f2 = r_fw = r_rv = 0;
                if (!sf || !si_idx || tid_use < 0) return;
                std::vector<uint64_t> seen_mol;
                HtsItrPtr it(sam_itr_queryi(si_idx, tid_use, static_cast<hts_pos_t>(pos0 - 2), static_cast<hts_pos_t>(pos0 + 3)));
                std::vector<uint8_t> rseq, rqual;
                int seen_cnt = 0;
                while (it && safe_sam_itr_next(sf, it.get(), b) >= 0 && seen_cnt < 400) {
                    uint16_t fl = b->core.flag;
                    if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FSUPPLEMENTARY)) continue;
                    bool has_mi = false; Hash128 mih{}; uint8_t mis = 0;
                    if (ch.has_umi) parse_umi_tag(b, has_mi, mih, mis);
                    if (!has_mi && (fl & BAM_FDUP)) continue;
                    int mq = effective_mapq(b);
                    if (mq < 20) continue;
                    const char* qn = bam_get_qname(b);
                    uint64_t mh = has_mi ? (mih.h1 ^ (mih.h2 * 0x9e3779b97f4a7c15ULL)) : hash_bytes_128(qn, std::strlen(qn)).h1;
                    if (std::find(seen_mol.begin(), seen_mol.end(), mh) != seen_mol.end()) continue;
                    int32_t ql = b->core.l_qseq;
                    if (ql < 25) continue;
                    const uint32_t* cig = bam_get_cigar(b);
                    int lead_sc = (b->core.n_cigar > 0 && bam_cigar_op(cig[0]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[0])) : 0;
                    int tail_sc = (b->core.n_cigar > 0 && bam_cigar_op(cig[b->core.n_cigar - 1]) == BAM_CSOFT_CLIP) ? static_cast<int>(bam_cigar_oplen(cig[b->core.n_cigar - 1])) : 0;
                    int64_t est_s = b->core.pos - lead_sc;
                    int64_t est_e = bam_endpos(b) + tail_sc;
                    if (pos0 < est_s + 2 || pos0 + static_cast<int64_t>(ra.size()) > est_e - 2) continue;
                    int center = static_cast<int>(est_s - h_beg);
                    int q_lo = (center < 4) ? std::min<int>(ql, 4 - center) : 0;
                    int q_hi = (center + ql > static_cast<int>(rh.size()) - 4) ? std::max<int>(q_lo, static_cast<int>(rh.size()) - 4 - center) : static_cast<int>(ql);
                    int sl = q_hi - q_lo;
                    if (sl < 20) continue;
                    rseq.resize(static_cast<size_t>(sl));
                    rqual.resize(static_cast<size_t>(sl));
                    const uint8_t* sq = bam_get_seq(b);
                    const uint8_t* qq = bam_get_qual(b);
                    for (int i = 0; i < sl; ++i) {
                        int bi = seq4_to_idx(bam_seqi(sq, q_lo + i));
                        rseq[static_cast<size_t>(i)] = (bi >= 0) ? static_cast<uint8_t>(bi) : 4u;
                        rqual[static_cast<size_t>(i)] = qq[q_lo + i];
                    }
                    float sr = align_read_to_hap(rseq.data(), rqual.data(), sl, rh.data(), rh_hp.data(), static_cast<int>(rh.size()), center + q_lo, band, -6.9f, -1.386f, rsc);
                    float sa = align_read_to_hap(rseq.data(), rqual.data(), sl, ah.data(), ah_hp.data(), static_cast<int>(ah.size()), center + q_lo, band, -6.9f, -1.386f, rsc);
                    if (std::abs(sa - sr) < 1.5f) continue;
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

    // Deterministic calibration over up to 8 evenly spaced chunks
    int n_cal = std::min(n_chunks, 8);
    std::vector<int> cal_idx(static_cast<size_t>(n_cal));
    for (int i = 0; i < n_cal; ++i) {
        cal_idx[static_cast<size_t>(i)] = (i * n_chunks) / n_cal;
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
    res.channel = fit_channel_model(merged_cal);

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

    // Pass 1 scoring at tin_fraction = 0
    for (auto& cc : res.candidates) {
        cc.score = score_somatic_locus(cc.counts, res.channel);
    }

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
                for (auto& cc : res.candidates) {
                    cc.score = score_somatic_locus(cc.counts, res.channel);
                }
            }
        }
    }
    // Empirical-Bayes update for the somatic VAF prior Beta(a, b), shrunk smoothly toward Beta(0.7, 1.4) (w0 = 15).
    // Locus priors pi_som and pi_som_indel remain anchored at 1.5e-6.
    if (res.callable_bp > 0 && !res.candidates.empty()) {
        std::vector<double> hc_vafs;
        for (const auto& cc : res.candidates) {
            if (!cc.counts.is_indel && cc.score.post >= 0.85) {
                const auto& c = cc.counts;
                int32_t ta = c.t_ss_alt + c.t_k_dup;
                int32_t td = ta + c.t_ss_ref + (c.t_n_dup - c.t_k_dup);
                if (td >= 10) hc_vafs.push_back(std::clamp(static_cast<double>(ta) / static_cast<double>(td), 0.005, 0.96));
            }
        }
        double new_a = 0.7, new_b = 1.4;
        if (!hc_vafs.empty()) {
            const double w0 = 15.0;
            const double m0 = 0.7 / 2.1;
            const double v0 = (0.7 * 1.4) / (2.1 * 2.1 * 3.1);
            const double nv = static_cast<double>(hc_vafs.size());
            double mean_v = 0.0;
            for (double v : hc_vafs) mean_v += v;
            mean_v /= nv;
            double var_v = v0;
            if (hc_vafs.size() >= 2) {
                double ss_v = 0.0;
                for (double v : hc_vafs) ss_v += (v - mean_v) * (v - mean_v);
                var_v = ss_v / (nv - 1.0);
            }
            double ms = std::clamp((nv * mean_v + w0 * m0) / (nv + w0), 0.02, 0.70);
            double vs = std::clamp((nv * var_v + w0 * v0) / (nv + w0), 1e-4, ms * (1.0 - ms) * 0.85);
            double conc = std::clamp(ms * (1.0 - ms) / vs - 1.0, 1.5, 18.0);
            new_a = std::clamp(ms * conc, 0.4, 8.0);
            new_b = std::clamp((1.0 - ms) * conc, 0.8, 16.0);
        }
        bool changed = (std::abs(new_a - res.channel.vaf_alpha) > 0.05)
                    || (std::abs(new_b - res.channel.vaf_beta) > 0.05);
        if (changed) {
            res.channel.vaf_alpha = new_a;
            res.channel.vaf_beta = new_b;
            res.channel.lw_som = make_vaf_logw(new_a, new_b);
            ++n_iter;
            for (auto& cc : res.candidates) {
                cc.score = score_somatic_locus(cc.counts, res.channel);
            }
        }
    }

    res.n_iter = n_iter;
    return res;
}

#endif  // SOLVUS_HAVE_HTSLIB

}  // namespace solvus
