# Changelog

All notable changes to SOLVUS are documented in this file.

## [0.2.0] - 2026-12-19

### Added
- **Normal-only exact 2-component right-truncated Beta-Binomial MAP (`kappa_sub`, `kappa_n`):** Replaced fixed `kappa_sub = 2500` / `kappa_n = 1500` with an approximately unbiased, truncation-corrected 2-component MAP estimator (`(1 - pi_g) * BB + pi_g * Bin(n, 0.5)`) across 24 log-spaced depth bins (`dp in [25, 1000]`) computed strictly on the matched normal BAM (100% invariant to tumor LOH and purity).
- **Read-end, interior BQ & shared-overdispersion SNV model:** Tightened read-end bins to `0..3 / 4..11 / >= 12`, calibrated monotone `end_err_mult[3]`, `bq_err_mult[3]`, and `eps_q20` directly from overlap-deduplicated interior bases (floor `2.5e-5`), pooled `q_eff >= 20` SNV bins under one shared site-error Beta-Binomial draw, and replaced the U-shaped Beta-Binomial in SNV `H_art_shared` with an exact Binomial.
- **Joint multi-class Empirical-Bayes EM & ascertainment-corrected VAF prior:** Up to 100 EM iterations jointly update `(pi_som, pi_art_orient, pi_art_strand, pi_art_end, pi_art_shared)` with conjugate Beta shrinkage (`n0 = 2e6`) over uniquely mapped `rep_bin == 0` SNVs and update `Beta(vaf_alpha, vaf_beta)` using `P(Bin(n, f) >= 2)` ascertainment weighting (`w0 = 6.0`).
- **Normal raw-MAPQ germline evidence & flag-triggered discordant-mate downweighting:** Matched-normal shared/germline evidence uses raw `MAPQ` (preventing paralogous germline het blindness); structurally discordant non-proper-pair tumor reads receive a flag-triggered cap at `min(mq, 12)` into the low-MAPQ channel.
- **250 bp indels & unified split-read soft-clip resolution:** Extended CIGAR collection and banded semi-global affine-gap Viterbi local realignment from 80 bp to 250 bp (with an exact zero-gap fast path), plus symmetric right/left soft-clip deletion/insertion resolution (`15..250 bp`, exact seed, `>= 90%` flank identity, strict uniqueness, and dual-breakpoint normal lookup).
- **Adaptive 2-channel PELT CNV segmentation (`segment_bins_joint`):** When `regions_bed` is omitted, replaced fixed 1 Mb tiling with exact PELT piecewise-constant segmentation over GC-corrected 100 kb `log2` depth ratios and depth-debiased folded BAF (`4.0 * log(N)` mBIC penalty, `min_seg = 2`, splitting on gaps `> 1 Mb`).
- **CNV/ploidy calibration & null test:** Added profile-likelihood BAF overdispersion estimation with consistent `log_tot` BIC gating, exact Beta-Binomial left-truncation normalizer for clonal CCF, unit-weight Student-t LRR in the joint objective, filtering of ploidy-fit SNVs to `good_baf` segments (excluding zero-het normal-hemizygous deletions), and the Chen & Chen (2008) Extended BIC combinatorial penalty plus `+1` scale parameter (`sigma_alt`) in the diploid null test.
- **Regression tests & build hygiene:** Added `test_twin_parity_v020_grid_and_eb_priors` and `test_empty_segments_rejects_nan_snps_and_adaptive_pelt` (10 tests total), and added `src/solvus_core/*.hpp` to `setup.py` `Extension.depends`.

### Fixed
- Moved `infer_cnv_ploidy` finiteness checks for SNP/SNV arrays before the `n_segs == 0` early return.
- Raised clonal EM iteration cap from 200 to 500 and EB EM cap from 25 to 100 so all evaluated runs converge (`converged = true, cap_hit = false`).
- Fixed `lp_ssd` indel twin-parity mismatch (`pi_som * 0.5 -> pi_s * 0.5`).
- Removed unused zero-initialized `CalStats::od_*` and `rep_od_*` struct fields from `bam_scanner.hpp`.
- Fixed purity/ploidy coordinate-ascent early stop to require both `|p_new - p| < 1e-4` and `|r - r_prev| < 1e-3`.

## [0.1.0] - 2026-12-19

### Added
- Initial release of SOLVUS (`solvus`), an Apache-2.0 C++20/Python engine with zero tuning knobs (commit `87653c2`).
