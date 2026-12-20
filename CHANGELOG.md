# Changelog

All notable changes to SOLVUS are documented in this file.

## [0.4.0] - 2026-12-20

### Added
- **Normal-phased, molecule-deduplicated micro-haplotypes (`src/solvus_core/bam_scanner.hpp`, `bindings.cpp`, `python/solvus/somatic.py`):** When no `--phased-vcf` is supplied, adjacent germline het SNPs linked by `>= 2` concordant normal fragments (zero discordance) are grouped strictly from the normal BAM; each tumor fragment (`QNAME`) contributes at most one vote per block (discarding internally conflicting fragments).
- **Symmetric global LRR baseline offset `delta_lrr` (`python/solvus/ploidy.py`):** Profiles `delta_lrr ~ N(0, 0.12^2)` symmetrically inside both `H_0` and `H_1` (returned as `delta_lrr`), making purity/ploidy calls invariant to global depth-ratio shifts.
- **Exact-parity tiled streaming engine & `lgamma` LUT (`src/solvus_core/{bam_scanner,models,haplotype_realign,math_utils}.hpp`, `ploidy_hmm.cpp`):** `O(L)` repeat-bin calculation, single-pass bounds-checked SAMv1 aux scanner, 4-bit packed-reference SWAR matching, 8-kb lock-step tiled streaming (`8 MiB` cache cap with transparent htslib fallback), fused calibration, LPT chunk scheduling (canonical concatenation for `1t == Nt` determinism), `SomaticLocusCache` for EB-EM/TiN, and a bounded per-depth `std::lgamma` LUT in `precompute_baf_table` (`max rel err 1.05e-15`). Cuts wall time 1.4x to 4.6x vs. v0.3.1 (37.8x to 114.0x faster than Mutect2 on 19 matched 4-thread SEQC2 slices) and cuts peak RSS 8 to 609 MB on 7 of 8 measured benchmarks (`ctdna_4t` rises 214.0 to 232.8 MB).
- **8 new regression tests (`tests/test_solvus.py`, 59 total):** Global `delta_lrr` shift invariance & null calibration, exact `0.0`-drift shuffle invariance at `S = 80, 150`, `precompute_baf_table` LUT parity, 4 micro-haplotype/hierarchical-conc/GC-ridge/SNV-BMA tests, and a structureless Gaussian/uniform null test.
- Included `benchmarks/check_bidirectional_nulls.py` in `MANIFEST.in` so the sdist ships it.

### Changed
- **Standardized GC-ridge LRR correction (`python/solvus/somatic.py`):** Standardizes bin GC by its sample SD before the existing Cauchy-IRLS degree-2 ridge regression (zero new constants).
- **Hierarchical joint `(conc, sigma_p)` MLE (`python/solvus/ploidy.py`):** Replaces the hard per-segment BIC gate (`b0 - 0.5`) and `conc_null` asymmetry with a shared outlier-robust hierarchical `H_0` MLE (`_CONC_MIN = 15.0`).
- **Equal-weight CN + SNV BMA & uncapped candidate modes (`python/solvus/ploidy.py`):** Removes the `cand_modes[:8]` cap before SNV ranking and scores `logaddexp(dll_cn, dll_joint) - log(2)` against the nested all-`(1,1)` diploid SNV null `_null_snv_bic` (passed canonically sorted SNVs).
- **Exact `0.0`-drift shuffle invariance (`python/solvus/ploidy.py`):** Canonical content-moment sorting (with `blake2b` digest tie-breaking) for informative segments, unphased SNPs, valid segments, and SNVs (`0.0` drift at 80+ segments, down from `2.3e-5`).
- **Deterministic 0-SNP tie-break (`python/solvus/ploidy.py`):** Sorts candidate states by `(na + nb, na - nb)` and preserves exact constant rows in `_convolve_baf_table`.
- **CNV/ploidy gains & tradeoffs:** Detects 1 of 2 held-out 10% panels without `--phased-vcf` — `spp50_panel_10` (50x held-out 3: gain `10.08` vs. threshold `9.97`, margin `+0.11`, up from `6.07`; `0.095/2.778`, WGD true, `60/62` within 1 copy, LOH F1 `0.986`), while `blind_panel_10` (30x held-out 1) remains missed (`5.36` vs. `9.97`, up from `-0.75`). Matched-block ASCAT ploidy error drops from `0.285` to `0.107` across the 11 existing detected panels (exact `0.000` on `nv_panel`, `ea_panel`, `panel_100`; `ns_panel` `3.792 -> 3.151`, `blind_panel_il` `3.259 -> 2.981`), while `spp50_panel_75` (`0.019 -> 0.037`), `blind_panel_75` (`0.019 -> 0.111`), `panel_50` (`0.130 -> 0.148`), and `nc_panel` (`0.094 -> 0.113`) shift slightly farther (and against the 62-block mean `3.007`, 6 panels grow in error by `0.019` to `0.130`; `ea_panel` and `panel_100` each drop 1 exact block out of 62 while `within_1` and `LOH F1` rise). All 50/50 bidirectional real normal runs remain `0.000/2.000` (max gain `1.68` vs. `7.49`, down from `3.65`), and dev unphased purity MAE drops `0.0119 -> 0.0021`.
- **SNV/indel parity:** Identical to v0.3.1 (verified on 21/21 datasets). A candidate pooled 1-class tumor-channel dispersion update evaluated prior to this release (`16fcf40c`) was dropped in full because it increased cross-chemistry FFPE null SNVs (`ffpe6_gzA_chr18_null` `33 -> 64`, `blind_ffpe24_il_null` `46 -> 48`); per-class dispersion is deferred to v0.5.0.
- **Version:** Bumped to `0.4.0` (including VCF `##source=SOLVUSv0.4.0`).

### Constant-cliff status
- **Shared `KEPT_CLIFFS.md` rows remaining: 0** (both legacy `v0.2.0` rows were resolved in `v0.3.0`).
- **New `v0.4.0` sensitivity notes queued for `v0.5.0`:** `_SIGMA_P_GRID` (`0.5x` gives `15/20` FP on an extreme `sigma_p = 0.10` synthetic null), `_BAF_P_GRID` (`50`-point half-resolution drops borderline `spp50_panel_10` from `10.08` to `5.71`), and `_LOG_W0X` (even `0.5/0.5` prior drops `spp50_panel_10` to `9.67`). None moves any real null; documented honestly in `C3_CONSTANT_AUDIT.md`.

## [0.3.1] - 2026-12-20

### Fixed
- **Strict `H0 ⊂ H1` nesting in diploid null GLRT (`python/solvus/ploidy.py`, closes #6):** Profiled the segment-level reflected-Gaussian BAF random-effect SD `sigma_p` over `_SIGMA_P_GRID` (`0.0..0.055`) symmetrically inside `_infer_cnv_ploidy_impl`'s diploid null `H0` (at both `conc` and `conc_null`, covering both C++ and pure-Python `_core=None` paths). Previously `H0` held `sigma_p = 0.0` fixed while `H1` optimized over `_SIGMA_P_GRID`, allowing symmetric diploid BAF jitter to trigger false tumor/WGD calls.
- **Bidirectional real null calibration & synthetic BAF-jitter nulls:** All 17 real normal-vs-normal and FFPE-normal pairs tested in both orientations (34 runs plus 4 explicit-region full-chromosome runs = 38/38) now return exact `purity = 0.000`, `ploidy = 2.000`, `is_wgd = False` (fixing all 5 false calls in v0.3.0: reversed chr22 15 Mb `0.01009 / 2.839` WGD, reversed chr22 full `0.01411 / 4.101` WGD, reversed chr22 `region=None` `0.06042 / 2.115`, and whole-BAM chr20 `region=None` forward `0.01009 / 1.541` and reverse `0.16102 / 2.000`). Synthetic diploid BAF-jitter nulls drop from `72/160` FP (`61` WGD) in v0.3.0 to `0/160` FP (`0` WGD).
- **Honest unphased 10% tradeoff:** Because v0.3.0's unphased 10% detection benefited from the `H0` `sigma_p = 0` asymmetry, `spp50_panel_10` (50x, unphased) now conservatively abstains (`f_DNA 0.0796 -> 0.0000`, `ploidy 2.963 -> 2.000`, `dll_null = 6.07 <= 9.97`) and `ploidy_dev` unphased purity MAE moves `0.0097 -> 0.0119` (`dip_p08_lowpur` unphased abstains to `0.000 / 2.000` instead of `0.020 / 3.41`; phased MAE stays `0.0021`, `14/14` WGD/K unchanged). All other 16/17 22-autosome panels and all SNV/indel/trap/ctDNA/SV/scCNV outputs are unchanged.
- **Version header:** Updated VCF `##source=SOLVUSv0.3.1` in `python/solvus/_io.py`.

### Added
- Regression test `test_v031_diploid_baf_jitter_null_symmetric_sigma_p` in `tests/test_solvus.py` covering 10 synthetic BAF-jittered diploid nulls (`sigma_p = 0.035`) plus the pure-Python `_core=None` fallback (51 tests total).
- Standalone bidirectional null verification runner `benchmarks/check_bidirectional_nulls.py` recording exact `purity`, `ploidy`, `is_wgd`, and `dll_null` in both input orders (`A vs B` and `B vs A`).

### Constant-cliff status
- **`KEPT_CLIFFS.md` rows remaining: 0** (both `v0.2.0` rows were resolved in `v0.3.0`; `v0.3.1` adds zero new constants).

## [0.3.0] - 2026-12-20

### Added
- **Chunk-robust normal-only `kappa_sub` & hierarchical-Bayes BMA VAF prior (`bam_scanner.hpp`):** Replaced pooled RT-BB calibration with up to 16 centered chunks (`kMaxCalChunks = 16`) initialized at the site-count-weighted median and refined by Student-t4 (`kRtbbChunkDf = 4.0`) profile-deviance IRLS (cutting within-BAM region variation from 73x to 1.27x while keeping 100% tumor-LOH invariance). Eliminated `eb_w0 = 6.0` (and `q_det_floor = 0.20` / `p_det_bar_floor = 0.35` for SNVs; `pi_som_indel` retains both) via a 37-model Bayesian model average over Beta VAF priors with a unit-information KL prior (`kVafPriorInfo = 2.0`) and exact Gamma-Poisson thinned-process marginal evidence (Jeffreys shape `a0_pi = 0.5`).
- **Continuous `AS - XS` mapping quality & canonicalized constants (`bam_scanner.hpp`):** Replaced the `gap <= 10` step in `effective_mapq` (and `effective_mapq_split`) with continuous slope `kSuboptMapqSlope = 2` (empirical conservative slope; Karlin-Altschul `10 * log10(e) * lambda = 6.01` for `(+1, -4)`), tied `kDiscordantMapqCap = kMinMidMapq - 1 = 14`, and raised normal SNV pileup floor from Q8 to `kMinNormalSnvBq = 10` (`P_err <= 0.1`).
- **Symmetric indel likelihood & 10/12 repeat-bin RT-BB MAP dispersions (`models.hpp`, `bam_scanner.hpp`, `_twin.py`, `bindings.cpp`):** Extended unified shared-overdispersion null, `eps_q20` quality tier, exact Binomial `H_art_shared` (using `c.n_alt` consistently across all hypotheses), length-stratified (`len == 1` vs `len >= 2`) Q30 indel error calibration (`kIndelEpsFloor = 2.0e-6`), and joint EB EM (`pi_som_indel`, `pi_art_shared_indel`) to indels. Canonicalized `rep_snv_kappa[1..2]` via 2-component RT-BB MAP and `kappa_ins[0..3]` / `kappa_del[0..3]` via 3-component RT-BB MAP (`BB + Bin(0.5) + BB(0.8, 3.0)`); `rep_snv_kappa[3]` stays fixed at 15.0 (fitting it increased SNV FPs).
- **Structural deletions 251 to 2,000 bp (`bam_scanner.hpp`, `haplotype_realign.hpp`):** Added `SA:Z` supplementary split-read (`kMaxSvDelLen = 2000`, `kMinSvQueryUnique = 10`) plus data-driven discordant-pair (`isize_median`, `isize_sigma`) structural deletion calling with dual-breakpoint normal checks and exact normalized VCF `REF`/`ALT`, scored through the unified 16-hypothesis model.
- **Hierarchical marginalized CNV, purity/ploidy, WGD & clonal CCF (`ploidy.py`, `somatic.py`):** Replaced un-marginalized `argmax` and ad-hoc ploidy kinks (`-0.8|psi-2|`, `-2.5(psi-4.2)_+^2`) with exact `logsumexp` marginalization over `(n_A, n_B)` under an analytical undoubled/doubled `{0x, 2x}` Poisson prior (`0.75 / 0.25`) convolved with a segment-level reflected-Gaussian BAF random effect (`_SIGMA_P_GRID`). Added fine continuous Beta-Binomial `conc` / `conc_null` GLRT (budget `max(500, 65536 // n_good)` up to 64 segments), shared 2% Student-t outlier component, empirical-Bayes within-segment 100 kb LRR SE, `good_baf`-only baseline centering, and exact missing-data left-truncated clonal CCF EM with VDM splitting and `Dirichlet(1)`-marginalized multiplicity Occam correction (recovering 14/14 WGD and 14/14 clone counts).
- **Channel diagnostics & mandatory invariance tests:** Exposed `pi_art_shared_indel`, `rep_snv_kappa`, `kappa_ins`, `kappa_del`, `eps_ins`, `eps_del`, `eps_ins_long`, `eps_del_long`, `isize_median`, and `isize_sigma` in `summary.json` `channel_summary`; emitted explicit `diagnostics.warnings` when `run_cnv` skips `< 3` mappable segments; expanded `tests/` to 50 passing tests including Poisson depth-preserving/rising-depth PBMC3k nulls and row/column/segment/BED shuffle invariance.
- **Community contributions (PRs #1 to #5):** Included C++20 `<cstddef>` / `std::size_t` portability (`#1`), `SEQ='*'` OOB and `QUAL='*'` (`0xFF`) memory-safety guards with `tumor_no_qual` warning and deterministic `all_no_qual` UMI collapse (`#2`, plus matching guards in the new v0.3.0 indel/SA paths), raw normal MAPQ and microhomology/large-insertion split-read fixes (`#3`), pybind11 CSR/array bounds validation and OpenMP thread clamping (`#4`), and Python input validation / safe stale `.tbi` removal / pysam fallback hardening (`#5`).

### Fixed
- Moved `#include <pybind11/numpy.h>` ahead of `#include <cstring>` in `src/solvus_core/bindings.cpp` for GCC 15 / glibc 2.40 compatibility (`-Werror` on `_POSIX_C_SOURCE` redefinition).
- Fixed `H_art_shared` indel scoring to use `c.n_alt` consistently so an unrelated nearby germline indel no longer suppresses `H_art_shared`.
- Raised `realign_bam` prefilter retention for `GERMLINE`/`ARTIFACT_SHARED` indels with `t_alt >= 3` and normal VAF `< 0.20` ahead of TiN EM.
- Fixed `_estimate_baf_conc_pair` under-sampling on few-segment single-chromosome nulls by using a 65,536-SNP total budget (eliminating false `conc = 0.0` fallback on full-chromosome arms).
- Raised clonal CCF EM `max_iter` from 500 to 2,000 so strongly left-truncated mixtures converge cleanly (`converged = true, cap_hit = false` on all evaluated runs).
- Removed unused `log_lens` variable in `ploidy.py`.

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
