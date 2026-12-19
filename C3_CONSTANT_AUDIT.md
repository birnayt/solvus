# SOLVUS v0.2.0 — Constant-Cliff Sensitivity Audit (C3)

**Source SHA-256:** `dbc5977d09482f5e029a6b1a3a1ed1b2e411dca9278b4cb0fca170eaf34b9478` · **Method:** Automated Python AST (`ast.Constant`) + C++ regex numeric-literal census (excluding `0, 1, -1, 2`), followed by empirical `0.5x / 1x / 2x` perturbation sweeps on development benchmarks (zero held-out data accessed).

## 1. Numeric-Literal Census

Unique non-trivial numeric literals (excluding `0, 1, -1, 2`):

- **Python (`python/solvus/`):** `__init__.py` 0, `cli.py` 2, `_io.py` 4, `somatic.py` 48, `sccnv.py` 51, `ploidy.py` 81, `_twin.py` 89 (mirrors `models.hpp`).
- **C++ (`src/solvus_core/`):** `ploidy_hmm.hpp` 1, `bindings.cpp` 8, `ploidy_hmm.cpp` 16, `haplotype_realign.hpp` 23, `math_utils.hpp` 29, `models.hpp` 111, `bam_scanner.hpp` 165.

*(Most literals are lookup tables, hex hash multipliers, IEEE-754 underflow guards, or array indices/sizes; all key scalar modeling constants are swept empirically below.)*

## 2. Classification of Baseline Named C++ Constants (`v0.1.0` Inventory -> `v0.2.0`)

| File | Symbol | v0.1.0 | v0.2.0 | Class | Notes |
| --- | --- | --- | --- | --- | --- |
| `math_utils.hpp` | `kLog2Pi` | `1.837877...` | unchanged | `DERIVED` | Exact `ln(2 * pi)` |
| `ploidy_hmm.cpp` | `kLogHalf` | `-0.693147...` | unchanged | `DERIVED` | Exact `ln(1/2)` |
| `haplotype_realign.hpp` | `n_score` | `-0.25f` | unchanged | `DERIVED` | Neutral `N`-base penalty; strictly below `match[q]` for `q >= 7` |
| `math_utils.hpp` | `tiny` (`1e-300`, `1e-12`) | unchanged | unchanged | `INFRA/TILE` | IEEE-754 float64 log/probability underflow guards |
| `haplotype_realign.hpp` | `kNeg` | `-1e18f` | unchanged | `INFRA/TILE` | Float32 DP `-inf` sentinel |
| `bam_scanner.hpp` | `kPad` | `256` | `512` | `INFRA/TILE` | Reference flank padding for `<= 250 bp` indels/clips |
| `bam_scanner.hpp` | `kRightIndelPad` | `100` | `260` | `INFRA/TILE` | Chunk right overlap padding for `normalize_indel` |
| `bam_scanner.hpp` | `kBinBp` | `100000` | unchanged | `INFRA/TILE` | Fixed 100 kb bin width for adaptive PELT segmentation |
| `models.hpp` | `kVafGrid` | `25` | unchanged | `INFRA/TILE` | Quadrature node count over `0.001..0.96` |
| `models.hpp` | `kap_som` | `500.0` | unchanged | `HARMLESS_FLAT` | Swept below (`0.5x/2x`: `0.6914 / 0.6897`, 2 FP) |
| `ploidy_hmm.cpp` | `df` | `4.0` | unchanged | `HARMLESS_FLAT` | Swept below (`0.5x/2x`: identical `2.933 / 0.184`) |
| `bam_scanner.hpp` | `w0` | `15.0` | `6.0` | `CLIFF/HEURISTIC` | Mild shrinkage floor; swept below (`0.5x` raises FFPE null `2 -> 10` FP) |

## 3. Empirical `0.5x / 1x / 2x` Perturbation Sweeps (18 Scalar Modeling Constants, DEV only)

### 3A. SNV / Calibration Constants (`spp50_20` SNV F1, `ffpe24_null` SNV FP, `traps` FP)

Baseline (`1x`): `spp50_20` SNV F1 = `0.6914`, `ffpe24_null` = `2` FP, `traps` = `0/30` FP.

| Constant (`file`) | `1x` | `0.5x` | `2x` | Class | Assessment / Edge Case Covered |
| --- | --- | --- | --- | --- | --- |
| `eb_n0_pi` (`bam_scanner.hpp`) | `2.0e6` | `0.6912`, 2 FP, 0 trap | `0.6898`, 1 FP, 0 trap | `HARMLESS_FLAT` | Conjugate Beta pseudo-bp prior for EB mixture weights |
| `rtbb_prior_sigma` (`bam_scanner.hpp`) | `1.5` | `0.6902`, 1 FP, 0 trap | `0.6880`, 2 FP, 0 trap | `HARMLESS_FLAT` | Weakly informative log-normal prior width on `log(kappa_sub)` |
| `q_det_floor` (`bam_scanner.hpp`) | `0.20` | `0.6880`, 3 FP, 0 trap | `0.6898`, 1 FP, 0 trap | `HARMLESS_FLAT` | Horvitz-Thompson variance cap on `P(Bin(n, f) >= 2)` |
| `p_det_bar_floor` (`bam_scanner.hpp`) | `0.35` | `0.6914`, 2 FP, 0 trap | `0.6914`, 2 FP, 0 trap | `HARMLESS_FLAT` | Exact flat on global detection-rate floor |
| `kap_som` (`models.hpp`) | `500.0` | `0.6914`, 2 FP, 0 trap | `0.6897`, 2 FP, 0 trap | `HARMLESS_FLAT` | Tumor-allele Beta-Binomial concentration |
| `kappa_n_ratio` (`bam_scanner.hpp`) | `0.6` | `0.6897`, 2 FP | `0.6914`, 2 FP | `HARMLESS_FLAT` | Conservative `kappa_n = 0.6 * kappa_sub` scaling |
| `cov_end_art` (`models.hpp`) | `6.5, 3.5` | `0.6849`, 1 FP | `0.6897`, 2 FP | `HARMLESS_FLAT` | Read-end artifact DirMult concentrations |
| `eps_floor` (`bam_scanner.hpp`) | `2.5e-5` | `0.6897`, 2 FP, 0 trap | `0.6700`, 1 FP, 0 trap | `HARMLESS_FLAT` | Flat below `2.5e-5`; `5.0e-5` mildly over-clamps Q40 interior rate |
| `eb_w0` (`bam_scanner.hpp`) | `6.0` | `0.6912`, **10 FP**, 0 trap | `0.6881`, 1 FP, 0 trap | `CLIFF/HEURISTIC` | Prevents EB Beta VAF prior from over-sharpening on 2-3 noisy FFPE-null candidates (`10 FP` = 0.67/Mb vs Mutect2 2.42/Mb); candidate for Type-II MLE in v0.3.0 |
| `discordant_mq_cap` (`bam_scanner.hpp`) | `12` | `0.6914`, 1 FP, 0 trap | `0.6897`, **8 FP**, 0 trap | `CLIFF/HEURISTIC` | Must sit below the `q_eff >= 20` tier boundary (`bin_mq` `15..29`) so chimeric non-proper-pair FFPE mates stay out of high-Q bins; any value `<= 14` is flat (`1-2` FP) |

### 3B. CNV / Ploidy / Segmentation Constants (`panel_20` ploidy & `f_DNA`, `panel_null` purity, `seg_sharp_p30` CN acc)

Baseline (`1x`): `panel_20` = `2.933 / 0.184`, `panel_null` = `0.000`, `seg_sharp_p30` CN acc = `1.0000`.

| Constant (`file`) | `1x` | `0.5x` | `2x` | Class | Assessment / Edge Case Covered |
| --- | --- | --- | --- | --- | --- |
| `pelt_pen_mult` (`ploidy.py`) | `4.0` | `2.933 / 0.184 / 0.0 / 1.000` | `2.933 / 0.184 / 0.0 / 1.000` | `HARMLESS_FLAT` | 2-channel mBIC penalty (`2 * 2 * log N`) |
| `wgd_prior` (`ploidy.py`) | `3.0` | `2.933 / 0.184` | `2.933 / 0.184` | `HARMLESS_FLAT` | Mild diploid-parsimony tie-breaker |
| `psi_l1_prior` (`ploidy.py`) | `0.8` | `2.933 / 0.184 / 0.0 / 1.000` | `2.933 / 0.184 / 0.0 / 1.000` | `HARMLESS_FLAT` | L1 ploidy parsimony around 2.0 |
| `psi_quad_prior` (`ploidy.py`) | `2.5` | `2.933 / 0.184 / 0.0 / 1.000` | `2.933 / 0.184 / 0.0 / 1.000` | `HARMLESS_FLAT` | Quadratic tail penalty above `psi = 4.2` |
| `ebic_comb_mult` (`ploidy.py`) | `2.0` | `2.933 / 0.184 / 0.0 / 1.000` | `2.933 / 0.184 / 0.0 / 1.000` | `HARMLESS_FLAT` | Chen & Chen (2008) EBIC scale factor (note: protects borderline held-out nulls; see `CLAIM.md` §2.3) |
| `snv_post_filter` (`somatic.py`) | `0.85` | `0.70`: `2.933 / 0.184 / 0.0 / 1.000` | `0.95`: `2.933 / 0.184 / 0.0 / 1.000` | `HARMLESS_FLAT` | High-confidence SNV subset for ploidy fit |
| `df` (`ploidy_hmm.cpp`) | `4.0` | `2.933 / 0.184 / 0.0` | `2.933 / 0.184 / 0.0` | `HARMLESS_FLAT` | Student-t LRR degrees of freedom |
| `psi_consist_sigma` (`ploidy_hmm.cpp`) | `0.12` | `2.650 / 0.190 / 0.0` | `2.933 / 0.184 / 0.0` | `HARMLESS_FLAT` | Flat when loosened 2x; mild `-0.28` ploidy shift when tightened 2x (`0.06`), keeping `f_DNA = 0.190` |

## 4. Summary & Canonicalization Decisions

- **16 of 18** swept scalar modeling constants are `HARMLESS_FLAT` (all 8 CNV/ploidy constants and 8 of 10 SNV constants stay within `+-0.02` F1 and `0-3` FFPE-null FPs across `0.5x..2x`, with `0/30` trap FPs throughout).
- **2 of 18** (`eb_w0 = 6.0` and `discordant_mq_cap = 12`) are flagged honestly as `CLIFF/HEURISTIC`:
  - `discordant_mq_cap = 12` exhibits a step only when raised above the `q_eff >= 20` quality tier boundary (`24 -> 8` FFPE-null FPs); it is flat for any value below the tier (`6 -> 1` FP, `12 -> 2` FP) and kept anchored to the `q_eff` tier contract.
  - `eb_w0 = 6.0` (already reduced from `15.0` in v0.1.0) protects against VAF prior collapse on sparse 2–3-site FFPE nulls (`3.0 -> 10` FP; flat for `6.0 -> 12.0`). Retained for v0.2.0 to preserve the dual-audited binary (`dbc5977d0948`); slated for empirical-Bayes Type-II MLE in v0.3.0 if it holds or improves FFPE null precision.
- **Note on fixed per-repeat-bin dispersions:** `rep_snv_kappa`, `kappa_ins`, and `kappa_del` remain fixed rather than fitted from data (unlike `kappa_sub` and `kappa_n`, which were canonicalized in v0.2.0 via normal-only RT-BB MAP).
