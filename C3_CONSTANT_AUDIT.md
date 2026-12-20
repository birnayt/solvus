# SOLVUS v0.3.1 — Constant-Cliff Sensitivity Audit (C3)

**Package:** `solvus` `0.3.1` (Apache-2.0) · **Source SHA-256:** `17b05e38d4cd50a7cbe1344353fea68648a2078433a21d123d6f3558f2bb6523`
**Scope:** Empirical `0.5x / 1x / 2x` perturbation audit of key scalar modeling constants in `src/solvus_core/` and `python/solvus/`, paired with automated `gate_constant_inventory.py` scanning (`0 FAIL`, `20` pre-existing `WARN` documented in Section 3).

---

## 1. Classification Key

- **`DERIVED`:** Follows directly from an exact statistical identity, encoding limit, or another model tier boundary (no tuning).
- **`EMPIRICAL`:** Selected empirically via ablation or sweep; reported with its exact sweep and sensitivity (not claimed derived).
- **`HARMLESS_FLAT`:** Perturbing `0.5x` and `2x` yields negligible or zero change across dev accuracy, ploidy, traps, and nulls.
- **`NUMERICAL`:** Stability guard preventing `log(0)`, division by zero, or overflow.
- **`PHYSICAL` / `INFRA/TILE`:** Sequencing-library physical range, SAM encoding bound, or I/O tiling capacity.

---

## 2A. SNV, Mapping Quality & BMA Prior Constants (`src/solvus_core/bam_scanner.hpp`, `models.hpp`)

Swept on development datasets (`spp50_20` SNV F1, `ffpe24_null` SNV FP, `traps` FP):

| File | Constant | Value (`0.5x / 1x / 2x`) | Class | Empirical Sweep / Justification |
| --- | --- | --- | --- | --- |
| `src/solvus_core/bam_scanner.hpp` | `kVafPriorInfo` | `1.0 / 2.0 / 4.0` | `DERIVED` | Unit-information KL prior (`dim = 2` for Beta `alpha, beta`). `spp50_20`: `0.6870 / 0.6902 / 0.6902`; `ffpe24_null`: `1 / 1 / 1`; `traps`: `0/30`. |
| `src/solvus_core/bam_scanner.hpp` | `kDiscordantMapqCap` | `7 / 14 / 28` | `DERIVED` | `kMinMidMapq - 1 = 14` (keeps discordant non-proper pairs strictly inside `bin_mq` low-MAPQ tier `0..14`). `spp50_20`: `0.6902 / 0.6902 / 0.6902`; `ffpe24_null`: `1 / 1 / 1`; `traps`: `0/30`. |
| `src/solvus_core/bam_scanner.hpp` | `kSuboptMapqSlope` | `1 / 2 / 4` (also `3`) | `EMPIRICAL` | Conservative suboptimal-alignment MAPQ slope per `(AS - XS)` point. Note: Karlin-Altschul `10 * log10(e) * lambda = 6.01` for `(+1, -4)` (`lambda = 1.3833`); `2` is the empirical optimum (`1/2/3/4 -> spp50_20 0.6837 / 0.6902 / 0.6802 / 0.6819`, `ffpe24_null 1 / 1 / 2 / 3`, `traps 0/30`). |
| `src/solvus_core/bam_scanner.hpp` | `kRtbbChunkDf` | `2.0 / 4.0 / 8.0` | `HARMLESS_FLAT` | Student-t df for chunk-level RT-BB profile-deviance IRLS (matches `ploidy_hmm.cpp`). `spp50_20`: `0.6917 / 0.6902 / 0.6902`; `ffpe24_null`: `1 / 1 / 1`; `20-30 Mb` `kappa_sub`: `24445 / 22119 / 18345`. |
| `src/solvus_core/bam_scanner.hpp` | `kMinNormalSnvBq` | `10` | `DERIVED` | Phred Q10 (`P_err <= 0.1`), matching the existing `q_eff < 10` tier boundary in `accumulate_cov` / `models.hpp`. |
| `src/solvus_core/bam_scanner.hpp` | `a0_pi` (SNV rate prior) | `0.5` | `DERIVED` | Jeffreys prior shape for Poisson somatic mutation rate `pi_som ~ Gamma(0.5, n0_pi)`. |
| `src/solvus_core/bam_scanner.hpp` | `n0_pi` | `1e6 / 2e6 / 4e6` | `HARMLESS_FLAT` | Conjugate Gamma/Beta shrinkage pseudo-denominator (2 Mb) for EB mixture priors. |
| `src/solvus_core/bam_scanner.hpp` | `kRtbbPriorKappa`, `kRtbbPriorSigma` | `2500.0`, `1.5` | `HARMLESS_FLAT` | Weakly informative log-normal hyperprior on `kappa_sub`. |
| `src/solvus_core/bam_scanner.hpp` | `kMinKappaSub`, `kMaxKappaSub` | `200.0`, `25000.0` | `NUMERICAL` | Bounds on fitted `kappa_sub` (`25000.0` approaches the Binomial limit; 2 of 6 tested chr20 windows hit this upper bound). |
| `src/solvus_core/bam_scanner.hpp` | `kMaxCalChunks`, `kMinCalChunkSites` | `16`, `1000` | `INFRA/TILE` | Centered calibration chunk cap and minimum interior normal sites per chunk. |
| `src/solvus_core/bam_scanner.hpp` | `kMaxSamMapq`, `kMaxPhredScore` | `254`, `60` | `PHYSICAL` | SAMv1 maximum valid MAPQ (`255` = missing) and Phred quality cap for collapsed reads. |
| `src/solvus_core/bam_scanner.hpp` | SNV `eps_f1r2/f2r1` floor, `eps_q20` clamp | `2.5e-05`, `0.0002`, `0.05` | `NUMERICAL` | Lower/upper bounds on interior SNV substitution and Q20-29 error rates. |
| `src/solvus_core/bam_scanner.hpp` | `kappa_n` ratio | `0.6` (`[200, 15000]`) | `HARMLESS_FLAT` | Conservative normal-channel dispersion scaling relative to `kappa_sub` (flat across `0.3 / 0.6 / 1.2` in v0.2.0 sweep). |
| `src/solvus_core/models.hpp` | `cov_end_shared` | `(0.25, 0.45, 3.3)` | `DERIVED` | `4.0 x` uniform read-position share of `0..3 / 4..11 / >= 12` bins for 150 bp reads. |
| `src/solvus_core/models.hpp` | `cov_end_art` | `(6.5, 3.5, 0.25)` | `HARMLESS_FLAT` | Read-end artifact Dirichlet-multinomial profile (flat across `0.5x / 2x` in v0.2.0 sweep). |

*Note on v0.2.0 -> v0.3.0 removals (SNV):* `eb_w0 = 6.0` (previously `CLIFF/HEURISTIC`) was eliminated completely by the 37-model BMA VAF prior. `q_det_floor` and `p_det_bar_floor` were eliminated **for SNVs only**; both (`0.2` / `0.35`, `ACCEPTED` `NUMERICAL`) remain active in the `pi_som_indel` update (`src/solvus_core/bam_scanner.hpp:4310, 4391`, Section 2C). `discordant_mq_cap = 12` was replaced by `kDiscordantMapqCap = 14`.

---

## 2B. CNV, Ploidy, WGD & Clonal CCF Constants (`python/solvus/ploidy.py`)

Live `0.5x / 1x / 2x` sweep across 5 cached real development panels (`panel_100`, `panel_50`, `panel_20`, `panel_null`, `mix_75_n1`) plus the polymorphic 15 Mb null (`seg_poly_null_15m`):

| Constant | Value (`0.5x / 1x / 2x`) | Class | Live Sweep (`panel_100 pl/K`, `panel_20 pl`, `mix_75 pl`, `panel_null fDNA`, `poly_null rho`) |
| --- | --- | --- | --- |
| `_OUTLIER_SIGMA_FLOOR` | `0.175 / 0.35 / 0.70` | `HARMLESS_FLAT` | Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_OUTLIER_FRAC` | `0.01 / 0.02 / 0.04` | `HARMLESS_FLAT` | Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_HOMDEL_PRIOR_W` | `0.01 / 0.02 / 0.04` | `HARMLESS_FLAT` | Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_NULL_BIC_PARAMS` | `2.5 / 5.0 / 10.0` | `DERIVED` / `HARMLESS_FLAT` | 5 global `H1` parameters `(rho, psi, sigma_seg, sigma_p, conc/class)`. Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_CONC_MIN` | `17.5 / 35.0 / 70.0` | `EMPIRICAL` (`HARMLESS_FLAT` on nulls) | `panel_100`: `2.981/2`, `2.925/2`, `3.019/2` (binding near `36.4` on `panel_100`); `p20`/`m75`/`pn`/`poly` identical (`2.500`, `2.704`, `0.000`, `0.000`) |
| `_SIGMA_LRR_FLOOR` | `0.002 / 0.004 / 0.008` | `NUMERICAL` / `HARMLESS_FLAT` | Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_OUTLIER_T_DF` | `1.5 / 3.0 / 6.0` | `HARMLESS_FLAT` | Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_LOG_W0X` (`w0x` prob) | `0.50 / 0.75 / 0.90` | `HARMLESS_FLAT` | Mild undoubled-vs-WGD prior (swept in `(0, 1)` since `2 * 0.75 > 1`). Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_CONC_MAX` | `5000.0` | `NUMERICAL` | Upper bound for bounded Brent Beta-Binomial concentration search (`0` = Binomial). |
| `_SIGMA_P_GRID` | `(0, .004, .008, .014, .022, .035, .055)` | `INFRA/TILE` | Quadrature grid for segment-level reflected-Gaussian BAF random effect. |
| `conc_null` acceptance `b0 - 0.5` | `0.5` nats | `EMPIRICAL` | `2 * dll > 1.0` (`0.5` nats = half of 1-parameter AIC `1.0` nat before adopting Beta-Binomial over Binomial). |
| VDM directional-derivative stop | `0.015` | `NUMERICAL` | Stopping threshold for Vertex Direction Method subclone addition (`ploidy.py:717`). |
| Brent iteration caps (`_estimate_baf_conc_pair`) | `10`, `6` | `INFRA/TILE` | Bounded Brent budgets for `conc_null` and profile-BIC `conc` refinement (`xatol = 0.04`). |
| `_estimate_baf_conc_pair` sample budget | `64` segs, `max(500, 65536 // n_good)` | `INFRA/TILE` | Caps runtime on mega-fragmented WGS; no subsampling below 64 segments / 65,536 SNPs. |
| Clonal EM `max_iter` | `2000` (ranking `200`) | `INFRA/TILE` | Iteration cap for missing-data left-truncated clonal CCF EM (`|ll - prev_ll| < 1e-4`). |
| PELT `min_seg`, `pen_mult`, `gap_bp` | `2`, `4.0 * log(N)`, `1e6` | `HARMLESS_FLAT` | 2-channel mBIC piecewise-constant segmentation (unchanged from v0.2.0). |
| `somatic.py` SNV filter fallback | `20` SNVs (`post >= 0.85`, `nad == 0`, `t_alt >= 3`) | `INFRA/TILE` | Three-tier VAF-unbiased SNV selection fallback inside `good_baf` segments (`somatic.py:739-745`). |

*Removed in v0.3.0:* `wgd_prior = 3.0`, `psi_l1_prior = 0.8`, `psi_quad_prior = 2.5`, and `ebic_comb_mult = 2.0` were deleted in `ploidy.py` (replaced by the analytical `{0x, 2x}` Poisson prior and GLRT BIC test). The discontinuous `snv_conc` switch (`conc < 150 -> 0.0`) was removed (`snv_conc = conc`). `psi_consist_sigma = 0.12` survives only in legacy `eval_ploidy_grid` (`src/solvus_core/ploidy_hmm.cpp:292`), which `ploidy.py` no longer calls.

---

## 2C. Indel, Repeat-Bin & Structural-Deletion Constants (`bam_scanner.hpp`, `haplotype_realign.hpp`, `models.hpp`)

| File | Constant / Bound | Value | Class | Notes / Ablation |
| --- | --- | --- | --- | --- |
| `src/solvus_core/bam_scanner.hpp` | `kIndelEpsFloor` | `2.0e-6` (`2e-06`) | `EMPIRICAL` (`ACCEPTED`) | Q30 indel error lower bound. Ablation (`5e-6 / 2e-6 / 1e-6`): `giab_20` indel F1 `0.3491 / 0.3714 / 0.3772`; `fd_chr20_null_full` indel FP `0 / 0 / 1`. |
| `src/solvus_core/bam_scanner.hpp` | `kIndelEpsNormalFloor` | `5.0e-5` (`5e-05`) | `HARMLESS_FLAT` | Conservative matched-normal indel error floor for germline/shared likelihood stability. |
| `src/solvus_core/bam_scanner.hpp` | `rep_snv_kappa[3]` | `15.0` | `EMPIRICAL` (`ACCEPTED`) | Retained fixed (fitting raised it to `~130` and added `+2` SNV FPs on `ffpe24_gz`, `+1` on `fd_chr20_full`). |
| `src/solvus_core/bam_scanner.hpp` | `pi_g_indel` | `0.08 * pi_germ_het` | `PHYSICAL` | Approximate human germline indel-to-SNV ratio (`~8%`) inside 3-component RT-BB MAP (`bam_scanner.hpp:1835`). |
| `src/solvus_core/bam_scanner.hpp` | 3-comp RT-BB shared prior | `BB(0.8, 3.0)` (`pi_sh` grid) | `EMPIRICAL` | Prevents shared germline/mapping indel hotspots from collapsing `kappa_ins`/`kappa_del` (`bam_scanner.hpp:219, 232`). |
| `src/solvus_core/bam_scanner.hpp` | `isize_median` clamp | `80`, `1500` | `PHYSICAL` | Short-read paired-end fragment-size median range (bp); `kIsizeBins = 500` x 4 bp. |
| `src/solvus_core/bam_scanner.hpp` | `isize_sigma` clamp | `15`, `400` | `PHYSICAL` | Short-read paired-end fragment-size MAD-SD range (bp). |
| `src/solvus_core/bam_scanner.hpp` | `isize_pad` clamp | `400`, `1500` | `INFRA/TILE` | Query padding (bp) around candidate breakpoints for discordant-pair extraction. |
| `src/solvus_core/bam_scanner.hpp` | `rb0_ind_frac` clamp | `0.5`, `1.0` | `PHYSICAL` | Fraction of callable autosomal sites in `rep_bin == 0`. |
| `src/solvus_core/bam_scanner.hpp` | `q_det` / `p_det_ind` clamp (indels) | `0.2`, `0.35`, `1.0` | `ACCEPTED` (`NUMERICAL`) | Ascertainment probability clamps retained for `pi_som_indel` EB update (`bam_scanner.hpp:4310, 4391`). |
| `src/solvus_core/bam_scanner.hpp` | `SA` SV thresholds | `>= 2` mols, `+-25 bp`, `max(600, 10*sigma)`, `mq >= 20/5` | `EMPIRICAL` (`ACCEPTED`, unswept) | Minimum split-read molecules (`:3567`), normal `SA` match tolerance (`:3666`), discordant FR upper span (`:3694`), tumor/normal MAPQ (`:3697`). |
| `src/solvus_core/bam_scanner.hpp` | `realign_bam` speed prefilter | `n_dp >= 15`, VAF `>= 0.20`, `t_alt >= 3`, `post < 1e-4` | `EMPIRICAL` (`ACCEPTED`, unswept) | Skips provably low-posterior dead sites while keeping low-normal-VAF germline/shared sites ahead of TiN EM (`:3796`). |
| `src/solvus_core/haplotype_realign.hpp` | `kMaxIndelLen`, `kMaxSvDelLen`, `kMinSvQueryUnique` | `250`, `2000`, `10` | `INFRA/TILE` | CIGAR/clip indel cap (bp), `SA` structural deletion cap (bp), and minimum unique query bases per split side. |
| `src/solvus_core/models.hpp` | `e_lo` (shared-OD null) | `1.0e-6` (`1e-06`) | `NUMERICAL` | Lower bound on effective per-read indel error rate inside the unified shared-overdispersion null. |

---

## 3. Pre-Existing `gate_constant_inventory.py` Warnings (20 Total, `0 FAIL`)

Running `gate_constant_inventory.py` returns **`fail: 0`** across no-base, `HEAD`, `v0.2.0`, and `v0.1.0`, with 20 pre-existing `C3_MAGIC_CLAMP` warnings (all benign numerical/probability bounds from v0.1.0):
- `src/solvus_core/bindings.cpp` (1): `:134` `max(..., 0.001)` (switch-error/rate floor).
- `src/solvus_core/haplotype_realign.hpp` (3): `:22` `clamp(q, 2, 50)` (Phred table bounds); `:284` `max(..., -0.693)` (`-ln 2` log-likelihood bound).
- `src/solvus_core/models.hpp` (3): `:505` `clamp(rep_bin, 0, 3)` (4-bin array index); `:869` `clamp(..., 0.999999)` (posterior ceiling); `:881` `clamp(..., -1000000)` (finite log-BF floor).
- `src/solvus_core/ploidy_hmm.cpp` (13): `:65, 67, 125, 192, 261` `0.5` (folded major-allele frequency lower bound); `:192` `12` (max total CN clamp); `:197, 198, 199, 228, 248, 259` `0.001` (denominator/purity floor); `:261` `0.9999` (folded BAF ceiling).

## 4. Complete Clamp & Domain-Bound Registry (C3 Gate Inventory)

| File | Symbol / Context | Bounds | Class | Justification |
| --- | --- | --- | --- | --- |
| `src/solvus_core/bam_scanner.hpp` | `kMaxSamMapq` (MAPQ domain) | `0`, `254` | `PHYSICAL` | SAMv1 specification valid MAPQ range (`255` = missing) |
| `src/solvus_core/bam_scanner.hpp` | `kMaxPhredScore` (BQ clamp) | `0`, `60` | `PHYSICAL` | Standard Phred-scaled quality range (Q0..Q60) |
| `src/solvus_core/bam_scanner.hpp` | `kMinKappaSub`, `kMaxKappaSub` | `200`, `25000` | `NUMERICAL` | Prevents degenerate Beta-Binomial collapse/overflow in RT-BB MAP |
| `src/solvus_core/bam_scanner.hpp` | `kMinKappaN`, `kMaxKappaN` | `200`, `15000` | `NUMERICAL` | Normal-channel Beta-Binomial bounds (`0.6 * kMaxKappaSub`) |
| `src/solvus_core/bam_scanner.hpp` | `base_r`, `base_q3` floors | `3e-05`, `0.00003` | `NUMERICAL` | Prevents division by near-zero empirical base rate in read-end/BQ multiplier ratios |
| `src/solvus_core/bam_scanner.hpp` | `bq_err_mult` ratio bounds | `0.3`, `25` | `NUMERICAL` | Domain bounds for monotone Q-tier error multipliers (30..34, 35..39, >=40) |
| `src/solvus_core/bam_scanner.hpp` | `end_err_mult` ratio bounds | `1.0`, `20` | `NUMERICAL` | Domain bounds for monotone read-end error multipliers |
| `src/solvus_core/bam_scanner.hpp` | `eps_q20` per-alt rate bounds | `0.0002`, `0.05` | `NUMERICAL` | Q20..Q29 per-alt error-rate bounds (around Phred Q20 `0.01 / 3`) |
| `src/solvus_core/bam_scanner.hpp` | `eps_f1r2`, `eps_f2r1`, `eps_n` | `2.5e-05`, `0.0001`, `0.08` | `NUMERICAL` | Substitution error-rate domain bounds |
| `src/solvus_core/bam_scanner.hpp` | `boost1`, `boost2` orientation prior | `0.0001`, `7` | `NUMERICAL` | Bounded log-prior odds boost (`<= exp(7)`) for orientation-biased damage |
| `src/solvus_core/bam_scanner.hpp` | `rep_snv_mult`, `eps_ins`, `eps_del` | `0.0002`, `80`, `0.0001`, `0.25`, `0.3` | `NUMERICAL` | Repeat-stratified multiplier and indel error-rate domain bounds |
| `src/solvus_core/bam_scanner.hpp` | `eps_ss`, `eps_dup`, `ref_p` | `0.0001`, `0.0002`, `0.05`, `0.001`, `0.005`, `0.995` | `NUMERICAL` | Duplex/SS error-rate and EM feature-probability guards |
| `src/solvus_core/bam_scanner.hpp` | `pi_som` EB bounds | `3e-07`, `0.002` | `NUMERICAL` | Somatic rate bounds (`0.3` to `2000` SNVs/Mb) |
| `src/solvus_core/bam_scanner.hpp` | `pi_art_*` EB bounds | `1e-07`, `5e-07`, `0.0002` | `NUMERICAL` | Artifact-channel prior bounds (`0.1` to `200` /Mb) |
| `src/solvus_core/bam_scanner.hpp` | `conc_v`, `kVafConcGrid` summary | `1.0`, `40`, `50` | `INFRA/TILE` | Moment-matched summary Beta concentration display bound (`kVafConcGrid.back() = 40`) |
| `src/solvus_core/bam_scanner.hpp` | `vaf_prior` legacy bounds | `0.01`, `0.015`, `0.4`, `0.7`, `0.8`, `0.85`, `12` | `INFRA/TILE` | Replaced in v0.3.0 by exact BMA over `kVafMuGrid x kVafConcGrid` |
| `src/solvus_core/bam_scanner.hpp` | `tin_fraction` EM bound | `0.0`, `0.25` | `CANONICAL` | Tumor-in-normal contamination range (`[0, 25%]`) |
| `src/solvus_core/bam_scanner.hpp` | `fit_2d` RT-BB grid bounds | `2e-06`, `0.01`, `150`, `40000` | `NUMERICAL` | Search box enclosing `[kMinKappaSub, kMaxKappaSub]` and `[2e-6, 1e-2]` |
| `src/solvus_core/bam_scanner.hpp` | `n_rtbb` depth bin range | `25`, `1000` | `INFRA/TILE` | Interior normal depth range for RT-BB histogram (`kRtbbBins = 24`) |
| `src/solvus_core/bam_scanner.hpp` | `kRtbbBins` clamp & `kMinCalChunkSites` | `23`, `1000` | `INFRA/TILE` | Array index safety (`kRtbbBins - 1`) and chunk eligibility |
| `src/solvus_core/haplotype_realign.hpp` | `realign_band_half` DP band | `10`, `64`, `12`, `260` | `INFRA/TILE` | Pre-existing v0.2.0 banded NW half-width bounds (`kMaxIndelLen + 10 = 260`) |
| `src/solvus_core/models.hpp` | `e_f1`, `e_f2`, `e_base`, `eff_e` | `2e-05`, `1.5e-05`, `0.0001`, `0.25`, `0.5` | `NUMERICAL` | Pre-existing v0.2.0 effective SNV error-rate domain bounds |
| `src/solvus_core/models.hpp` | `eq2_base`, `e_other`, `tin`, `kap_n` | `0.0002`, `0.05`, `0.0008`, `0.25`, `15`, `40`, `250`, `400` | `NUMERICAL` | Pre-existing v0.2.0 likelihood rate and concentration bounds |
| `src/solvus_core/models.hpp` | `bm`, `em`, `log_bf`, `exp` guards | `0.001`, `0.1`, `1000000`, `-700`, `700` | `NUMERICAL` | Pre-existing IEEE-754 exp/log/division overflow-underflow guards |


*Summary:* `0` `CLIFF/HEURISTIC` constants remain among all swept scalar modeling constants; all 20 pre-existing clamp warnings are listed in Section 3.
