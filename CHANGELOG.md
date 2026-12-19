# Changelog

All notable changes to SOLVUS are documented in this file.

## [0.1.0] - 2026-12-19

### Added
- Initial release of SOLVUS (`solvus`), an Apache-2.0 C++20/Python engine with zero tuning knobs.
- Joint 16-hypothesis collapsed Bayesian somatic SNV and indel caller (`solvus.call_somatic`) covering paired tumor/normal, tumor-only (with optional germline/PoN VCF filtering), FFPE/8-oxoG damaged DNA, and auto-detected duplex/UMI ctDNA (`MI`/`RX` tags).
- Sample-learned orientation-resolved substitution error rates (`F1R2`/`F2R1`), continuous orientation-damage prior boost, 4-bin tandem-repeat error scaling, fixed conservative Beta-Binomial dispersion concentrations (`kappa_sub = 2500`, `kappa_n = 1500`), germline-masked mismatch counting, continuous EM Tumor-in-Normal (TiN) estimation, and smooth Empirical-Bayes Beta VAF prior shrinkage toward `Beta(0.7, 1.4)`.
- Surgical banded semi-global affine-gap Phred-weighted Viterbi local haplotype micro-realignment (`src/solvus_core/haplotype_realign.hpp`) for indels up to 80 bp with survivorship-safe count reconciliation and Tan et al. (2015) variant normalization.
- Joint allele-specific CNV, purity/ploidy, WGD, and clonal CCF inference (`solvus.infer_cnv_ploidy`, `src/solvus_core/ploidy_hmm.{hpp,cpp}`): self-calibrated normal-coverage mappability mask, GC-corrected Student-t log2 depth ratio, smooth order-statistic bias-corrected lower-20th-percentile Beta-Binomial BAF concentration, 2-state switch-error HMM supporting optional phased VCFs (`GT` + `PS`), WGD and additive-normal gauge-reduced twin search, overdispersed left-truncated Beta-Binomial Kiefer-Wolfowitz NPMLE clonal CCF with BIC merging (up to 200 EM iterations), and a unit-weight Student-t profile-LRT diploid null test.
- Single-cell allele-specific CNV caller (`solvus.call_sc_cnv`, `python/solvus/sccnv.py`): per-chromosome variational Student-t location EM (`nu = 3`), optional reference-cluster variance tempering, cross-chromosome spike-and-slab ARD with monotone initialization, phased Beta-Binomial allele balance (detecting copy-neutral LOH), and 2-component per-cell Negative Binomial EM.
- Exact pure-Python/NumPy differential twin reference (`solvus._twin`, 64-bit `PS` support), disjoint-slice deterministic OpenMP parallelism (`1t == Nt` byte-identical VCF and JSON), atomic output writes (including `.tbi`) with symlink refusal, truncated-BAM detection (`exit 3`), non-finite input rejection, `allow_pickle=False` NPZ loading, and strict RFC 8259 JSON diagnostics.
- Portable build (`setup.py`, PEP 639 `pyproject.toml`): probes OpenMP (guarded by `#ifdef _OPENMP`, disabled on macOS) and `htslib` (with an explicit warning and simplified SNV-only `pysam` fallback when absent).
