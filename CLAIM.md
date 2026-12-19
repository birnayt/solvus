# SOLVUS v0.1.0 — Verification Claim, Contracts, and Honest Limits

## 1. Program Contracts (`OnCourse` and `Exits`)

### `OnCourse` (Safety at Every Step)
These invariants hold even if a run fails on invalid input or stops mid-execution:
1. **No symlink clobbering:** Before opening inputs or creating outputs, `check_safe_out_dir` (`python/solvus/_io.py`) checks `somatic.vcf.gz`, `somatic.vcf.gz.tbi`, `somatic.vcf`, `segments.tsv`, and `summary.json`. Any symlink aborts with exit code 4 without opening or modifying its target.
2. **No stale outputs on input failure:** Missing files, missing `.fai`/`.bai`/`.csi`/`.crai` indices, invalid BAM headers, and non-finite numeric arrays are rejected before writing any output file.
3. **Atomic writes:** VCF, `.tbi` (indexed on the sibling temp file before rename), `segments.tsv`, and `summary.json` are written to sibling temporary files and moved into place via `os.replace`.

### `Exits` (Return Codes)
- `0`: Completed cleanly with strict RFC 8259 JSON (no `NaN` or `Infinity` literals) and valid sorted, normalized VCF output.
- `2`: Invalid CLI arguments or missing/unreadable input file or index (`.fai`, `.bai`, `.csi`, `.crai`).
- `3`: Corrupt, truncated, or malformed BAM (including `sam_itr_next` read errors `< -1`), FASTA, BED, VCF, or NPZ input (including non-finite `NaN`/`Inf` values or pickled object arrays).
- `4`: Unsafe output path (such as a symlink target).

## 2. What Is Verified

1. **Zero-tuning-knob public API:** `call_somatic`, `infer_cnv_ploidy`, and `call_sc_cnv` accept only I/O, optional auxiliary tracks (`phased_vcf`, `germline_vcf`, `pon_vcf`, `ref_clusters`, sparse alleles), and runtime flags (`threads`, `device`, `verbose`), with no `*args`/`**kwargs` or mode/preset flags.
2. **Twin-reference differential parity:** Compiled C++20 kernels (`solvus._core`) match the pure-Python/NumPy reference (`solvus._twin`) for `log_betabinom` (max relative error `<= 1e-10` on `alpha, beta in [1e-5, 1e4]`, `<= 1.1e-6` up to `1e9`), `phased_baf_loglik` (max relative error `<= 1e-9` across positive, zero, and negative `PS` sentinels), and `score_somatic_locus` (including custom `pi_som`, `pi_som_indel`, `vaf_alpha`, and `vaf_beta`).
3. **Determinism & invariance:** `call_somatic` produces byte-identical decompressed VCF and canonical JSON outputs across `threads=1` and `threads=4`. `infer_cnv_ploidy` is invariant to SNP, SNV, and segment permutations; `call_sc_cnv` is invariant to cell and gene permutations.
4. **Portable C++20 compilation:** Compiles with `-std=c++20 -O3 -Wall -Wextra -Werror` under GCC (with OpenMP and `htslib`) and Clang (without OpenMP, both with and without `htslib`), and builds cleanly with `python3 -W error -m build --no-isolation --sdist --wheel` even when `CXX` is unset. Every `<omp.h>` and `#pragma omp` is guarded by `#ifdef _OPENMP`; `-march=native` is never passed.
5. **Security:** `solvus sccnv` and `solvus ploidy` both open `.npz` archives with `allow_pickle=False`, refusing arbitrary pickled objects.
6. **Empirical benchmarks (`benchmarks/numbers.json`):** Verified on public SEQC2 HCC1395/HCC1395BL paired WGS (development chromosome 20 and held-out independent-center chromosome 22), 24-hour FFPE replicates, physical DNA-mass purity titrations (5%–100%), GIAB HG002/HG003 in-silico mixtures, nine real normal-vs-normal and FFPE-normal-vs-fresh-normal null pairs, 30 planted adversarial artifact traps, 2000x duplex/UMI synthetic ctDNA (0.5%–5% VAF plus pure normal null), synthetic diploid-vs-WGD exact doubled twins, LOH-free WGD/triploid controls, and real diploid PBMC scRNA-seq (random splits and a 35,123-cell FACS-sorted cross-lineage null).

## 3. Trusted Computing Base

Verification stops at the host OS/kernel, POSIX `rename(2)` atomicity, hardware IEEE-754 floating-point arithmetic, compiler toolchains, `pybind11`, `NumPy`, `SciPy`, `pysam`, and `htslib`. A `libc++` (macOS standard library) compile was not executed directly on Linux because `libc++` was unavailable there, though `<cstdlib>` and standard C++20 headers are explicitly included.

## 4. Explicit Non-Claims and Honest Limits

1. **Zero tuning knobs, not strictly parameter-free:** Fixed dimensionless hyperparameters remain and are audited in `METHOD.md` Section 6.
2. **Non-zero somatic SNV null false-positive rate:** Real normal-vs-normal controls yield 0.00–0.49 SNV FPs/Mb on fresh DNA and 0.40–1.05 SNV FPs/Mb on 24-hour FFPE normal vs. fresh normal (lower than matched-run GATK4 Mutect2 and LoFreq, but not strictly zero).
3. **Fixed tiling rather than breakpoint segmentation:** `call_somatic` summarizes CNV on fixed 1 Mb tiles (or user BED rows) without change-point segmentation, so sub-megabase focal events are averaged within tiles. Single-chromosome calls emit a warning because ploidy baselines benefit from multi-chromosome coverage.
4. **Low-purity and high-noise unphased CNV:** Ploidy/purity mode selection becomes sensitive to mappability-mask thresholds and LRR noise (`sigma >= 0.08`) at or below 50% tumor DNA (or purity `<= 0.30` in synthetic held-out stress tests). At 20% DNA mass (14.3% cellularity, 30x) without phasing, SOLVUS shifts to the +1 additive-normal gauge twin (ploidy 4.60 vs. reference 3.01); at 10% and 5% DNA mass (30x) it conservatively returns diploid (`rho = 0, ploidy = 2.0`).
5. **Low-purity SNV sensitivity at 50x vs. full active-region assembly:** At 20% DNA mass (50x), SOLVUS achieves SNV F1 0.529 (precision 0.948) versus GATK4 Mutect2 0.635, because local haplotype micro-realignment runs only on promising indel candidates rather than every active region.
6. **Fixed dispersion and indel length cap:** SNV dispersion (`kappa_sub = 2500`, `kappa_n = 1500`, `rep_snv_kappa = {2500, 800, 60, 15}`) and indel dispersion (`kappa_ins`, `kappa_del`) are fixed rather than fitted from data. Indels longer than 80 bp are not collected, reducing indel sensitivity at very low VAF in ultra-deep coverage (e.g., 10–20 alt reads at 500x–2000x).
7. **Tumor-only recall without a germline panel:** In tumor-only mode, the germline `Beta(35,35)`/`Beta(40,1.2)` hypothesis suppresses clonal somatic variants near 0.50 or 1.00 VAF in high-purity tumors when no matched normal is given.
8. **Simplified no-htslib fallback and CPU execution:** Building without `htslib` falls back (with an explicit warning) to a simplified SNV-only `pysam` scanner without calibration, indels, UMI collapse, or CNV/ploidy. The `device` argument is accepted for API compatibility; execution is CPU-only C++20/OpenMP. Without `bgzip`/`tabix` on `PATH`, the VCF is written as plain gzip without a `.tbi` index.
9. **Scope:** SOLVUS calls SNVs, indels up to 80 bp, and allele-specific CNVs/LOH, not large structural rearrangements. It is research software and is not intended for clinical diagnosis.
