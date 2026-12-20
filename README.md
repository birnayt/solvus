# SOLVUS

**SOLVUS** is an open-source, zero-tuning-knob caller for joint somatic SNVs, indels, and structural deletions (up to 2,000 bp), allele-specific copy number, tumor purity and ploidy, whole-genome doubling (WGD), clonal cancer cell fraction (CCF), duplex ctDNA, and single-cell CNV.

One compiled C++20/Python engine covers paired tumor/normal somatic calling (tested up to single-chromosome scale; see Known issues for memory scaling), FFPE DNA, low-purity mixtures, duplex ctDNA, and single-cell counts. It exposes no user-facing statistical cutoffs or mode switches; key constants and sensitivity sweeps are documented in [METHOD.md](METHOD.md) and [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md).

![Somatic SNV, indel, null-calibration, trap, large-indel, and ctDNA benchmarks (v0.4.0 baseline)](figures/fig1_somatic_benchmarks.png)

*Figure 1 plots v0.4.0 baseline values (e.g., 6h FFPE 2.34/Mb, 24h FFPE 3.22/Mb, GIAB 20% indel 0.43); see the updated v0.4.1 tables below (0.425/Mb, 2.873/Mb, 0.394).*

## What's fixed in 0.4.1

SOLVUS 0.4.1 fixes the EB-EM somatic-rate (`pi_som`) prior runaway on poorly covered exome sites and thin matched normals. It also removes the 3e-7 lower floor on `pi_som` and `pi_som_indel`, keeping only a 1e-12 `log(0)` guard.

New diagnostics report `kappa_sub_at_cap`, `kappa_sub_at_floor`, `pi_som_at_cap`, `pi_som_at_floor`, `pi_som_indel_at_cap`, and `bound_hit` (covering those three rates, not `pi_art_*`).

- **Full-region equal-bp calibration:** Replaces fixed 16-chunk sampling with 16 equal-basepair buckets spanning the full target region. Empty BAM chunks skip reference fetch; CRAM iterators are never skipped (`itr->is_cram`).
- **Callable-set EB-EM & depth histogram:** Restricts the EB-EM numerator to collapsed molecule counts >= 5 and normal depth >= 5 (conservative vs. raw-read >= 5 denominator), uses the 512-bin empirical tumor-depth histogram, and runs EB-EM on zero-candidate regions.

| Null control (SNV / indel / SV FP) | Reference | SOLVUS 0.4.0 | SOLVUS 0.4.1 | 0.4.1 `pi_som` |
| --- | --- | ---: | ---: | ---: |
| SEQC2 exome fresh vs. 24h FFPE (whole BAM) | GRCh38.d1.vd1.fa | 9,041 / 1 / 1 | 6 / 0 / 1 | 3.50e-7 |
| SEQC2 exome fresh vs. 24h FFPE (whole BAM) | GRCh38.fa (no alt) | 8,245 / 1 / 1 | 5 / 0 / 1 | 2.03e-7 |
| SEQC2 exome 24h FFPE vs. fresh (whole BAM) | GRCh38.d1.vd1.fa | 5 / 6 / 0 | 4 / 0 / 0 | 4.43e-7 |
| SEQC2 exome 24h FFPE vs. fresh (SureSelectV6 raw) | GRCh38.d1.vd1.fa | 698 / 0 / 0 | 0 / 0 / 0 | 6.62e-8 |
| SEQC2 exome fresh vs. 24h FFPE (SureSelectV6 raw) | GRCh38.d1.vd1.fa | 1 / 0 / 4 | 1 / 0 / 2 | 9.03e-8 |
| SEQC2 exome 24h FFPE vs. fresh (SureSelectV6 HC) | GRCh38.d1.vd1.fa | 3 / 2 / 0 | 0 / 0 / 0 | 1.17e-7 |
| SEQC2 exome fresh vs. 24h FFPE (SureSelectV6 HC) | GRCh38.d1.vd1.fa | 3 / 0 / 3 | 1 / 0 / 2 | 1.15e-7 |
| SEQC2 69.87 Mb FFPE union (inside / outside / union) | GRCh38.d1.vd1.fa | 3 / 0 / 1,428 SNV | 0 / 0 / 0 SNV | 4.10e-8 |
| SEQC2 69.87 Mb fresh vs. FFPE union | GRCh38.d1.vd1.fa | 74 / 0 / 1 | 2 / 0 / 2 | 1.36e-7 |
| SEQC2 WES N1 vs. N2 / N2 vs. N1 (whole BAM) | GRCh38.d1.vd1.fa | 4 / 1 / 0 & 477 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 1.07e-8 & 1.99e-8 |
| COLO829BL chr22 50/50 split (deduplicated, both orders) | GRCh38.d1.vd1.fa | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 5.16e-8 & 6.41e-8 |
| COLO829BL chr22 50/50 split (unmarked 11.92% dups) | GRCh38.d1.vd1.fa | 313 / 0 / 0 & 295 / 28 / 5 | 37 / 0 / 0 & 39 / 24 / 5 | 3.07e-5 & 3.01e-5 |
| SEQC2 chr20 thinned normal (5x / 10x / 20x / 40x) | GRCh38.d1.vd1.fa | 459 / 0 / 1 / 0 SNV | 0 / 0 / 0 / 0 SNV | 1.21e-7 at 5x |
| SEQC2 chr20 thinned normal reverse (5x / 10x / 20x / 40x) | GRCh38.d1.vd1.fa | 469 / 0 / 0 / 0 SNV | 0 / 0 / 0 / 0 SNV | 1.63e-7 at 5x |
| COLO829BL chr22 markdup thinned normal (5x / 10x / 16.5x) | GRCh38.d1.vd1.fa | 1,436 / 129 / 0 & 1,498 / 93 / 0 SNV | 87 / 5 / 0 & 273 / 3 / 0 SNV | 9.47e-6 & 2.37e-5 at 5x |

- **Unmarked duplicates on COLO829:** `colo829_N_chr22` carries 11.92% unmarked PCR duplicates (1,220,113 of 10,236,877 reads). After `samtools markdup`, both 0.4.0 and 0.4.1 emit 0/0/0 in both orders; always mark duplicates first.
- **Unrestricted traps, ctDNA & 4-start invariance:** Without `--region`, 0.4.1 emits 45/45 true variants with 0 FPs on traps (vs. 10 FPs in 0.4.0) and 48/48 duplex ctDNA SNVs (vs. 32). All 6 nulls reach identical `pi_som` from 3e-7 to 1e-4 starts.
- **In-BED parity:** Inside SureSelectV6 HC, raw capture BED and HC BED match identically (0/0 and 3/3). The 69.87 Mb FFPE union matches its inside subset (0/0; 1 diff reversed). Whole-BAM differs by 3 calls per order due to `chrM`/decoy contigs.
- **Exome calibration runtime & 5x normals:** Full-region calibration adds +20% to +134% wall time on the 14 exome nulls (e.g., 49.8 to 116.7 s on 69.87 Mb fresh-vs-FFPE union; 52.1 to 72.2 s on GRCh38.fa). At 5x normal depth on COLO829BL chr22, 87 and 273 false SNVs remain (5/3 at 10x; 0/0 at 16.5x).
- **Small-window VAF-BMA & GIAB shifts:** On two 10 Mb dev chr20 slices, accurate calibration/depth tips the 37-node VAF BMA to (2.91, 3.17): 20–30 Mb SNV drops 122/2 (0.938) to 111/1 (0.895) and 30–40 Mb drops 162/4 (0.936) to 150/1 (0.906; 4 other slices identical; full chr20 0.943). Dev GIAB 20% indel shifts 0.427 to 0.394 (10%: 0.470 to 0.461; 5%: 0.149 to 0.127, FPs 20 to 10).

## Known issues (0.4.1)

- **Memory grows linearly with region size (0.5.0 target):** On `COLO829` chr20 (~100x, 4t), peak RSS is 3.07 GB (10 Mb) and 18.83 GB (64.4 Mb, 0.292 GB/Mb; 20.27 GB at 16t in 0.4.1). **SOLVUS has never been run end-to-end on a full 3.1-Gb human whole-genome pair.**
- **Single-strand amplicon panels (0.5.0 target):** Where all reads lie on one strand, true variants are filtered as `ARTIFACT_STRAND`. On SEQC2 AmpliSeq (280 truth SNVs), 29 (10.4%) are filtered as `ARTIFACT_STRAND` (F1 0.8491 MNV-atomized in 0.4.1).
- **Tumor-only mode (`--normal` omitted) is not reliable (0.5.0 target):** On SEQC2 `chr20:30-40 Mb` (180 SNVs, 3 indels), tumor-only calls 25/103 SNVs (F1 0.162; 24/103 repo scorer) and 0/3 indels (25 FP), vs. 150/1 SNVs (F1 0.906) and 2/1 indels (F1 0.667) paired in 0.4.1 (0.4.0 paired: 162/4 and 2/2). Use a matched normal.

## Key capabilities

- **Unified 16-hypothesis locus caller:** Scores SNVs and indels symmetrically under a shared-overdispersion null, exact Binomial shared-artifact model, germline het/hom, orientation damage (FFPE/8-oxoG), strand, read-end, soft-clip, quality, mismatch, multi-allelic, and duplex-discordance hypotheses.
- **LOH-invariant dispersion and region-robust `kappa_sub`:** Estimates SNV `kappa_sub` strictly from the matched normal via centered chunk-level Student-t4 IRLS right-truncated MAP (invariant to tumor LOH), and fits 10 of 12 repeat-bin SNV/indel dispersions via pooled normal-only 2- and 3-component RT-BB MAP.
- **Hierarchical-Bayes VAF prior:** Replaces fixed pseudo-count shrinkage with a 37-model Bayesian model average over Beta VAF priors under a unit-information KL prior and exact Gamma-Poisson thinned-process marginal evidence (Jeffreys rate prior).
- **Indels and structural deletions up to 2,000 bp:** Combines CIGAR extraction (up to 250 bp), symmetric right/left soft-clip resolution (15 to 250 bp), banded affine-gap Viterbi local realignment, and supplementary `SA`-tag split-read plus discordant-pair deletion calling (251 to 2,000 bp) with exact normalized alleles.
- **Hierarchical marginalized CNV, purity/ploidy, and CCF:** Runs exact 2-channel PELT segmentation over 100 kb depth and folded-BAF bins when no BED is supplied, then marginalizes discrete copy-number states under an analytical undoubled/doubled Poisson prior with a segment-level reflected-Gaussian BAF random effect and exact left-truncated clonal CCF EM.
- **Automatic duplex ctDNA collapsing:** Detects `MI` (or `RX`) UMI tags automatically, collapsing PCR duplicates and separating concordant duplex pairs from single-strand damage without a separate mode switch.
- **Single-cell allele-specific CNV:** Uses per-chromosome variational Student-t location EM, cross-chromosome spike-and-slab ARD, and optional phased Beta-Binomial allele balance to suppress depth shifts and focal lineage bursts while detecting copy-neutral LOH.
- **Deterministic, safe, and portable:** Disjoint-slice OpenMP parallelism guarantees byte-identical VCF, JSON, and segment outputs across 1 and 4 threads, with strict `SEQ='*'` and `QUAL='*'` guards, GCC 15 compatibility, and clean Clang builds (`-Wall -Wextra -Werror`) under Apache-2.0.

## Installation

```bash
pip install solvus
```

For native streaming speed (recommended), install `htslib` (`conda install -c bioconda htslib` or `brew install htslib`) before building from source. When `htslib` is absent, SOLVUS compiles cleanly and falls back with a warning to a simplified SNV-only `pysam` scanner.

## Quick start

```bash
# Paired tumor/normal SNV, indel/SV (<= 2,000 bp), adaptive CNV, purity/ploidy, and clonal CCF
solvus call --tumor tumor.bam --normal normal.bam --ref GRCh38.fa --out results/ --threads 8

# Optional phased germline VCF (for example from CHIASM or CARINA)
solvus call --tumor tumor.bam --normal normal.bam --ref GRCh38.fa --phased-vcf phased.vcf.gz --out results/

# Direct array-level CNV, purity/ploidy, WGD, and CCF inference
solvus ploidy --input panel.npz --out ploidy.json

# Single-cell allele-specific CNV inference
solvus sccnv --input scrna.npz --out sccnv.json
```

```python
import solvus

res = solvus.call_somatic("tumor.bam", "GRCh38.fa", "results/", normal_bam="normal.bam", threads=8)
print(res["purity"], res["ploidy"], res["is_wgd"], res["n_clones"])
```

## Benchmarks (v0.4.1)

SOLVUS 0.4.1 updates calibration sampling, the EB-EM callable-set domain, and the unfloored Jeffreys rate prior on top of v0.4.0. All numbers below are read directly from [benchmarks/numbers.json](benchmarks/numbers.json).

Every SNV, indel, null, and panel accuracy cell below is freshly measured on v0.4.1. Wall-time columns in the SEQC2 tables carry over v0.4.0 32-vCPU reference times; see CPU scaling below for paired v0.4.0 vs. v0.4.1 timings.


### Independent Open Benchmark (v0.3.1 baseline & v0.4.1 replay)

On the frozen 15-dataset open-tier eval pack (16t, 972 s, peak RSS 20.27 GB), `solvus==0.4.1` reaches mean SNV F1 **0.8048** (+4.65 pp vs. best incumbent; 0.3.1: +4.70 pp) and mean Indel F1 **0.5330** (+5.95 pp; 0.3.1: +6.85 pp).

On the same pack, 0.4.1 cuts the 69.87 Mb FFPE union null from **1,428 to 0 FPs**, WES N1-vs-N2 from **0/0/2 SV to 0/0/0**, COLO829BL chr22 unmarked from **127 to 79 SNVs** (**0/0/0** after `markdup`), and HG005 chr21 **0/0/0** (COLO829 ploidy **3.2327**).


On the independent open benchmark (15 real-data datasets, MNV-atomized; measured on `solvus==0.3.1`; 0.4.0/0.4.1 measurements are labelled explicitly below):

- **Somatic SNV F1 (11 datasets vs. best of Mutect2 4.6.2.0, Strelka2 2.9.10, LoFreq 2.1.5; tie band ±0.20 pp):** **6 wins, 0 ties, 5 losses** (median Δ **+1.31 pp**, IQR 4.97 pp). Wins: SEQC2 WES FD1 (+6.37 pp, 0.8813 vs. 0.8176), SEQC2 24h FFPE WES (+1.31 pp, 0.7030 vs. 0.6899), COLO829 chr20 (+1.42 pp, 0.9043 vs. 0.8901), and ctDNA 1%/2%/5% VAF. Losses: **SEQC2 AmpliSeq** (−7.57 pp, 0.8485 vs. Strelka2 0.9242), **SEQC2 WGS chr16** (−2.00 pp, 0.9201 vs. LoFreq 0.9401), **COLO829 25% purity** (−1.00 pp, 0.8918 vs. Strelka2 0.9017), **10% ctDNA** (−0.45 pp), and **COLO829 chr22** (−0.25 pp, 0.7719 vs. LoFreq 0.7744).
- **Somatic Indel F1 (11 datasets, MNV-atomized):** **7 wins, 0 ties, 4 losses** (median Δ **+6.26 pp**, IQR 15.94 pp). Wins: COLO829 chr20 (+17.51 pp, 0.4828 vs. Strelka2 0.3077), COLO829 chr22 (+6.48 pp, 0.2609 vs. 0.1961), SEQC2 24h FFPE WES (+3.21 pp, 0.6154 vs. Mutect2 0.5833), and all four ctDNA VAFs. Losses: **AmpliSeq** (−9.33 pp, 0.6400 vs. Strelka2 0.7333), **COLO829 25% purity** (−8.91 pp, 0.3846 vs. Strelka2 0.4737), **SEQC2 WGS chr16** (−0.50 pp, 0.8108 vs. 0.8158), and **SEQC2 WES FD1** (−0.44 pp, 0.7619 vs. 0.7664).
- **ctDNA titration (200× GIAB, 1%–10% VAF, MNV-atomized):** 1% VAF: SNV **0.3069** (vs. Strelka2 0.0644 / Mutect2 0.0140), Indel **0.2114** (vs. 0.0085 / 0.0084); 2% VAF: SNV **0.6930** (vs. 0.4188 / 0.1782), Indel **0.3899** (vs. 0.1170 / 0.0968); 5% VAF: SNV **0.9512** (vs. 0.9300 / 0.8319), Indel **0.6526** (vs. 0.5183 / 0.4708); 10% VAF: SNV **0.9861** (vs. Strelka2 0.9906, −0.45 pp), Indel **0.7509** (vs. 0.6883).
- **Open-gate somatic traps & invariance:** On balanced-F1R2/F2R1 open-gate traps (49–50/50 planted somatic SNVs recalled), SOLVUS 0.3.1 calls **0/20** read-end traps (vs. Mutect2 20/20, Strelka2 20/20) and **0/20** strand traps with 0 background FPs. Exact 0/1,643 flips on ATC1 row+column shuffle and 0/43 SNV flips on real-data reverse complement.
- **COLO829 22-autosome purity/ploidy (published genome-wide truth: purity 1.00, ploidy 3.33, WGD True):** SOLVUS 0.3.1 achieves purity 0.9941 and WGD True, but overshoots ploidy to **5.6949** (+2.36 vs. 3.33; 0.2.0: 6.2657). With the eval pack's covered `>= 100 kb` BED, `solvus==0.4.1` achieves ploidy **3.2327** (purity 0.9949, WGD True; `solvus==0.4.0` also gave 3.2327 with that BED and **3.864** without BED).
- **Single-cell CNV (`GSE148673`, 3 patient tumors):** Closely tracks CopyKAT on aneuploid `TNBC1` (0.9805 vs. 0.9956, −1.51 pp) and `ATC1` (0.9758 vs. 0.9857, −0.99 pp) in <0.7 s with 0/0 normal-split false CNAs, but on the single-event tumor `DCIS1` it detects the pseudobulk chr15 loss (posterior 0.958) yet calls **0 of 1,101 cells** as aneuploid (F1 **0.0000** vs. CopyKAT 0.9647).
- **Null findings (0.3.1):** On SEQC2 24h FFPE normal vs. fresh normal with the 69.87 Mb pooled callable BED, `pi_som` flips open 2,245× and emits **1,428 SNV FPs** (1,148 inside SureSelectV6 HC exons; splitting the union gives 3 inside and 0 outside; **714×** worse than `0.2.0`'s **2 SNV FPs**; on the 80.71 Mb SureSelectV6 HC BED it emits 3 SNV / 2 indel / 0 SV FPs). On SEQC2 WES N1-vs-N2 (80.71 Mb HC BED), 0.3.1 emits 0 SNVs/indels but **2 false >250 bp PASS deletions** (reverse: 0; fresh-vs-FFPE: 3 SNV + 3 false SVs). On the thin-normal `COLO829BL` chr22 split (~20× vs. ~20×), 0.3.1 emits **127 SNV / 3 indel / 1 SV** (131 total; reverse **205 / 16 / 2** = 223 total) — below `0.2.0` (749 total) and Mutect2 (318 SNV / 20 indel = 338 total), above Strelka2 on total calls (107: 58 SNV / 49 indel) and 2.2× higher on SNVs alone.
- **Runtime & memory at depth (0.3.1 independent vs. 0.4.0 own measurement):** On `COLO829` chr20 (~100×, 64.4 Mb), `solvus==0.3.1` took **1,856.8 s** (31.0 min) and **36.32 GB** peak RSS (5.6× slower than Strelka2 333.7 s, 2.5× slower than Mutect2 747.2 s, 3.0× slower than LoFreq 627.1 s); `COLO829` chr22 took 1,065.1 s / 32.28 GB; 10 Mb ~179× HG005 N-vs-N took 36.19 GB. In our own measurement on `solvus==0.4.0` (`COLO829` chr20 ~100×), wall time is much lower (**206.17 s** at 4 threads, **100.99 s** at 16 threads; measured while sibling CPU jobs shared the host — uncontended wall time is equal or lower), while memory still grows linearly with region length (**3.07 GB** for 10 Mb → **18.83 GB** for 64.4 Mb chr20 at 4 threads, **0.292 GB/Mb**; 20.25 GB at 16 threads).

### New held-out centers, FFPE, 1 ng input, and CASTLE 200x lines

Across five new SEQC2 chr15 slices (40 to 60 Mb, 19.63 Mb HC), SOLVUS 0.4.1 ties Mutect2 on NC fresh SNVs (0.936), beats both Mutect2 and LoFreq on all three FFPE and 1 ng SNV slices, and beats Mutect2 on all five indel slices by 29 to 48 points (6 true indels/slice; 2 on Hs578T, 12 on HCC1954).

Carried-over v0.4.0 4-thread wall times are 55x to 64x faster than Mutect2 (19x to 28x faster than LoFreq).

| Dataset | SOLVUS 0.4.1 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.4.1 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| NC fresh WGS (chr15, 20 Mb) | 0.936 | 0.936 | 0.957 | 0.667 | 0.375 | 6.0 s / 389 s |
| NV NovaSeq WGS (chr15, 20 Mb) | 0.952 | 0.963 | 0.970 | 1.000 | 0.526 | 14.2 s / 850 s |
| 6h FFPE IL WGS (chr15, 20 Mb) | 0.893 | 0.840 | 0.848 | 0.727 (0.667) | 0.250 | 11.6 s / 747 s |
| 2h FFPE GZ WGS (chr15, 20 Mb) | 0.899 | 0.860 | 0.847 | 0.600 (0.545) | 0.182 | 8.0 s / 480 s |
| 1 ng input WGS (chr15, 20 Mb) | 0.916 | 0.869 | 0.864 | 0.667 | 0.320 | 7.7 s / 426 s |
| Hs578T 200x WGS (chr16, 20 Mb)* | 0.783 | 0.871 | 0.944 | 0.667 | 0.083 | 47.3 s / 3575 s |
| HCC1954 200x WGS (chr16, 20 Mb)* | 0.926 | 0.944 | 0.915 | 0.750 | 0.414 | 49.0 s / 3544 s |

*On the two 200x CASTLE chr16 slices (10 to 30 Mb), Mutect2 timed out at 40 min unsharded and was run across four parallel 5 Mb shards at 2 threads each; the table reports the summed shard time (wall time 1051 s and 1010 s).

### Earlier held-out SEQC2 suites (EA/LL, NS, and IL centers)

Across all 19 matched 4-thread SEQC2 held-out slices (carried-over v0.4.0 wall times below), SOLVUS 0.4.0 runs 37.8x to 114.0x faster than Mutect2 and 17.5x to 54.3x faster than LoFreq. Indels are scored up to 50 bp to match the SEQC2 truth VCF cap (unfiltered F1 in parentheses when larger deletions are called).

| Dataset | SOLVUS 0.4.1 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.4.1 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| EA fresh WGS (chr18, 20 Mb) | 0.958 | 0.970 | 0.960 | 0.961 | 0.966 (0.933) | 0.875 | 10.9 s / 579 s |
| LL fresh WGS (chr18, 20 Mb) | 0.936 | 0.933 | 0.929 | 0.895 | 0.857 (0.828) | 0.757 | 7.6 s / 415 s |
| EA fresh WGS (chr17, 15 Mb) | 0.950 | 0.945 | 0.939 | 0.935 | 0.667 | 0.667 | 10.4 s / 446 s |
| 6h FFPE WGS (chr18, 20 Mb) | 0.844 | 0.865 | 0.823 | 0.726 | 0.846 (0.815) | 0.533 | 13.0 s / 821 s |
| 20% DNA, 80x (chr18, 20 Mb) | 0.845 | 0.836 | 0.793 | 0.793 | 0.636 (0.609) | 0.667 | 11.2 s / 691 s |
| 10% DNA, 80x (chr18, 20 Mb) | 0.644 | 0.618 | 0.529 | 0.560 | 0.400 | 0.444 | 10.2 s / 653 s |
| 5% DNA, 80x (chr18, 20 Mb) | 0.341 | 0.280 | 0.239 | 0.220 | 0.333 | 0.300 | 10.8 s / 626 s |

| Dataset | SOLVUS 0.4.1 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.4.1 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| NS fresh WGS (chr21, 20 Mb) | 0.912 | 0.914 | 0.906 | 0.908 | 0.952 (0.909) | 0.667 | 3.3 s / 380 s |
| NS fresh WGS (chr19, 15 Mb) | 0.942 | 0.928 | 0.929 | 0.851 | 0.692 | 0.667 | 8.2 s / 544 s |
| 24h FFPE-F WGS (chr21, 20 Mb) | 0.900 | 0.903 | 0.861 | 0.837 | 1.000 (0.957) | 0.667 | 10.7 s / 807 s |
| 50% DNA, 50x (chr21, 20 Mb) | 0.899 | 0.888 | 0.848 | 0.874 | 0.952 (0.909) | 0.710 | 12.0 s / 453 s |
| 20% DNA, 50x (chr21, 20 Mb) | 0.686 | 0.686 | 0.607 | 0.583 | 0.625 (0.588) | 0.364 | 4.4 s / 452 s |
| 10% DNA, 80x (chr21, 20 Mb) | 0.545 | 0.521 | 0.380 | 0.335 | 0.308 | 0.471 | 7.2 s / 752 s |
| 5% DNA, 80x (chr21, 20 Mb) | 0.148 | 0.140 | 0.084 | 0.093 | 0.000 | 0.000 | 7.2 s / 738 s |

| Dataset | SOLVUS 0.4.1 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.4.1 Indel <=50 (all) | Mutect2 Indel |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| IL fresh WGS (chr22, 15 Mb) | 0.967 | 0.963 | 0.937 | 0.932 | 0.867 (0.812) | 0.667 |
| 24h FFPE IL WGS (chr22, 15 Mb) | 0.829 | 0.818 | 0.728 | 0.582 | 0.692 (0.643) | 0.417 |
| 10% DNA, 80x (chr22, 15 Mb) | 0.696 | 0.700 | 0.616 | 0.657 | 0.529 (0.500) | 0.480 |
| 5% DNA, 80x (chr22, 15 Mb) | 0.422 | 0.420 | 0.400 | 0.373 | 0.077 (0.074) | 0.111 |

On full-chromosome benchmarks (16t), SOLVUS 0.4.1 reaches SNV F1 0.948, indel <=50 bp 0.800, all 0.721 on IL chr22 (6 replicated deletions >50 bp; carried-over v0.4.0 wall time 13.8 s) and SNV F1 0.943, indel <=50 bp 0.889, all 0.847 on dev chr20 (v0.4.0: 14.2 s).

### Real null controls (bidirectional)

All 25 real normal-vs-normal and FFPE-normal configurations tested in both input orders (50 of 50 runs, including all five new chr15 pairs) return exact diploid purity 0.000, ploidy 2.000, and no WGD. On the five new chr15 nulls, SOLVUS 0.4.1 emits 1 total SNV FP vs. 132 for Mutect2 and 121 for LoFreq (and 3 indel FPs vs. 100 for Mutect2).

| Null pair | 0.4.1 SNV/Mb | Mutect2 SNV/Mb | LoFreq SNV/Mb | Indel FP (0.4.1 / M2) | 0.4.1 Purity / Ploidy |
| --- | ---: | ---: | ---: | ---: | ---: |
| NV1 vs NV2 N-vs-N (chr15, 20 Mb, new) | 0.000 | 0.000 | 0.102 | 0 / 3 | 0.000 / 2.000 |
| NC vs NV N-vs-N (chr15, 20 Mb, new) | 0.000 | 0.051 | 0.153 | 1 / 0 | 0.000 / 2.000 |
| 6h FFPE-IL-N vs NC-N (chr15, 20 Mb, new) | 0.000 | 3.769 | 3.209 | 0 / 14 | 0.000 / 2.000 |
| 2h FFPE-GZ-N vs NV-N (chr15, 20 Mb, new) | 0.051 | 0.662 | 1.019 | 0 / 8 | 0.000 / 2.000 |
| 1 ng N vs NC-N (chr15, 20 Mb, new) | 0.000 | 2.241 | 1.681 | 2 / 75 | 0.000 / 2.000 |
| EA vs LL N-vs-N (chr18, 20 Mb) | 0.000 | 0.993 | 0.567 | 0 / 14 | 0.000 / 2.000 |
| EA vs LL N-vs-N (chr17, 15 Mb) | 0.000 | 1.479 | 1.218 | 1 / 14 | 0.000 / 2.000 |
| 6h FFPE-A-N vs EA-N (chr18, 20 Mb) | 0.425 | 4.537 | 2.978 | 0 / 28 | 0.000 / 2.000 |
| NS N-vs-N (chr21, 20 Mb) | 0.000 | 0.558 | 1.723 | 0 / 5 | 0.000 / 2.000 |
| NS N-vs-N (chr19, 15 Mb) | 0.000 | 1.189 | 2.237 | 0 / 7 | 0.000 / 2.000 |
| 24h FFPE-F-N (chr21, 20 Mb) | 0.101 | 2.839 | 1.419 | 0 / 15 | 0.000 / 2.000 |
| IL N-vs-N full (chr22, 50.8 Mb) | 0.000 | — | — | 0 / — | 0.000 / 2.000 |
| IL N-vs-N slice (chr22, 15 Mb) | 0.000 | 0.701 | 0.771 | 0 / 8 | 0.000 / 2.000 |
| 24h FFPE-IL-N (chr22, 15 Mb) | 2.873 | 6.658 | 4.275 | 1 / 14 | 0.000 / 2.000 |
| GIAB HG002 N-vs-N (chr22, 10 Mb) | 0.000 | — | — | 0 / — | 0.000 / 2.000 |
| Dev fresh N-vs-N full (chr20, 64.4 Mb) | 0.000 | — | — | 0 / — | 0.000 / 2.000 |
| Dev fresh N-vs-N (chr20, 10 Mb) | 0.000 | 0.101 | 0.505 | 0 / 1 | 0.000 / 2.000 |
| Dev 24h FFPE-N (chr20, 15 Mb) | 0.067 | 2.424 | 2.491 | 0 / 26 | 0.000 / 2.000 |
| Dev GIAB N-vs-N (chr20, 10 Mb) | 0.000 | 0.000 | 0.000 | 0 / 0 | 0.000 / 2.000 |

### Allele-specific CNV, purity, ploidy, and WGD (20 panels)

![SOLVUS v0.4.0 CNV, ploidy, WGD, single-cell CNV, and CPU scaling (v0.4.0 baseline)](figures/fig2_cnv_wgd_sccnv_scaling.png)

*Figure 2 plots v0.4.0 baseline values; all 20 panel calls are unchanged in v0.4.1 (see paired 16-vCPU v0.4.1 timings in CPU scaling below).*

Without a phased VCF, SOLVUS 0.4.1 detects 1 of 2 held-out 10% panels under the nested null: the 50x held-out 3 panel (log-likelihood gain 10.08 vs. threshold 9.97, margin 0.11; up from 6.07 in v0.3.1; f_DNA 0.095, ploidy 2.778, WGD true, 60 of 62 blocks within 1 copy, LOH F1 0.986).

The 30x held-out 1 panel remains missed (gain 5.36 vs. 9.97; up from -0.75 in v0.3.1), as do both 5% panels (3.72 and 3.58; 3.59 in v0.4.0).

Because SOLVUS averages ploidy over the 53 or 54 informative heterozygous-SNP blocks (not all 62 blocks, whose mean is 3.007), matched-block ASCAT error drops from 0.285 to 0.107 across the 11 existing detected panels (exact 0.000 error vs. 2.849 on NV, EA, and dev 100%; 0.019 on 10% 50x).

The 75% and 50% panels shift slightly farther (0.019 to 0.037, 0.019 to 0.111, and 0.130 to 0.148) while within-1-copy and LOH F1 (0.971 to 0.986) improve or hold.

| Panel (SOLVUS 12t / FACETS 1t) | Split | True f_DNA | 0.4.1 f_DNA | FACETS f_DNA | 0.4.1 Ploidy | 0.3.1* Ploidy | FACETS Ploidy | LOH F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HCC1395 100% NC (40x) | New | 1.000 | 0.997 | 0.962 | 2.962 | 2.943 | 5.795 | 0.986 |
| HCC1395 100% NV (80x) | New | 1.000 | 0.996 | 0.969 | 2.849 | 3.075 | 5.569 | 0.986 |
| HCC1395BL NC vs NV null | New | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 | — |
| HCC1395 100% EA (50x) | Held-out 3 | 1.000 | 0.996 | 0.841 | 2.849 | 2.962 | 2.979 | 0.986 |
| HCC1395 100% LL (40x) | Held-out 3 | 1.000 | 0.997 | 0.962 | 2.943 | 2.943 | 5.681 | 0.986 |
| HCC1395 75% (50x) | Held-out 3 | 0.750 | 0.749 | 0.986 | 2.759 | 2.815 | 7.512 | 0.986 |
| HCC1395 10% (50x) | Held-out 3 | 0.100 | 0.095 | 0.313 | 2.778 | 2.000 | 2.126 | 0.986 |
| HCC1395 5% (50x) | Held-out 3 | 0.050 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 | — |
| HCC1395BL EA vs LL null | Held-out 3 | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 | — |
| HCC1395 100% NS (50x) | Held-out 2 | 1.000 | 0.995 | 0.944 | 3.151 | 3.792 | 2.591 | 0.971 |
| HCC1395 20% (50x) | Held-out 2 | 0.200 | 0.190 | 0.153 | 2.648 | 2.593 | 1.795 | 0.986 |
| HCC1395BL NS null | Held-out 2 | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 | — |
| HCC1395 100% IL (50x) | Held-out 1 | 1.000 | 0.997 | 0.960 | 2.981 | 3.259 | 2.805 | 0.986 |
| HCC1395 75% (30x) | Held-out 1 | 0.750 | 0.744 | 0.986 | 2.685 | 2.815 | 7.614 | 0.986 |
| HCC1395 10% (30x) | Held-out 1 | 0.100 | 0.000 | 0.229 | 2.000 | 2.000 | 2.042 | — |
| HCC1395 5% (30x) | Held-out 1 | 0.050 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 | — |
| HCC1395 100% (30x) | Dev | 1.000 | 0.996 | 0.988 | 2.849 | 2.925 | 4.775 | 0.986 |
| HCC1395 50% (30x) | Dev | 0.500 | 0.482 | 0.495 | 2.648 | 2.667 | 2.854 | 0.986 |
| HCC1395 20% (30x) | Dev | 0.200 | 0.191 | 0.448 | 2.648 | 2.500 | 2.944 | 0.986 |
| HCC1395BL N-vs-N null | Dev | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 | — |

*v0.3.0 ploidy shown for the three new panels (NC, NV, and NC vs NV null). Mean f_DNA error across the 11 existing detected panels drops from 0.0157 to 0.0062 (2.55x), driven mainly by detecting the 10% 50x panel (0.0073 to 0.0063 across the other 10 panels).

On the 14 synthetic diploid-vs-WGD and clonal CCF suites (9 dev + 5 held-out), SOLVUS 0.4.0 reaches 14/14 WGD and 14/14 clone-count accuracy (0.000 ploidy MAE; dev purity MAE 0.0021 phased and 0.0021 unphased, down from 0.0119 in v0.3.1; held-out 0.0014 phased and 0.0013 unphased).

### Traps, long indels, ctDNA, single-cell CNV, and null battery

- **Synthetic traps and duplex ctDNA:** 30/30 traps rejected (0 background FPs), 30/30 SNVs, 10/10 indels, 5/5 TiN; 48/48 duplex ctDNA (F1 1.000, 0 single-strand and 0 null FPs); 10/10 large indels (90 to 220 bp, 0/5 trap FPs); 5/5 structural deletions (350 to 1400 bp, 0/3 trap FPs).
- **Synthetic CNV nulls & margins:** 0/160 BAF-jitter nulls (max gain 0.12 vs. threshold 7.49, down from 0.16), 0/126 adversarial nulls, 0/30 AR(1) wave nulls, 0/440 across 22 additional families, and 0/10 structureless Gaussian-LRR / uniform-rate single-cell Poisson size cells (max ploidy gain 1.12 vs. 9.22 at 40 segments, down from 1.47). Across all 50 bidirectional real normal runs, max gain is 1.68 vs. 7.49 (down from 3.65 in v0.3.1).
- **Single-cell CNV:** 0 false calls on PBMC 3k random and cross-lineage splits in both orders (0/0), 3 depth-preserving Poisson redraws (0, 0, 0), 3x depth shift (0), linear depth ramp (0), raw deepest-vs-shallowest cells (0), and 4/4 spiked events recovered (cell FPR 0.0, TPR 1.0). Purified PBMC 4k and 35k nulls remain 0 (unchanged code path).
- **Determinism and shuffle invariance:** Zero random-number generator calls in `src/` or `python/`. Output is byte-identical across 1 and 4 threads (including BED shuffle of 208 records) and has exact 0.0 purity, ploidy, and log-likelihood drift under segment/SNP/SNV shuffling even at 80+ segments.

### CPU scaling and peak memory (paired v0.4.0 vs. v0.4.1)

Paired isolated interleaved runs (3 repeats after 1 warmup, fresh-subprocess `VmHWM` on a dedicated 16-vCPU host; median reported) comparing v0.4.0 vs. v0.4.1:

- **10 Mb dev chr20 (1 / 4 / 8 / 16t):** 15.64 / 5.93 / 4.53 / 4.30 s -> 17.48 / 6.32 / 4.97 / 4.65 s (+6.6% to +11.7%); RSS 190.2 / 262.6 / 344.3 / 515.6 -> 190.2 / 262.3 / 345.0 / 516.6 MB.
- **Full chr20 / chr22 / 20% panel (16t):** 19.97 -> 22.73 s (RSS 2390.2 -> 2405.3 MB), 19.62 -> 26.63 s (RSS 1552.8 -> 1476.6 MB), 10.96 -> 14.05 s (RSS 616.8 -> 633.9 MB).
- **2000x ctDNA (4t) & 14 exome nulls (8t):** ctDNA 0.83 -> 1.47 s (RSS 223.6 -> 212.6 MB); exome nulls +20% to +134% (e.g., 49.8 -> 116.7 s on 69.87 Mb union, 80.6 -> 146.1 s on SureSelectV6 HC).

#### v0.4.0 vs. v0.3.1 (carried-over 32-vCPU reference)

Measured on the 10 Mb dev chr20 slice (50x) on a 32-vCPU host using fresh-process `VmHWM` peak RSS:

- **1 / 4 / 8 / 16 threads:** 11.04 / 3.98 / 2.93 / 2.73 s (vs. v0.3.1 26.32 / 8.18 / 5.24 / 4.26 s).
- **Peak RSS (1 / 4 / 8 / 16 threads):** 186.9 / 258.7 / 339.4 / 507.6 MB (down 8 to 367 MB vs. v0.3.1; full chr20 16t drops 2985.1 to 2376.3 MB, panel 20% 16t drops 810.3 to 599.8 MB).
- **2000x duplex ctDNA (4t):** 0.45 s (vs. 0.65 s), peak RSS 232.8 MB (up 18.8 MB from 214.0 MB due to fused calibration holding duplicate probes during Pass 1).

## Limitations

- **Cross-chemistry FFPE null SNVs:** On the two cross-chemistry FFPE-normal vs. fresh-normal pairs noted above, SNV FPs are higher than in v0.2.0 (2.873 and 0.425/Mb in 0.4.1, down from 3.224 and 2.340/Mb in 0.4.0) when the fresh normal carries a much higher estimated `kappa_sub` than the damaged tumor, though still below Mutect2 and LoFreq.
- **CNV ploidy & low-purity:** On 100% NS, SOLVUS 0.4.1 gives f_DNA 0.995, ploidy 3.151 (0.321 above ASCAT mean 2.830). Without phasing, it detects 1 of 2 held-out 10% panels (50x by +0.11 over 9.97); 30x 10% (5.36) and both 5% panels abstain (pass `--phased-vcf`).
- **Runtime vs. earlier releases:** In v0.4.0 (32-vCPU), 1t chr20 10 Mb took 11.04 s (37.8x–114.0x faster than Mutect2). Full-region calibration in v0.4.1 adds +6.6% to +11.7% (chr20 10 Mb), +13.8% (full chr20), +35.8% (chr22), +28.3% (panel 20%), +76.7% (ctDNA, RSS -11 MB), and +20% to +134% (exome nulls).
- **Linear memory scaling:** On full-chromosome ~100x WGS (`COLO829` chr20), peak memory scales linearly at 0.292 GB/Mb (18.83 GB at 4 threads); see Known issues above.
- **Flat uniform-LRR structureless null & Hs578T recall:** Under unmodelled flat Uniform segment LRR with Binomial(0.5) BAF across 160 to 640 segments (120 runs), SOLVUS 0.4.0 emits 16/120 false 1 to 2% purity calls (improved from 23/120 in v0.3.1; Gaussian LRR gives 0/140). On the 200x Hs578T chr16 slice (55 HC SNVs), SNV F1 is 0.783 (precision 0.973, recall 0.655) vs. Mutect2 0.871 and LoFreq 0.944.
- **Repeat-bin dispersion variability & SV scope:** Unlike `kappa_sub`, the 10 newly fitted repeat-bin dispersions are pooled (not chunk-IRLS) and vary across disjoint 10 Mb windows of the same normal (2.2x to 334x). `rep_snv_kappa[3]` stays fixed at 15.0. Exact deletion calling stops at 2,000 bp; large insertions, inversions, duplications, and translocations are out of scope.
- **Low normal depth & tumor-only mode:** On small callable regions under the unfloored Jeffreys mean (0.4.1 removed the 3e-7 floor), clean SNVs with 10 normal reads can still be labeled `GERMLINE` (16 clear `H_ghet`). Without a matched normal, dispersion defaults to 2500; tumor-only mode is not reliable in 0.4.1 (see Known issues above; use a matched normal).
- **Fallback and scope:** Building without `htslib` falls back with a warning to an SNV-only `pysam` scanner. SOLVUS is CPU-only research software and not for clinical use.

## License and citation

Licensed under Apache-2.0 (`Copyright 2026 Alexander Tarashansky, OpenEvidence`). See [CITATION.cff](CITATION.cff), [METHOD.md](METHOD.md), [CLAIM.md](CLAIM.md), [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md), and [CHANGELOG.md](CHANGELOG.md) for citation metadata, mathematical specification, verification contracts, and release history.
