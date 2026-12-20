# SOLVUS

**SOLVUS** is an open-source, zero-tuning-knob caller for joint somatic SNVs, indels, and structural deletions (up to 2,000 bp), allele-specific copy number, tumor purity and ploidy, whole-genome doubling (WGD), clonal cancer cell fraction (CCF), duplex ctDNA, and single-cell CNV.

One compiled C++20/Python engine covers paired tumor/normal WGS, FFPE DNA, low-purity mixtures, duplex ctDNA, and single-cell counts. It exposes no user-facing statistical cutoffs or mode switches; key constants and sensitivity sweeps are documented in [METHOD.md](METHOD.md) and [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md).

![Somatic SNV, indel, null-calibration, trap, large-indel, and ctDNA benchmarks](figures/fig1_somatic_benchmarks.png)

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

## Benchmarks (v0.3.1)

All reported numbers come directly from [benchmarks/numbers.json](benchmarks/numbers.json), measured on a 32-vCPU x86_64 Linux host (CPU-only; no GPU used) against GATK Mutect2 4.6.2 (with `LearnReadOrientationModel` and `FilterMutectCalls`), LoFreq 2.1.5, and FACETS 0.6.2.

Because the SEQC2 v1.2.1 high-confidence indel truth VCF has a maximum length of 50 bp, indel F1 is shown for calls up to 50 bp, with unfiltered F1 (which includes real replicated deletions longer than 50 bp) in parentheses whenever the two differ.

The EA/LL held-out suite (independent EA and LL sequencing centers on chr18 and chr17, 6h FFPE replicate A, and 50x/80x mixtures) was evaluated strictly single-shot on locked source 5218224f189c with zero post-look algorithmic changes; see [CLAIM.md](CLAIM.md) for the subsequent PR #2 safety-guard merge and continuous `snv_conc` update (all 6 v0.3.0 held-out panels unchanged).

### Single-shot held-out EA/LL-center SEQC2 suite (matched 4 CPU threads)

| Dataset | SOLVUS 0.3.1 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.3.1 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| EA fresh WGS (chr18, 20 Mb) | 0.958 | 0.970 | 0.960 | 0.961 | 0.966 (0.933) | 0.875 | 24.2 s / 578.7 s (23.9x) |
| LL fresh WGS (chr18, 20 Mb) | 0.936 | 0.933 | 0.929 | 0.895 | 0.897 (0.867) | 0.757 | 17.1 s / 414.5 s (24.2x) |
| EA fresh WGS (chr17, 15 Mb) | 0.950 | 0.945 | 0.939 | 0.935 | 0.667 | 0.667 | 20.7 s / 445.6 s (21.6x) |
| 6h FFPE WGS (chr18, 20 Mb) | 0.846 | 0.865 | 0.823 | 0.726 | 0.846 (0.815) | 0.533 | 26.9 s / 821.2 s (30.5x) |
| 20% DNA, 80x (chr18, 20 Mb) | 0.843 | 0.836 | 0.793 | 0.793 | 0.636 | 0.667 | 25.3 s / 691.5 s (27.3x) |
| 10% DNA, 80x (chr18, 20 Mb) | 0.646 | 0.618 | 0.529 | 0.560 | 0.400 | 0.444 | 25.9 s / 652.9 s (25.2x) |
| 5% DNA, 80x (chr18, 20 Mb) | 0.346 | 0.280 | 0.239 | 0.220 | 0.333 | 0.300 | 25.8 s / 626.5 s (24.3x) |

Across the 7 single-shot v0.3.0 slices, SOLVUS 0.3.1 beats both Mutect2 and LoFreq on 6 of 7 SNV sets (and runs 21.6x to 30.5x faster than Mutect2; enclosed as 21-31x in Fig. 1E) while beating or tying Mutect2 on 5 of 7 indel sets up to 50 bp.

### Held-out NS-center SEQC2 suite (chr21/chr19/FFPE-F, matched 4 CPU threads)

| Dataset | SOLVUS 0.3.1 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.3.1 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| NS fresh WGS (chr21, 20 Mb) | 0.914 | 0.914 | 0.906 | 0.908 | 0.952 (0.909) | 0.667 | 15.6 s / 380.4 s (24.4x) |
| NS fresh WGS (chr19, 15 Mb) | 0.942 | 0.928 | 0.929 | 0.851 | 0.692 | 0.667 | 22.2 s / 544.4 s (24.5x) |
| 24h FFPE-F WGS (chr21, 20 Mb) | 0.900 | 0.903 | 0.861 | 0.837 | 1.000 (0.957) | 0.667 | 28.5 s / 807.2 s (28.3x) |
| 50% DNA, 50x (chr21, 20 Mb) | 0.899 | 0.888 | 0.848 | 0.874 | 0.952 (0.909) | 0.710 | 18.6 s / 452.7 s (24.4x) |
| 20% DNA, 50x (chr21, 20 Mb) | 0.688 | 0.686 | 0.607 | 0.583 | 0.533 (0.500) | 0.364 | 17.5 s / 451.8 s (25.8x) |
| 10% DNA, 80x (chr21, 20 Mb) | 0.538 | 0.521 | 0.380 | 0.335 | 0.308 | 0.471 | 29.0 s / 751.6 s (25.9x) |
| 5% DNA, 80x (chr21, 20 Mb) | 0.148 | 0.140 | 0.084 | 0.093 | 0.000 | 0.000 | 30.7 s / 738.5 s (24.0x) |

### Held-out IL-center chr22 suite (15 Mb)

| Dataset | SOLVUS 0.3.1 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.3.1 Indel <=50 (all) | Mutect2 Indel |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| IL fresh WGS (chr22, 15 Mb) | 0.967 | 0.963 | 0.937 | 0.932 | 0.867 (0.812) | 0.667 |
| 24h FFPE IL WGS (chr22, 15 Mb) | 0.811 | 0.818 | 0.728 | 0.582 | 0.741 (0.690) | 0.417 |
| 10% DNA, 80x (chr22, 15 Mb) | 0.696 | 0.700 | 0.616 | 0.657 | 0.545 (0.500) | 0.480 |
| 5% DNA, 80x (chr22, 15 Mb) | 0.447 | 0.420 | 0.400 | 0.373 | 0.118 (0.077) | 0.111 |

On full held-out chr22 (50.8 Mb, 16 threads), SOLVUS 0.3.1 reaches SNV F1 0.948 (up from 0.940) and indel F1 0.815 up to 50 bp (0.733 unfiltered) in 37.5 s. On full dev chr20 (64.4 Mb, 16 threads), it reaches SNV F1 0.944 and indel F1 0.889 up to 50 bp (0.847 unfiltered) in 26.5 s.

### Development SEQC2 and GIAB HG002/HG003 mixtures

| Dataset | SOLVUS 0.3.1 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | SOLVUS 0.3.1 Indel <=50 | SOLVUS 0.2.0 Indel | Mutect2 Indel |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dev fresh WGS (chr20, 10 Mb) | 0.946 | 0.946 | 0.920 | 0.933 | 0.875 | 0.700 |
| Dev 24h FFPE (chr20, 15 Mb) | 0.887 | 0.892 | 0.836 | 0.786 | 0.800 | 0.571 |
| Dev 50% DNA, 50x (chr20) | 0.893 | 0.896 | 0.877 | 0.769 | 0.741 | 0.710 |
| Dev 20% DNA, 50x (chr20) | 0.690 | 0.691 | 0.635 | 0.600 | 0.571 | 0.519 |
| Dev 5% DNA, 300x (chr20) | 0.816 | 0.792 | timeout | 0.667 | 0.400 | — |
| Dev GIAB 20% (~10% VAF, 28x) | 0.790 | 0.778 | 0.759 | 0.427 | 0.169 | 0.281 |
| Dev GIAB 10% (~5% VAF, 28x) | 0.470 | 0.446 | 0.446 | 0.139 | 0.047 | 0.092 |
| Dev GIAB 5% (~2.5% VAF, 28x) | 0.149 | 0.104 | 0.128 | 0.039 | 0.009 | 0.017 |

On planted traps (30 traps plus 45 true variants), SOLVUS 0.3.1 scores 0/30 trap FPs, 0 background FPs, 30/30 SNVs, 10/10 indels, and 5/5 TiN sites. On 2000x duplex ctDNA (0.5% to 5% VAF), it scores 48/48 (F1 1.000, 0 single-strand trap FPs, 0 null FPs vs. LoFreq 26).

On synthetic 90 to 220 bp indels (including soft-clipped breakpoints), SOLVUS recovers 10/10 with 0/5 trap FPs. On synthetic 350 to 1,400 bp deletions (split-read `SA` plus discordant pairs), it recovers 5/5 with 0/3 trap FPs (vs. 0/5 in v0.2.0).

Across real HCC1395 libraries, SOLVUS also recovers six replicated deletions longer than 50 bp absent from the 50 bp SEQC2 truth VCF, including chr21:25094920 (-984 bp, 4 chr21 libraries), chr20:15190923 (-898 bp, 4 chr20 libraries), chr22:34952138 (-118 bp, 3 chr22 libraries / 4 runs), and chr18:23306305 (-84 bp, 3 chr18 libraries).

### Real normal-vs-normal and FFPE-normal null controls

All 17 real null pairs tested in both orientations (34 runs plus 4 explicit-region full-chromosome runs = 38/38) return exact diploid purity 0.000, ploidy 2.000, and no WGD in v0.3.1, and synthetic diploid BAF-jitter nulls drop from 72/160 FP (61 WGD) in v0.3.0 to 0/160 (0 WGD).

This fixes all five false tumor/WGD calls seen in v0.3.0 (where `H0` fixed `sigma_p = 0`), including reversed chr22 15 Mb (0.010 / 2.839, WGD), reversed chr22 full (0.014 / 4.101, WGD), and whole-BAM chr20 (`region=None`). Reversed PBMC3k splits also return 0/0 false CNAs; full rows are in [benchmarks/numbers.json](benchmarks/numbers.json).

| Null pair | 0.3.1 SNV/Mb | 0.2.0 SNV/Mb | Mutect2 SNV/Mb | LoFreq SNV/Mb | Indel FP (0.3.1 / 0.2 / M2) | 0.3.1 Purity / Ploidy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| EA vs LL N-vs-N (chr18, 20 Mb, v0.3) | 0.000 | 0.000 | 0.993 | 0.567 | 0 / 15 / 14 | 0.000 / 2.000 |
| EA vs LL N-vs-N (chr17, 15 Mb, v0.3) | 0.000 | 0.000 | 1.479 | 1.218 | 1 / 24 / 14 | 0.000 / 2.000 |
| 6h FFPE-A-N vs EA-N (chr18, 20 Mb, v0.3) | 2.340 | 0.000 | 4.537 | 2.978 | 0 / 2 / 28 | 0.000 / 2.000 |
| NS N-vs-N (chr21, 20 Mb, v0.2) | 0.000 | 0.000 | 0.558 | 1.723 | 0 / 0 / 5 | 0.000 / 2.000 |
| NS N-vs-N (chr19, 15 Mb, v0.2) | 0.000 | 0.000 | 1.189 | 2.237 | 0 / 4 / 7 | 0.000 / 2.000 |
| 24h FFPE-F-N (chr21, 20 Mb, v0.2) | 0.101 | 0.152 | 2.839 | 1.419 | 0 / 1 / 15 | 0.000 / 2.000 |
| IL N-vs-N full (chr22, 50.8 Mb, v0.1) | 0.000 | 0.000 | — | — | 0 / 1 / — | 0.000 / 2.000 |
| IL N-vs-N slice (chr22, 15 Mb, v0.1) | 0.000 | 0.000 | 0.701 | 0.771 | 0 / 1 / 8 | 0.000 / 2.000 |
| 24h FFPE-IL-N (chr22, 15 Mb, v0.1) | 3.224 | 1.191 | 6.658 | 4.275 | 0 / 1 / 14 | 0.000 / 2.000 |
| GIAB HG002 N-vs-N (chr22, 10 Mb, v0.1) | 0.000 | 0.000 | — | — | 0 / 0 / — | 0.000 / 2.000 |
| Dev fresh N-vs-N full (chr20, 64.4 Mb) | 0.000 | 0.000 | — | — | 0 / 1 / — | 0.000 / 2.000 |
| Dev fresh N-vs-N (chr20, 10 Mb) | 0.000 | 0.000 | 0.101 | 0.505 | 0 / 0 / 1 | 0.000 / 2.000 |
| Dev 24h FFPE-N (chr20, 15 Mb) | 0.067 | 0.135 | 2.424 | 2.491 | 0 / 0 / 26 | 0.000 / 2.000 |
| Dev GIAB N-vs-N (chr20, 10 Mb) | 0.000 | 0.000 | 0.000 | 0.000 | 0 / 0 / 0 | 0.000 / 2.000 |

All 10 fresh normal-vs-normal pairs report 0.000 SNV/Mb, and fresh-null indel FPs drop from 15 and 24 in v0.2.0 to 0 and 1 on the cross-center chr18 and chr17 nulls (and 4 to 0 on chr19). On all 4 FFPE nulls, SOLVUS emits 0 indel FPs (vs. 14 to 28 for Mutect2) and remains 1.9x to 36x below Mutect2 on SNVs.

On the two cross-chemistry FFPE nulls using fresh-normal pairs, SNV FPs increased relative to v0.2.0 (chr22 24h FFPE-IL: 1.191 to 3.224/Mb; chr18 6h FFPE-A: 0.000 to 2.340/Mb), while staying below both Mutect2 (6.658 and 4.537/Mb) and LoFreq (4.275 and 2.978/Mb); chr20 and chr21 24h FFPE nulls stay at 0.067 and 0.101/Mb.

![Purity, ploidy, adaptive segmentation, WGD, single-cell CNV, and CPU scaling benchmarks](figures/fig2_cnv_wgd_sccnv_scaling.png)

### Allele-specific CNV, purity, ploidy, and adaptive segmentation (22 autosomes, 75.6 Mb)

SEQC2 physical mixtures are prepared by DNA mass (`f_DNA`); SOLVUS reports both cellularity (`rho`) and DNA fraction (`f_DNA`). Reference ASCAT continuous total copy-number mean is 3.007 across all 62 scored blocks and 2.826 across the 53 blocks with heterozygous SNPs (integer state means 3.016 and 2.849).

| Panel (SOLVUS 16t / FACETS 1t) | Split | True f_DNA | 0.3.1 f_DNA | FACETS f_DNA | 0.3.1 Ploidy | 0.2.0 Ploidy | FACETS Ploidy |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HCC1395 100% EA (50x) | Held-out v0.3 | 1.000 | 0.997 | 0.841 | 2.962 | 3.250 | 2.979 |
| HCC1395 100% LL (40x) | Held-out v0.3 | 1.000 | 0.997 | 0.962 | 2.943 | 2.983 | 5.681 |
| HCC1395 75% (50x) | Held-out v0.3 | 0.750 | 0.748 | 0.986 | 2.815 | 2.950 | 7.512 |
| HCC1395 10% (50x) | Held-out v0.3 | 0.100 | 0.000 | 0.313 | 2.000 | 2.000 | 2.126 |
| HCC1395 5% (50x) | Held-out v0.3 | 0.050 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 |
| HCC1395BL EA vs LL null | Held-out v0.3 | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 |
| HCC1395 100% NS (50x) | Held-out v0.2 | 1.000 | 0.996 | 0.944 | 3.792 | 3.033 | 2.591 |
| HCC1395 20% (50x) | Held-out v0.2 | 0.200 | 0.187 | 0.153 | 2.593 | 3.800 | 1.795 |
| HCC1395BL NS null | Held-out v0.2 | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 |
| HCC1395 100% IL (50x) | Held-out v0.1 | 1.000 | 0.997 | 0.960 | 3.259 | 3.034 | 2.805 |
| HCC1395 75% (30x) | Held-out v0.1 | 0.750 | 0.744 | 0.986 | 2.815 | 4.200 | 7.614 |
| HCC1395 10% (30x) | Held-out v0.1 | 0.100 | 0.000 | 0.229 | 2.000 | 2.000 | 2.042 |
| HCC1395 5% (30x) | Held-out v0.1 | 0.050 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 |
| HCC1395 100% (30x) | Dev | 1.000 | 0.997 | 0.988 | 2.925 | 2.950 | 4.775 |
| HCC1395 50% (30x) | Dev | 0.500 | 0.484 | 0.495 | 2.667 | 2.767 | 2.854 |
| HCC1395 20% (30x) | Dev | 0.200 | 0.182 | 0.448 | 2.500 | 2.933 | 2.944 |
| HCC1395BL N-vs-N null | Dev | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 |

SOLVUS 0.3.1 eliminates both v0.2.0 high-ploidy flips (75% 30x: 4.200 to 2.815; 20% 50x: 3.800 to 2.593) and keeps all three panel nulls at exact 0.000 / 2.000. Once `H0` profiles `sigma_p` symmetrically, the unphased 10% 50x mixture conservatively abstains (`0.000 / 2.000`, `dll_null` 6.07 vs. 9.97; v0.3.0 reported 0.080 / 2.963 due to `H0` `sigma_p = 0`).

On the 14 synthetic diploid-vs-WGD and clonal CCF suites (9 dev + 5 held-out), SOLVUS 0.3.1 achieves 14/14 WGD and 14/14 clone-count accuracy (0.000 ploidy MAE; purity MAE 0.0021 phased / 0.0119 unphased on dev, 0.0014 phased and unphased on held-out). On 126 adversarial synthetic nulls, it calls 0/126 false tumors.

On the sharp-breakpoint synthetic suite, adaptive 2-channel PELT achieves CN accuracy 1.000 in 8 to 9 ms at both 60% and 30% purity (vs. 0.013 and 0.770 for fixed 1 Mb tiling), with 0 false breakpoints on the Gaussian diploid null.

### Single-cell CNV, depth-confounding nulls, and invariance

On real diploid PBMC controls, SOLVUS emits 0 false CNAs on PBMC3k random, 0 on PBMC3k cross-lineage (vs. 2 for a 101-gene rolling mean), 0 on held-out PurifiedPBMC random (4,000 cells), and 0 on held-out FACS-sorted cross-lineage (35,123 cells), while recovering 4/4 spiked events including chr17 CN-LOH.

On mandatory depth-confounding PBMC3k nulls, SOLVUS emits 0 false CNAs across 3/3 Poisson depth-preserving redraws (cell total times gene share), 0 on a 3x query-vs-reference Poisson depth shift, 0 on a 0.5x to 3.5x linear depth ramp, and 0 on top-depth vs. bottom-depth real PBMC3k halves.

Shuffle invariance holds exactly for single-cell CNV (rows and columns), BED ordering (`regions_bed`, 208/208 records), and ploidy inference up to 64 informative segments / 65,536 SNPs (`~2.3e-5` purity drift, 0 CN changes at 80 segments). On the same normal BAM, `kappa_sub` stays within 1.27x across 4 chr20 regions (1.46x across 6; upper bound 25,000, down from 73x in v0.2.0).

### CPU thread scaling (SEQC2 chr20, 10 Mb, 50x WGS)

On paired warm-cache runs on the 32-vCPU Linux host, SOLVUS 0.3.1 scales from 32.82 s (1 thread) to 10.76 s (4 threads), 6.97 s (8 threads), and 4.85 s (16 threads), with byte-identical VCF, JSON, and segment outputs across 1 and 4 threads on both traps and the 22-autosome 20% panel.

## Limitations

- **Cross-chemistry FFPE null SNVs:** On the two cross-chemistry FFPE-normal vs. fresh-normal pairs noted above, SNV FPs are higher than in v0.2.0 (3.224 and 2.340/Mb) when the fresh normal carries a much higher estimated `kappa_sub` than the damaged tumor, though still below Mutect2 and LoFreq.
- **CNV ploidy edge cases:** On the held-out 100% NS panel (v0.2 split), SOLVUS 0.3.1 matches `f_DNA` (0.996) but selects ploidy 3.792 (vs. 3.033 in v0.2.0). At 10% and 5% DNA (30x and 50x) without phasing, it conservatively abstains to diploid (pass `--phased-vcf` for sub-15% calling).
- **Runtime vs. v0.2.0:** Budgeted BAF concentration fitting (up to 64 segments / 65,536 SNPs), reflected-Gaussian BAF convolution, 16-chunk IRLS dispersion, and 2,000 bp `SA` scanning raise 1-thread chr20 10 Mb wall time from 17.49 s (v0.2.0) to 32.82 s (still 21.6x to 30.5x faster than Mutect2 at 4 threads).
- **Repeat-bin dispersion variability & SV scope:** Unlike `kappa_sub`, the 10 newly fitted repeat-bin dispersions are pooled (not chunk-IRLS) and vary across disjoint 10 Mb windows of the same normal (2.2x to 334x). `rep_snv_kappa[3]` stays fixed at 15.0. Exact deletion calling stops at 2,000 bp; large insertions, inversions, duplications, and translocations are out of scope.
- **Low normal depth & tumor-only mode:** On small callable regions where `pi_som` approaches its 3e-7 floor, clean somatic SNVs with only 10 normal reads can be labeled `GERMLINE` (16 clear `H_ghet`). Without a matched normal, dispersion defaults to 2500 and clonal variants near 0.50 or 1.00 VAF are suppressed.
- **Fallback and scope:** Building without `htslib` falls back with a warning to an SNV-only `pysam` scanner. SOLVUS is CPU-only research software and not for clinical use.

## License and citation

Licensed under Apache-2.0 (`Copyright 2026 Alexander Tarashansky, OpenEvidence`). See [CITATION.cff](CITATION.cff), [METHOD.md](METHOD.md), [CLAIM.md](CLAIM.md), [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md), and [CHANGELOG.md](CHANGELOG.md) for citation metadata, mathematical specification, verification contracts, and release history.
