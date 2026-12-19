# SOLVUS

**SOLVUS** is an open-source, zero-tuning-knob caller for joint somatic SNVs and indels (up to 250 bp), allele-specific copy number, tumor purity and ploidy, whole-genome doubling (WGD), clonal cancer cell fraction (CCF), duplex ctDNA, and single-cell CNV.

One compiled C++20 and Python engine replaces multi-tool somatic pipelines across paired tumor/normal WGS, damaged FFPE DNA, low-purity mixtures, ultra-low-VAF duplex ctDNA, and single-cell counts. It exposes no user-facing statistical cutoffs or mode switches; every fixed constant is documented in [METHOD.md](METHOD.md).

![Somatic SNV, indel, null-calibration, trap, large-indel, and ctDNA benchmarks](figures/fig1_somatic_benchmarks.png)

## Key capabilities

- **Unified 16-hypothesis locus caller:** Scores somatic variants against a shared-overdispersion null, germline het/hom, orientation damage (FFPE/8-oxoG), strand, read-end, soft-clip, quality, mismatch, multi-allelic, shared-artifact, and duplex-discordance hypotheses in one normalized Bayesian mixture.
- **Self-calibrated error rates and dispersion:** Learns interior orientation error rates, read-end and quality multipliers, TiN contamination, and joint Empirical-Bayes priors from the sample. Beta-Binomial dispersion is estimated strictly from the matched normal via right-truncated 2-component MAP (invariant to tumor LOH).
- **250 bp indels and split-read micro-realignment:** Combines CIGAR extraction (up to 250 bp), symmetric right/left soft-clip deletion/insertion resolution (15 to 250 bp), and banded semi-global affine-gap Viterbi local realignment with Tan et al. (2015) normalization.
- **Adaptive CNV segmentation, purity/ploidy, and clonal CCF:** Runs exact 2-channel PELT segmentation over 100 kb depth and folded-BAF bins when no BED is supplied, then jointly infers allele-specific copy number (with optional phased `GT`/`PS` VCFs), WGD, and exact Beta-Binomial left-truncated clonal CCF under an Extended BIC diploid null test.
- **Automatic duplex ctDNA collapsing:** Detects `MI` (or `RX`) UMI tags automatically, collapsing PCR duplicates and separating concordant duplex pairs from single-strand damage without a separate mode switch.
- **Single-cell allele-specific CNV:** Uses per-chromosome variational Student-t location EM, cross-chromosome spike-and-slab ARD, and optional phased Beta-Binomial allele balance to suppress focal lineage bursts while detecting copy-neutral LOH.
- **Deterministic and portable:** Disjoint-slice OpenMP parallelism guarantees byte-identical VCF, JSON, and segment outputs across 1 and 4 threads. Builds cleanly with GCC and Clang (`-Wall -Wextra -Werror`) and ships under Apache-2.0.

## Installation

```bash
pip install solvus
```

For native streaming speed (recommended), install `htslib` (`conda install -c bioconda htslib` or `brew install htslib`) before building from source. When `htslib` is absent, SOLVUS compiles cleanly and falls back with a warning to a simplified SNV-only `pysam` scanner.

## Quick start

```bash
# Paired tumor/normal SNV, indel (<= 250 bp), adaptive CNV, purity/ploidy, and clonal CCF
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

summary = solvus.call_somatic("tumor.bam", "GRCh38.fa", "results/", normal_bam="normal.bam", threads=8)
```

## Benchmarks

All numbers below are loaded directly from [benchmarks/numbers.json](benchmarks/numbers.json). Every timing is measured on one 32-vCPU x86_64 Linux host (CPU only, no GPU acceleration).

Incumbents ran at published defaults: GATK 4.6.2.0 Mutect2 with LearnReadOrientationModel and FilterMutectCalls, LoFreq 2.1.5 somatic (SNV-only default), VarScan 2.4.6 somatic with processSomatic high-confidence, and FACETS 0.6.2 with snp-pileup.

### Held-out v0.2.0 SEQC2 suite (independent NS center, chr21, chr19, 24h FFPE-F, 4 CPU threads)

This suite uses a third sequencing center (NS), chromosomes 21 and 19 (high-GC), a held-out 24h FFPE replicate (-F), and chr21 purity titrations.

After the first evaluation, three changes were applied (exact first-look values in [CLAIM.md](CLAIM.md)): EB EM cap 25 to 100 (5% chr21 converged; SNV F1 0.1409 to 0.1405), consistent BAF-concentration BIC gating, and adding the EBIC penalty plus one scale parameter to the diploid null test.

Those two CNV changes are exact no-ops on all real-BAM development runs and flipped two held-out null rows to diploid (NS panel null 0.187/2.033 to 0.000/2.000; full chr22 null 0.246/1.988 to 0.000/2.000), so those two CNV-null rows are post-fix rather than single-shot blind.

| Dataset (CPU, 4 threads) | SOLVUS 0.2.0 SNV | SOLVUS 0.1.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.2.0 Indel | Mutect2 Indel | SOLVUS / Mutect2 Time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| NS fresh WGS (chr21, 20 Mb) | 0.914 | 0.904 | 0.906 | 0.908 | 0.870 | 0.667 | 10.5 s / 380.4 s |
| NS fresh WGS (chr19, 15 Mb) | 0.928 | 0.925 | 0.929 | 0.851 | 0.621 | 0.667 | 14.4 s / 544.4 s |
| 24h FFPE-F (chr21, 20 Mb) | 0.903 | 0.903 | 0.861 | 0.837 | 0.917 | 0.667 | 21.1 s / 807.2 s |
| 50% DNA, 50x (chr21, 20 Mb) | 0.888 | 0.881 | 0.848 | 0.874 | 0.952 | 0.710 | 12.9 s / 452.7 s |
| 20% DNA, 50x (chr21, 20 Mb) | 0.686 | 0.569 | 0.607 | 0.583 | 0.533 | 0.364 | 11.5 s / 451.8 s |
| 10% DNA, 80x (chr21, 20 Mb) | 0.521 | 0.239 | 0.380 | 0.335 | 0.167 | 0.471 | 22.1 s / 751.6 s |
| 5% DNA, 80x (chr21, 20 Mb) | 0.140 | 0.022 | 0.084 | 0.093 | 0.000 | 0.000 | 31.2 s / 738.5 s |

### Held-out SEQC2 chr22 suite (independent IL center, 20-35 Mb, CPU, 4 threads)

| Dataset (CPU, 4 threads) | SOLVUS 0.2.0 SNV | SOLVUS 0.1.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.2.0 Indel | Mutect2 Indel | SOLVUS / Mutect2 Time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fresh WGS (chr22, 15 Mb) | 0.963 | 0.952 | 0.937 | 0.932 | 0.848 | 0.667 | 24.1 s / 731.0 s |
| 24h FFPE WGS (chr22, 15 Mb) | 0.818 | 0.806 | 0.728 | 0.582 | 0.647 | 0.417 | 21.6 s / 735.1 s |
| 10% DNA, 80x (6.9% cells) | 0.700 | 0.653 | 0.616 | 0.657 | 0.400 | 0.480 | 18.4 s / 686.3 s |
| 5% DNA, 80x (3.4% cells) | 0.420 | 0.324 | 0.400 | 0.373 | 0.118 | 0.111 | 17.6 s / 635.6 s |

On full chromosome 22 (50.8 Mb, 16 CPU threads), SOLVUS 0.2.0 reaches SNV F1 0.940 and indel F1 0.774 in 28.1 s. On full development chromosome 20 (64.4 Mb, 16 CPU threads), it reaches SNV F1 0.941 and indel F1 0.841 in 23.4 s.

### Development SEQC2, GIAB titration, traps, large indels, and 2000x duplex ctDNA

| Dataset (CPU) | CPU Threads (SOLVUS / Ref) | SOLVUS 0.2.0 SNV | SOLVUS 0.1.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.2.0 Time | Mutect2 Time |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SEQC2 fresh chr20 (10 Mb) | 4t / 4t | 0.946 | 0.915 | 0.920 | 0.931 | 5.3 s | 183.8 s |
| SEQC2 24h FFPE chr20 (15 Mb) | 4t / 4t | 0.892 | 0.889 | 0.836 | 0.800 | 16.2 s | 598.4 s |
| SEQC2 50% DNA (50x) | 4t / 4t | 0.896 | 0.848 | 0.877 | 0.846 | 10.0 s | 370.1 s |
| SEQC2 20% DNA (50x) | 4t / 4t | 0.691 | 0.529 | 0.635 | 0.608 | 9.8 s | 343.1 s |
| SEQC2 5% DNA (300x, 6 Mb) | 8t / 4t (LoFreq) | 0.792 | 0.626 | Timeout | 0.532 | 34.1 s | 467.7 s (LoFreq) |
| GIAB 20% mix (~10% VAF) | 8t / 2t | 0.778 | 0.544 | 0.759 | 0.253 | 4.5 s | 170.3 s |
| GIAB 10% mix (~5% VAF) | 8t / 2t | 0.446 | 0.178 | 0.446 | 0.051 | 4.2 s | 159.7 s |
| 2000x duplex ctDNA (0.5-5%) | 4t / 4t | 1.000 | 1.000 | 0.500 | 0.737 | 0.5 s | 15.8 s |

On the 30 planted adversarial artifact traps, SOLVUS 0.2.0 calls 0/30 traps with 0 background FPs while recovering 30/30 SNVs, 10/10 indels, and 5/5 TiN SNVs in 0.30 s (vs. Mutect2 1/30, VarScan2 6/30, LoFreq 23/30).

On the 90 to 220 bp large-indel fixture (including soft-clipped deletions), SOLVUS 0.2.0 recovers 10/10 somatic indels with 0/5 trap FPs (up from 0/10 in v0.1.0).

### Real normal-vs-normal and 24h FFPE-normal null controls

Across all 12 full real normal-vs-normal and 24h FFPE-normal pairs in [benchmarks/numbers.json](benchmarks/numbers.json) (including full chr20, full chr22, and both 22-autosome panels; 2 of 12 post-fix), SOLVUS 0.2.0 reports diploid (0.000 / 2.000). On single-segment slices where segmentation yields under 3 mappable segments, the CNV solver is skipped and diploid is returned by default.

| Null Pair (CPU, 4 threads unless noted) | SOLVUS 0.2.0 SNV/Mb | SOLVUS 0.1.0 SNV/Mb | Mutect2 SNV/Mb | LoFreq SNV/Mb | SOLVUS / Mutect2 Indel FP | Purity / Ploidy |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Dev fresh N-vs-N (chr20, 10 Mb) | 0.000 | 0.000 | 0.101 | 0.505 | 0 / 1 | 0.000 / 2.000 |
| Dev full chr20 N-vs-N (64.4 Mb, 16t) | 0.000 | 0.083 | — | — | 1 / — | 0.000 / 2.000 |
| Dev 24h FFPE-N vs fresh-N (15 Mb) | 0.135 | 0.404 | 2.424 | 2.491 | 0 / 26 | 0.000 / 2.000 |
| Dev GIAB N-vs-N (chr20, 10 Mb, 8t) | 0.000 | 0.103 | 0.000 | 0.000 | 0 / 0 | 0.000 / 2.000 |
| Held-out IL N-vs-N (chr22, 50.8 Mb, 16t) | 0.000 | 0.360 | — | — | 1 / — | 0.000 / 2.000 |
| Held-out IL 24h FFPE-N (15 Mb) | 1.191 | 1.051 | 6.658 | 4.275 | 1 / 14 | 0.000 / 2.000 |
| Held-out GIAB HG002 (chr22, 10 Mb, 8t) | 0.000 | 0.366 | — | — | 0 / — | 0.000 / 2.000 |
| Held-out NS N-vs-N (chr21, 20 Mb) | 0.000 | 0.051 | 0.558 | 1.723 | 0 / 5 | 0.000 / 2.000 |
| Held-out NS N-vs-N (chr19, 15 Mb) | 0.000 | 0.489 | 1.189 | 2.237 | 4 / 7 | 0.000 / 2.000 |
| Held-out 24h FFPE-F-N (chr21, 20 Mb) | 0.152 | 0.862 | 2.839 | 1.419 | 1 / 15 | 0.000 / 2.000 |

On the isolated 15 Mb chr22:20-35 Mb null sub-slice, SOLVUS calls 0 SNV FPs (vs. Mutect2 0.701/Mb) and 1 indel FP (vs. Mutect2 8), emitting a single-chromosome warning with purity 0.150 and ploidy 2.000 on a 200 kb polymorphic segment. On 2000x duplex ctDNA pure normal, SOLVUS calls 0 FPs (vs. LoFreq 26).

![Purity, ploidy, adaptive segmentation, WGD, single-cell CNV, and CPU scaling benchmarks](figures/fig2_cnv_wgd_sccnv_scaling.png)

### Allele-specific CNV, purity, ploidy, and adaptive segmentation (22 autosomes, 75.6 Mb)

SEQC2 physical mixtures are prepared by DNA mass (`f_DNA`); SOLVUS reports both cellularity (`rho`) and DNA fraction (`f_DNA`). Reference panel-weighted ASCAT ploidy is 3.007 (WGD true).

| Panel (CPU: SOLVUS 16t / FACETS 1t) | Split | True f_DNA | SOLVUS 0.2.0 f_DNA | FACETS f_DNA | SOLVUS 0.2.0 Ploidy | SOLVUS 0.1.0 Ploidy | FACETS Ploidy |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HCC1395 100% (30x) | Dev | 1.000 | 0.997 | 0.988 | 2.950 | 2.950 | 4.775 |
| HCC1395 50% (30x) | Dev | 0.500 | 0.500 | 0.495 | 2.767 | 2.800 | 2.854 |
| HCC1395 20% (30x) | Dev | 0.200 | 0.184 | 0.448 | 2.933 | 4.600 | 2.944 |
| HCC1395BL N-vs-N null | Dev | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 |
| HCC1395 75% (30x) | Held-out v0.1 | 0.750 | 0.757 | 0.986 | 4.200 | 2.817 | 7.614 |
| HCC1395 10% (30x) | Held-out v0.1 | 0.100 | 0.000 | 0.229 | 2.000 | 2.000 | 2.042 |
| HCC1395 5% (30x) | Held-out v0.1 | 0.050 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 |
| HCC1395 100% IL (50x) | Held-out v0.1 | 1.000 | 0.993 | 0.960 | 3.034 | 3.000 | 2.805 |
| HCC1395 100% NS (50x) | Held-out v0.2 | 1.000 | 0.993 | 0.944 | 3.033 | 3.033 | 2.591 |
| HCC1395BL NS null | Held-out v0.2 | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 |
| HCC1395 20% (50x) | Held-out v0.2 | 0.200 | 0.183 | 0.153 | 3.800 | 4.617 | 1.795 |

On the development 30x 20% mixture, SOLVUS 0.2.0 eliminates the v0.1.0 gauge-twin shift (ploidy 4.600 to 2.933, LOH F1 0.970, total CN within 1 on 98.4% of blocks).

On the sharp-breakpoint synthetic suite (400 to 600 kb focal CNAs and 2.5 Mb CN-LOH), adaptive 2-channel PELT achieves CN accuracy 1.000 (MAE 0.000, ~9 ms) at both 60% and 30% purity, versus fixed 1 Mb tiling (0.013 and 0.770), with 0 false breakpoints on the Gaussian diploid null.

On the 14 synthetic diploid-vs-WGD and clonal CCF suites (9 dev + 5 held-out), SOLVUS 0.2.0 achieves 14/14 WGD accuracy and 13/14 clone-count accuracy (0.000 ploidy MAE); phasing cuts dev purity MAE from 0.0101 to 0.0001.

On real diploid PBMC controls, SOLVUS emits 0 false CNAs on PBMC3k random, 0 on PBMC3k cross-lineage (vs. 2 for a 101-gene rolling mean), 0 on held-out PurifiedPBMC random (4,000 cells), and 0 on held-out FACS-sorted cross-lineage (35,123 cells), while recovering 4/4 spiked events including chr17 copy-neutral LOH.

### CPU thread scaling (SEQC2 chr20, 10 Mb, 50x WGS)

SOLVUS 0.2.0 scales from 17.43 s (1 thread) to 5.20 s (4 threads), 3.30 s (8 threads), and 2.73 s (16 threads) on the 32-vCPU Linux host, with byte-identical VCF, JSON, and segment outputs between 1 and 4 threads.

## Limitations

- **CNV ploidy mode selection on held-out mixtures:** On held-out 75% DNA (30x), SOLVUS 0.2.0 matches `f_DNA` (0.757) but selects a higher-ploidy mode (4.200 vs. 2.817 in v0.1.0, FACETS 7.614); on held-out 20% DNA (50x), it matches `f_DNA` (0.183) at ploidy 3.800 (vs. 4.617 in v0.1.0). At 10% and 5% DNA (30x) without phasing, it conservatively returns diploid.
- **Single-chromosome CNV slice:** All 12 full real null pairs report 0.000 / 2.000 (2 post-fix; single-segment slices skip the solver), while an isolated 15 Mb chr22 null slice reports purity 0.150 (ploidy 2.000) with a single-chromosome warning; use multi-chromosome input for ploidy.
- **Indel sensitivity and cap:** Repeat-bin SNV dispersion and indel dispersion remain fixed, and indels longer than 250 bp are not called. Indel F1 trails Mutect2 on high-GC chr19 (0.621 vs. 0.667) and chr21 10% DNA (0.167 vs. 0.471).
- **Clone-count merging:** On the held-out 3-clone WGD synthetic case, SOLVUS merges 3 clones to 2 (13/14 overall).
- **Tumor-only and fallback scope:** Without a matched normal, dispersion defaults to 2500 and conservative germline priors suppress clonal somatic variants near 0.50 or 1.00 VAF. Building without `htslib` falls back with a warning to an SNV-only `pysam` scanner. SOLVUS is CPU-only research software and not for clinical use.

## License and citation

Licensed under Apache-2.0 (`Copyright 2026 Alexander Tarashansky, OpenEvidence`). See [CITATION.cff](CITATION.cff), [METHOD.md](METHOD.md), and [CLAIM.md](CLAIM.md) for citation metadata, mathematical specification, and verification contracts.
