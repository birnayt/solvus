# SOLVUS

**SOLVUS** is an open-source, zero-tuning-knob caller for joint somatic SNVs and indels, allele-specific copy number, tumor purity and ploidy, whole-genome doubling (WGD), clonal cancer cell fraction (CCF), duplex ctDNA, and single-cell CNV.

One compiled C++20 and Python engine replaces multi-tool somatic pipelines across paired tumor/normal WGS, damaged FFPE DNA, ultra-low-VAF duplex ctDNA, and single-cell counts. It exposes no user-facing statistical cutoffs or mode switches; every fixed hyperparameter is documented in [METHOD.md](METHOD.md).

![Somatic SNV, indel, null-calibration, trap, and ctDNA benchmarks](figures/fig1_somatic_benchmarks.png)

## Key capabilities

- **Unified 16-hypothesis locus caller:** Scores somatic variants against sequencing error, germline het/hom, orientation damage (FFPE and 8-oxoG), strand bias, read-end, soft-clip, mapping/base quality, mismatch excess, multi-allelic noise, shared artifacts, and duplex discordance in one normalized Bayesian mixture.
- **Sample-learned error rates:** Learns orientation-resolved substitution error rates, continuous orientation-damage priors, continuous Tumor-in-Normal (TiN) contamination, and a smooth Empirical-Bayes Beta VAF prior directly from the input BAMs, paired with fixed conservative Beta-Binomial overdispersion.
- **Local indel micro-realignment:** Runs banded semi-global affine-gap Phred-weighted Viterbi realignment with survivorship-safe count reconciliation on promising indels up to 80 bp.
- **Joint purity, ploidy, WGD, and clonal CCF:** Combines GC-corrected Student-t log2 depth ratio, smooth bias-corrected Beta-Binomial BAF (supporting optional phased VCFs with `GT` and `PS` tags), WGD and additive-normal gauge-reduced twin search, and overdispersed left-truncated Kiefer-Wolfowitz clonal CCF with a single profile-LRT diploid null test.
- **Automatic duplex ctDNA collapsing:** Detects `MI` (or `RX`) UMI tags automatically, collapsing PCR duplicates and separating concordant duplex molecules from single-strand damage without a separate mode switch.
- **Single-cell allele-specific CNV:** Uses per-chromosome variational Student-t location EM, cross-chromosome spike-and-slab ARD, and optional phased Beta-Binomial allele balance to suppress focal lineage bursts while detecting copy-neutral LOH.
- **Deterministic and portable:** Disjoint-slice OpenMP parallelism guarantees byte-identical VCF and JSON outputs across 1 and 4 threads. Builds cleanly with GCC and Clang (`-Wall -Wextra -Werror`) and ships under Apache-2.0.

## Installation

```bash
pip install solvus
```

For native streaming speed (recommended), install `htslib` (`conda install -c bioconda htslib` or `brew install htslib`) before building from source. When `htslib` is absent, SOLVUS compiles cleanly and falls back with a warning to a simplified SNV-only `pysam` scanner.

## Quick start

```bash
# Paired tumor/normal SNV, indel, CNV, purity/ploidy, and clonal CCF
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

### Held-out blind SEQC2 HCC1395/BL (independent site, chr22:20-35 Mb, 4 CPU threads)

Chromosome 22 from the independent Illumina sequencing center and held-out purity titrations were kept sealed during model development, and re-evaluated unchanged after audit bug-fix rounds (no fix was tuned on the held-out set).

| Dataset (CPU, 4 threads) | SOLVUS SNV F1 | Mutect2 SNV F1 | LoFreq SNV F1 | SOLVUS Indel F1 | Mutect2 Indel F1 | SOLVUS Time | Mutect2 Time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fresh WGS (chr22, 15 Mb) | 0.952 | 0.937 | 0.932 | 0.839 | 0.667 | 22.0 s | 731.0 s |
| 24h FFPE WGS (chr22, 15 Mb) | 0.806 | 0.728 | 0.582 | 0.727 | 0.417 | 17.4 s | 735.1 s |
| 10% DNA mass, 80x (6.9% cells) | 0.653 | 0.616 | 0.657 | 0.400 | 0.480 | 15.1 s | 686.3 s |
| 5% DNA mass, 80x (3.4% cells) | 0.324 | 0.400 | 0.373 | 0.118 | 0.111 | 14.7 s | 635.6 s |

On full held-out chromosome 22 (50.8 Mb, 16 CPU threads), SOLVUS reaches SNV F1 0.931 and indel F1 0.877 in 24.9 s. On full development chromosome 20 (64.4 Mb, 16 CPU threads), it reaches SNV F1 0.916 and indel F1 0.837 in 22.0 s.

### Development SEQC2, GIAB titration, traps, and 2000x duplex ctDNA

GIAB HG002/HG003 mixtures are evaluated at about 28x depth where nearly all truth SNVs are heterozygous (expected VAF 10%, 5%, and 2.5%). On the 300x 5% DNA-mass titration, Mutect2 timed out after 1200 s on 2 CPU threads.

| Dataset | Hardware (SOLVUS / Ref) | SOLVUS SNV F1 | Mutect2 SNV F1 | LoFreq SNV F1 | VarScan2 SNV F1 | SOLVUS Time | Mutect2 Time |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SEQC2 fresh chr20 (10 Mb) | CPU 4t / 4t | 0.915 | 0.920 | 0.931 | 0.810 | 4.9 s | 183.8 s |
| SEQC2 24h FFPE chr20 (15 Mb) | CPU 4t / 4t | 0.889 | 0.836 | 0.800 | 0.872 | 13.0 s | 598.4 s |
| SEQC2 50% DNA mass (50x) | CPU 4t / 4t | 0.848 | 0.877 | 0.846 | 0.514 | 8.7 s | 370.1 s |
| SEQC2 20% DNA mass (50x) | CPU 4t / 4t | 0.529 | 0.635 | 0.608 | 0.023 | 8.4 s | 343.1 s |
| SEQC2 5% DNA mass (300x, 6 Mb) | CPU 8t / 4t (LoFreq) | 0.626 | Timeout | 0.532 | — | 34.1 s | 467.7 s (LoFreq) |
| GIAB 20% mix (~10% VAF) | CPU 8t / 2t | 0.544 | 0.759 | 0.253 | 0.101 | 4.0 s | 170.3 s |
| 2000x duplex ctDNA (0.5-5%) | CPU 4t / 4t | 1.000 | 0.500 | 0.737 | — | 0.5 s | 15.8 s |

On the 30 planted adversarial artifact traps (8-oxoG, FFPE deamination, strand-only, read-end, low-MAPQ, low-BQ, germline, multi-allelic, UMI PCR jackpot, high-mismatch, and soft-clip-adjacent), SOLVUS calls 0/30 traps with 0 background FPs while recovering 30/30 SNVs, 10/10 indels, and 5/5 TiN SNVs in 0.35 s.

By comparison, Mutect2 calls 1/30 traps, LoFreq 23/30, and VarScan2 6/30.

### Real normal-vs-normal and FFPE-normal null controls

Across all nine real normal-vs-normal and FFPE-normal-vs-fresh-normal pairs (including full chr20, full chr22, and the 22-autosome panel), SOLVUS returns exact diploid calls (purity 0.000, ploidy 2.000, WGD false).

| Null Pair (CPU, 4 threads unless noted) | SOLVUS SNV/Mb | Mutect2 SNV/Mb | LoFreq SNV/Mb | SOLVUS Indel FP | Mutect2 Indel FP | SOLVUS Purity / Ploidy |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Dev fresh N-vs-N (chr20, 10 Mb) | 0.000 | 0.101 | 0.505 | 0 | 1 | 0.000 / 2.000 |
| Dev 24h FFPE-N vs fresh-N (15 Mb) | 0.404 | 2.424 | 2.491 | 0 | 26 | 0.000 / 2.000 |
| Blind fresh N-vs-N (chr22, 15 Mb) | 0.491 | 0.701 | 0.771 | 1 | 8 | 0.000 / 2.000 |
| Blind 24h FFPE-N vs fresh-N (15 Mb) | 1.051 | 6.658 | 4.275 | 0 | 14 | 0.000 / 2.000 |
| Blind GIAB HG002 N-vs-N (chr22, 10 Mb, 8t) | 0.366 | — | — | 0 | — | 0.000 / 2.000 |
| 2000x duplex ctDNA pure normal (4t) | 0 FP | 0 FP | 26 FP | 0 | 0 | — |

![Purity, ploidy, WGD, single-cell CNV, and CPU scaling benchmarks](figures/fig2_cnv_wgd_sccnv_scaling.png)

### Allele-specific CNV, purity, ploidy, and WGD (22 autosomes, 75.6 Mb)

SEQC2 physical mixtures are prepared by DNA mass (`f_DNA`); SOLVUS reports both cellularity (`rho`) and DNA fraction (`f_DNA`). Reference panel-weighted ASCAT ploidy is 3.007 (WGD true).

| Panel (SOLVUS CPU 16t / FACETS CPU 1t) | Split | True f_DNA | SOLVUS f_DNA | FACETS f_DNA | SOLVUS Ploidy | FACETS Ploidy | SOLVUS LOH F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HCC1395 100% (30x) | Dev | 1.000 | 0.997 | 0.988 | 2.950 | 4.775 | 0.970 |
| HCC1395 75% (30x) | Blind | 0.750 | 0.750 | 0.986 | 2.817 | 7.614 | 0.970 |
| HCC1395 50% (30x) | Dev | 0.500 | 0.493 | 0.495 | 2.800 | 2.854 | 0.985 |
| HCC1395 20% (30x) | Dev | 0.200 | 0.330 | 0.448 | 4.600 | 2.944 | 0.000 |
| HCC1395 10% (30x) | Blind | 0.100 | 0.000 | 0.229 | 2.000 | 2.042 | 0.000 |
| HCC1395 5% (30x) | Blind | 0.050 | 0.000 | 0.000 | 2.000 | 2.000 | 0.000 |
| HCC1395 100% IL site (50x) | Blind | 1.000 | 0.993 | 0.960 | 3.000 | 2.805 | 0.970 |
| HCC1395BL N-vs-N null | Dev | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | — |

On the 14 synthetic diploid-vs-WGD and clonal CCF suites (9 development + 5 held-out blind, including exact doubled twins), SOLVUS achieves 100% WGD accuracy (14/14) and 100% clone-count accuracy (14/14) with 0.000 ploidy MAE. Supplying phased haplotypes reduces development purity MAE from 0.0094 to 0.0001.

### Single-cell allele-specific CNV

On real diploid PBMC controls, SOLVUS emits 0 false CNAs on PBMC3k random splits, 0 on PBMC3k cross-lineage splits (T cells vs. B cells and monocytes, where a 101-gene rolling-mean baseline hallucinates chr1 and chr6), and 0 on a held-out FACS-sorted cross-lineage null (22,426 CD4 T cells vs. 12,697 B cells and CD14 monocytes).

On semi-synthetic PBMC3k with spiked gains, losses, and chr17 copy-neutral LOH, SOLVUS recovers 4/4 events (F1 1.000, diploid-cell FPR 0.000, aneuploid-cell TPR 1.000).

### CPU thread scaling (SEQC2 chr20, 10 Mb, 50x WGS)

SOLVUS scales from 16.60 s (1 thread) to 4.80 s (4 threads), 3.00 s (8 threads), and 2.57 s (16 threads) on the 32-vCPU Linux host, with byte-identical VCF and JSON outputs between 1 and 4 threads.

## Limitations

- **Low-purity and high-noise unphased CNV:** Ploidy/purity mode choice becomes sensitive to masking thresholds and LRR noise below 50% tumor DNA (or purity at most 0.30). At 20% DNA mass (30x) without phasing, SOLVUS shifts to the +1 gauge twin (ploidy 4.600); at 10% and 5% DNA mass it conservatively returns diploid.
- **Low-purity SNV sensitivity at 50x:** At 20% DNA mass (50x), Mutect2 achieves higher SNV F1 (0.635 vs. 0.529) at roughly 40x longer wall-clock time on 4 CPU threads.
- **Fixed CNV tiling:** `call_somatic` uses fixed 1 Mb tiles (or supplied BED intervals) rather than breakpoint segmentation.
- **Fixed dispersion and indel cap:** SNV and indel Beta-Binomial dispersion concentrations are fixed rather than fitted from data, and indels longer than 80 bp are not called.
- **Tumor-only high-purity recall:** Without a matched normal, conservative germline priors suppress clonal somatic variants near 0.50 or 1.00 VAF; paired tumor/normal input is recommended.
- **No-htslib fallback and scope:** Building without `htslib` falls back to an SNV-only `pysam` scanner with a warning. Large structural rearrangements are out of scope; SOLVUS is research software and not for clinical use.

## License and citation

Licensed under Apache-2.0 (`Copyright 2026 Alexander Tarashansky, OpenEvidence`). See [CITATION.cff](CITATION.cff), [METHOD.md](METHOD.md), and [CLAIM.md](CLAIM.md) for citation metadata, full mathematical specification, and verification contracts.
