# CARINA — Zero-Tuning Haplotype-Resolved De Novo Genome Assembler

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/carina/blob/main/paper/CARINA.pdf)

**v1.1.0** · One unified, strand-symmetric command assembles PacBio HiFi, Oxford Nanopore, Illumina paired-end, or unlabeled mixed hybrids from 4-Mb bacteria to 3.1-Gb diploid human genomes — no technology flags, genome-size guesses, or manual ploidy switches.

https://github.com/user-attachments/assets/3f6a5c64-9938-45e0-8625-1082d69787e5

![CARINA v1.1.0 benchmarks comparing v1.1.0 against v1.0.0 and incumbents across 14 paired HiFi, ONT, hybrid, eukaryotic, and human datasets plus full 3.1-Gb human HG002 diploid WGS and 5-class null controls.](figures/fig_v110_benchmarks.png)

**CARINA** (**C**overage-**A**daptive **R**egime-**I**nvariant **N**on-parametric **A**ssembler) is a C++20/OpenMP haplotype-resolved *de novo* assembler with zero tuning knobs. It infers read accuracy, coverage, repeat copy number, and diploid phasing directly from raw sequences, with optional parental Trio, Hi-C, and ultra-long scaffolding inputs.

## Why CARINA

- **One unified engine across every long-read and hybrid technology:** PacBio HiFi, R10.4.1 ONT, noisy ONT, and unlabeled short+long hybrids all run through one disk-backed copy-number-flow engine with zero mode switches or error-rate cliffs.
- **True 0-flip 50% per-read reverse-complement invariance:** Strand-symmetric canonical error correction and graph resolution yield bit-exact identical assemblies under random 50% per-read reverse-complement across all 8 tested real HiFi, ONT, hybrid, and Trio controls.
- **Low memory on large eukaryotes and noisy ONT:** Uses 1.8x to 18x less RAM than incumbents on the five HiFi eukaryotic benchmarks and 1.64x to 2.65x less RAM than v1.0.0 on noisy ONT; on full 3.1-Gb human HG002 diploid WGS, v1.1.0's 16-shard disk-spilled overlap and copy-flow stages peak at 56.20 GiB and 64.41 GiB RAM (1.85x below hifiasm 0.25.0).
- **100% deterministic with five verified null classes:** Zero random number generators in the assembly path; zero false contigs across random-DNA scales and exact invariance across read shuffle, 100% and 50% reverse-complement, thread counts, and role swaps.

## Installation

```bash
pip install carina-asm
```

CARINA compiles its native C++20/OpenMP binary during installation (supporting OpenMP on Linux and OpenMP-free builds on macOS Apple Clang).

## Quick Start

```bash
# Single long-read or unlabeled mixed hybrid FASTQ/FASTA (HiFi, ONT, or hybrid — auto-detected)
carina assemble --reads reads.fastq.gz --out assembly.fasta --threads 16

# Diploid primary and phased haplotypes (HiFi only, or add Hi-C / Trio / ultra-long reads)
carina assemble --reads hifi.fq.gz --out all.fa --primary pri.fa --hap1 h1.fa --hap2 h2.fa --threads 32

# Trio-binned human diploid assembly from independent parental yak databases
carina assemble --reads hifi.fq.gz --hap1-yak pat.yak --hap2-yak mat.yak --out all.fa --primary pri.fa --hap1 h1.fa --hap2 h2.fa --threads 32

# Hi-C phased diploid assembly with optional ultra-long reads
carina assemble --reads hifi.fq.gz --h1 hic_R1.fq.gz --h2 hic_R2.fq.gz --out all.fa --primary pri.fa --hap1 h1.fa --hap2 h2.fa --threads 32

# Paired-end Illumina short reads
carina assemble --reads R1.fastq.gz --reads2 R2.fastq.gz --out assembly.fasta --threads 16
```

*Output note:* `--out` writes all assembled diploid contigs (both haplotypes); pass `--primary`, `--hap1`, and `--hap2` to also emit collapsed primary and phased haplotype FASTAs.

## Benchmarks

### 1. Paired Same-Hardware Benchmarks: CARINA v1.0.0 vs v1.1.0 (30-vCPU x86_64 CPU)

Every v1.0.0-vs-v1.1.0 row below ran paired side-by-side on identical 30-vCPU x86_64 hardware with hard memory caps. Primary N50 and read-based yak QV are reported on `--primary` (haploid/microbial ONT baselines on v1.0.0 ran through v1.0.0's legacy path without `--primary`). External incumbent figures cited in the notes come from reference runs on separate hardware and are not same-machine paired timings.

| Dataset | v1.0.0 Primary N50 | v1.1.0 Primary N50 | v1.0.0 Contigs | v1.1.0 Contigs | v1.0.0 QV (adj) | v1.1.0 QV (adj) | v1.0.0 Wall (s) | v1.1.0 Wall (s) | v1.0.0 RAM (GiB) | v1.1.0 RAM (GiB) | 50%-RC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| *C. elegans* HiFi | 5.01 Mb | 10.41 Mb | 43 | 44 | 58.29 | 59.55 | 305 | 331 | 6.74 | 7.15 | Exact |
| *A. thaliana* HiFi | 22.14 Mb | 22.17 Mb | 135 | 85 | 38.07 | 58.21 | 505 | 525 | 5.57 | 5.40 | — |
| *D. melanogaster* F1 HiFi | 23.22 Mb | 20.62 Mb | 584 | 346 | 32.81 | 55.83 | 895 | 1070 | 7.50 | 8.76 | — |
| *S. pombe* 20x HiFi | 4.78 Mb | 4.73 Mb | 14 | 19 | 63.52 | 76.42 | 15.5 | 12.3 | 0.74 | 0.93 | Exact |
| *S. pombe* 30x HiFi | 4.73 Mb | 4.73 Mb | 13 | 21 | 62.64 | 78.56 | 23.4 | 20.0 | 1.04 | 1.40 | Exact |
| *L. monocytogenes* ONT | 1.30 Mb | 2.94 Mb | 11 | 1 | 45.26 | Inf | 385 | 290 | 10.19 | 6.23 | — |
| *E. coli* 25922 ONT | 1.70 Mb | 5.13 Mb | 153 | 6 | 30.46 | 64.96 | 494 | 187 | 15.16 | 5.72 | Exact |
| *S. cerevisiae* ONT | 653 kb | 801 kb | 269 | 26 | 33.86 | 53.79 | 584 | 200 | 13.96 | 6.92 | — |
| *V. cholerae* 675x ONT | 43.2 kb | 3.08 Mb | 1314 | 4 | 30.87 | 47.75 | 932 | 1412 | 20.04 | 10.49 | — |
| *V. cholerae* 675x Hybrid† | — | 3.08 Mb | — | 4 | — | 47.90 | — | 1163 | — | 10.53 | Exact |
| *C. difficile* 28% GC HiFi | 4.22 Mb | 4.23 Mb | 1 | 2 | Inf | Inf | 28.7 | 27.9 | 1.72 | 1.65 | — |
| *K. pneumoniae* HiFi | 5.40 Mb | 5.40 Mb | 3 | 3 | Inf | Inf | 39.6 | 38.7 | 2.26 | 1.39 | — |
| *P. aeruginosa* 67% GC HiFi | 6.71 Mb | 6.71 Mb | 13 | 5 | Inf | Inf | 26.0 | 23.3 | 1.32 | 1.21 | Exact |
| Human HG00733 MHC (5 Mb) | 4.95 Mb | 4.98 Mb | 1 | 1 | 57.70 | 49.50 | 13.6 | 11.5 | 0.61 | 0.75 | Exact |

†Multi-file unlabeled `--reads` hybrid input is new in v1.1.0 (v1.0.0 assembled this dataset only via separate legacy hybrid flags: 1,673 contigs, 35.3 kb N50, QV 31.35, 24.6 GiB RAM, 2,335 s). On *D. melanogaster* F1 HiFi, all-contig diploid N50 rises from 11.48 to 12.64 Mb (exceeding hifiasm's 9.48 Mb) while absent 31-mers drop 26.3x (520,157 to 19,764). On *V. cholerae* 675x ONT, v1.1.0 achieves 3.08 Mb primary N50 (71.2x over v1.0.0 and above Flye's 3.06 Mb) and +16.9 adjusted QV over v1.0.0, while Flye retains higher whole-file QV (54.0 vs 47.75). On *S. cerevisiae* ONT, v1.1.0 reaches 801 kb N50 (tying hifiasm/Flye (802 kb)) and QV 53.79 (exceeding hifiasm `--ont`'s 50.31 and +19.9 QV over v1.0.0). On *L. monocytogenes* ONT, *E. coli* 25922 ONT, *S. pombe* 20x/30x HiFi, and all three HiFi bacteria, v1.1.0 produces zero absent 31-mers (raw QV Inf). On human HG00733 MHC, absent 31-mers drop 52x (261 to 5, raw QV 74.90 vs 57.70; adjusted QV 49.50 reflects only 5 k-mers against a single-region yak background).

### 2. Human Diploid Benchmarks (HG002 chr20 Real-Parent Trio, chr20 Hi-C, and Full 3.1-Gb WGS)

All Trio rows below use independent real HG003/HG004 adult parental yak databases as input and are scored against independent HG002 truth markers.

| Dataset | Mode / Version | Primary N50 | Haplotype N50 / NGA50 (H1 / H2) | Switch (%) | Hamming (%) | Base Quality (QV) | Wall | Peak RAM |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| HG002 chr20 (30c) | v1.0.0 Real-Parent Trio | 38.54 Mb | 24.06 / 37.16 Mb | 0.134 / 0.134 | 0.094 / 0.074 | 58.05 | 376.8 s | 3.52 GiB |
| HG002 chr20 (30c) | **v1.1.0 Real-Parent Trio** | 36.53 Mb | 23.26 / 35.15 Mb | **0.125 / 0.129** | **0.079** / 0.075 | **66.87** | **243.3 s** | 3.60 GiB |
| HG002 chr20 (30c) | v1.0.0 Real Hi-C | 38.54 Mb | 35.15 / 24.66 Mb | 0.222 / 0.218 | 0.206 / 0.224 | — | 165.7 s | 2.93 GiB |
| HG002 chr20 (30c) | **v1.1.0 Real Hi-C** | **64.86 Mb** | **64.06** / 14.00 Mb | **0.141** / 0.276 | 0.451 / 2.033 | — | 201.3 s | 3.00 GiB |
| HG002 3.1-Gb WGS | hifiasm 0.25.0 Trio (32c) | — | 59.86 / 68.06 Mb (NGA50) | 0.222 | 0.201 | 58.15 (T2T) | 5.18 h | 118.99 GiB |
| HG002 3.1-Gb WGS | CARINA v1.0.0 Trio (32c) | — | 53.19 / 59.29 Mb (NGA50) | 0.059 | 0.226 | 60.16 (T2T) | 3.77 h | 84.13 GiB |
| HG002 3.1-Gb WGS | CARINA v1.1 pre-final Trio (64c)‡ | 90.95 Mb | 59.34 / 60.73 Mb (NGA50) | **0.062** | **0.175** | **60.31 (T2T)** | 2.39 h (64c) | 90.13 GiB |

On paired real-parent HG002 chr20 Trio (30 CPUs), CARINA v1.1.0 runs 1.55x faster than v1.0.0 (243.3 vs 376.8 s), lifts diploid QV by +8.83 (58.05 to 66.87; primary QV 58.37 to 66.21), improves both switch rates (0.125% / 0.129% vs 0.134% / 0.134%) and haplotype 1 Hamming error (0.079% vs 0.094%), increases all-contig N50 (24.06 to 25.85 Mb), and passes 4/4 bit-exact 50% per-read reverse-complement invariance. On chr20 Real Arima Hi-C, one haplotype 1 contig spans 97% of the chromosome (64.06 Mb of 66.07 Mb, 1.82x v1.0.0's 35.15 Mb) at 0.141% switch and 0.451% Hamming error, with a 4/4 bit-exact shuffled-mate null.

‡Full 3.1-Gb HG002 Trio WGS quality, contiguity, and wall time (2.39 h at 64 threads, not thread-matched to 32-thread baselines, 90.13 GiB RAM) were measured on the pre-final v1.1 development candidate (prior to the final local-convergence EC, assembly-graph, polishing, and 16-shard `OvlSpill` updates) on identical Revio HiFi child reads and real HG003/HG004 adult parents scored with the same collinear-block `asm5` evaluator against T2T-HG002v1.1: 18 total structural flags (7 high-confidence MQ >= 30) versus 78 (25 MQ >= 30) for hifiasm 0.25.0 (4.33x fewer), 99.46% / 99.12% reference coverage (vs 99.36% / 99.09%), and 96,443 read-absent 31-mers (Q62.85 vs hifiasm's 100,074 / Q62.67). Separately, running the final v1.1.0 `OvlSpill` binary on the same 3.1-Gb HG002 Trio dataset reduced peak RAM through overlap discovery to 56.20 GiB and through CopyFlow+SG to 64.41 GiB (before container preemption during final polishing). On HiFi-only 3.1-Gb WGS without parents, the v1.1.0 error-correction core reached 73.3 Mb primary N50 (74.8 Mb break-invariant NG50), 47.2 / 58.9 Mb single-haplotype NGA50, 99.993% T2T completeness, and T2T QV 57.2 in 2.9 h on 60 CPUs.

## How CARINA Works

1. **Sequence-only self-calibration:** CARINA estimates homopolymer-compressed error rates, read-length classes, and locus coverage directly from raw sequences without trusting FASTQ Phred headers.
2. **Strand-symmetric local-convergence error correction:** Reads are canonicalized and corrected using a likelihood two-rate mixture split over informative sites, run-length-aware alignment tie-breaking, and local convergence (`n_changed^2 > n_voters`) with no fixed round cap.
3. **Copy-number flow, phasing, and context-aware polishing:** Disk-sharded overlap discovery feeds a convex-kink minimum-cost copy-number flow model, optional Trio/Hi-C/ultra-long junction phasing, context-specific error modeling, and read-confirmed contig-end trimming.

## Null Controls and Determinism

- **Depth skew null:** 30x chromosome + 300x plasmid recovers both exact circular replicons with zero spurious contigs.
- **Read-order shuffle, 100% RC, and 50% RC invariance:** Bit-exact identical assemblies under read-order permutation, global 100% reverse-complement, and independent per-read 50% reverse-complement across all 8 tested real HiFi, ONT, hybrid, and Trio controls.
- **Deterministic core:** Zero random number generators in the assembly path; 1-thread, 4-thread, and 16-thread runs produce bit-exact identical SHA-256 outputs.
- **Role-swap invariance:** Bit-exact identical assemblies under parental Trio database swap (`hap1 <-> hap2` exact swap), Hi-C mate swap, and Illumina R1/R2 mate swap.
- **Structureless nulls:** Pure random DNA at 100 kb, 500 kb, and 2 Mb emits 0 contigs, and real HG002 chr20 shuffled-mate Hi-C produces 4/4 bit-exact identical output files to HiFi-only (pre-unzip `hic_pairs = 0`, post-polish `z = 1.46`, `pass = 0`, 0 flips).

## Known Limitations

- **RAM footprint on smaller bacterial and yeast sets:** While CARINA v1.1.0 uses 1.8x to 18x less RAM than incumbents on the five HiFi eukaryotic benchmarks (and 1.64x to 2.65x less RAM than v1.0.0 on noisy ONT), its disk-backed index still uses more peak RAM than the lightest incumbent on five bacterial and yeast sets (*V. cholerae* ONT, *S. cerevisiae* ONT, *C. difficile*, *K. pneumoniae*, and *P. aeruginosa*). Note that incumbent RAM values were measured in separate runs rather than on the same 30-vCPU machines.
- **HG002 chr20 Hi-C haplotype 2 and Trio primary N50:** On chr20 Hi-C, one haplotype 1 contig spans 97% of the chromosome (64.06 Mb of 66.07 Mb, 0.451% Hamming), while haplotype 2 fragments across the pericentromeric repeat (14.00 Mb N50, 2.03% Hamming vs 0.22% in v1.0.0). On real-parent chr20 Trio, v1.1.0 runs 1.55x faster with +8.83 QV and lower switch/H1 Hamming error, while primary/H1/H2 N50 moves slightly from 38.54 / 24.06 / 37.16 Mb to 36.53 / 23.26 / 35.15 Mb (all-contig N50 rises 24.06 to 25.85 Mb).
- **HG002 WGS haplotype 2 NGA50 vs hifiasm and *V. cholerae* ONT QV vs Flye:** On 3.1-Gb HG002 WGS, hifiasm holds longer maternal NGA50 (68.06 vs 60.73 Mb); on 675x *V. cholerae* ONT, Flye retains higher whole-file QV (54.0 vs 47.75) while CARINA leads on N50 (3.08 vs 3.06 Mb).
- **Multiple low-copy replicons beside a single high-depth chromosome:** When low-depth contigs (below `sqrt(flow_depth)`) outnumber high-depth contigs, the post-flow low-depth partition (`string_graph.hpp:3066-3068`) can discard low-copy circular plasmids (e.g., two or more 7x plasmids alongside a single 100x chromosome).
- **Unaligned BAM inputs:** Passing FASTQ/FASTA directly is recommended for large multi-Gb genomes.

## Citation & License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See `CITATION.cff` and `C3_CONSTANT_AUDIT.md` for citation metadata and the complete constant inventory.
