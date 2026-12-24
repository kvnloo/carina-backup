# CARINA — Zero-Tuning Haplotype-Resolved De Novo Genome Assembler

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/carina/blob/main/paper/CARINA.pdf)

**v0.8.0** · One command assembles PacBio HiFi, Oxford Nanopore, Illumina paired-end, or an unlabeled mix of all three — no technology flags, genome size, or ploidy switch.

https://github.com/user-attachments/assets/3f6a5c64-9938-45e0-8625-1082d69787e5

**CARINA** (**C**overage-**A**daptive **R**egime-**I**nvariant **N**on-parametric **A**ssembler) is a C++20/OpenMP haplotype-resolved *de novo* assembler with zero tuning knobs. It learns read regimes, error profiles, and local ploidy from the reads themselves, and can phase haplotypes from parental reads.

## Known issues (0.7.0)

- **Benchmark provenance — full chr20, chr1, and 3.1-Gb WGS trio rows use target-derived oracle k-mers:** For both CARINA and hifiasm 0.25.0, those `.yak` tables were built from 6× copies of the target T2T-HG002v1.1 haplotype FASTAs, not independent HG003/HG004 parental reads (matched oracle phasing, not independent trio binning).
- **Scope of unaffected rows & limitations:** Because those tables come from the target haplotypes, they lack parental sequencing error, dropout, and untransmitted alleles, and supply exact target 31-mers in repeats and centromeres. The 5-Mb `chr20:10–15 Mb` trio rows used real HG003/HG004 parental-read `.yak` tables, and all HiFi-only runs are unaffected. Independent HG003/HG004 trio benchmarks are being prepared.
- **Default in-memory mode crashes on mid-size HiFi sets — use `--external-mem`:** On a 4.98-Gb *Arabidopsis thaliana* HiFi set (`ERR17608907`, 32 threads), default mode segfaults (`SIGSEGV`, signal −11, exit 2) at 1,820.4 s and 106.6 GiB RSS. With `--external-mem` (HiFi only), it completes in 435.2 s at 15.02 GiB RSS (N50 4.90 Mb, QV 38.1). Use `--external-mem` beyond small HiFi genomes.

## What's new in v0.8.0

- **Large ONT gains at matched 8 threads:** on *E. coli* CFT073 ONT, contigs drop from 49 to 38, NGA50 jumps 75% to 1.37 Mb, mismatches drop 42%, indels drop 40%, and adjusted yak QV climbs +2.1 to 35.6. On *L. monocytogenes* ONT, contigs drop 6.1× (67 to 11), adjusted yak QV climbs +12.0 to 48.3, mismatches and indels drop 78% and 69%, runtime drops 2.0×, and RAM drops 2.2× to 10.2 GiB.
- **2.6–3.0× lower RAM and faster runtime on ultra-deep 675× datasets:** on *V. cholerae* 675× ONT (matched 16 threads), runtime drops 2.65× (3,993 s to 1,505 s) and peak RAM drops 3.02× (65.0 to 21.5 GiB). On *V. cholerae* 675× hybrid, v0.7.0 timed out past 5,000 s at 16 threads, whereas v0.8.0 finishes in 2,154 s at 27.2 GiB RAM (vs 71.5 GiB at 32t for v0.7.0) with 35% fewer contigs and 2.2× fewer misassemblies.
- **Bit-exact FASTA/FASTQ, shuffle, and reverse-complement invariance:** read-regime estimation now derives error rates strictly from background-debiased solid 21-mer survival rather than FASTQ Phred scores, yielding bit-exact identical assemblies across FASTQ, FASTA, Q30, shuffled reads, and reverse-complemented inputs.
- **Honest ONT tradeoffs:** on *E. coli* ATCC 25922 ONT (8t), N50 rises 62%, mismatches drop 20%, indels drop 47%, and RAM drops 3.3 GiB, while contigs (139 to 153), duplication (1.392 to 1.644), and misassemblies (23 to 35) rise. On *S. cerevisiae* ONT (8t), N50 rises 6.5%, NGA50 rises 21%, and runtime drops 1.28×, while duplication (1.250 to 1.386) and misassemblies (268 to 274) rise.
- **Honest ultra-deep *V. cholerae* NGA50 tradeoff:** on 675× *V. cholerae* ONT and hybrid, alignment-broken NGA50 against the distant N16961 strain reference drops (1.01 Mb to 550 kb ONT; 352 kb to 216 kb hybrid) while runtime drops 2.3–2.65× and RAM drops 2.6–3.0×.

| Dataset (matched threads) | Version | Time (s) | RAM (GiB) | Contigs | N50 | NGA50 | Dup | Misasm | MM / 100kb | Indel / 100kb | yak QV_adj |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *E. coli* CFT073 ONT (8t) | **v0.8.0** | **413** | **6.3** | **38** | 5.23 Mb | **1.37 Mb** | **1.096** | **21** | **34.1** | **49.6** | **35.6** |
|  | v0.7.0 | 444 | 7.0 | 49 | 5.24 Mb | 780 kb | 1.135 | 29 | 58.3 | 82.3 | 33.5 |
| *L. monocytogenes* ONT (8t) | **v0.8.0** | **1,264** | **10.2** | **11** | 1.30 Mb | 1.61 Mb | **1.109** | **4** | **1.29** | **2.42** | **48.3** |
|  | v0.7.0 | 2,542 | 22.6 | 67 | 1.30 Mb | 1.61 Mb | 1.151 | 5 | 5.99 | 7.85 | 36.2 |
| *K. pneumoniae* HiFi (8t) | **v0.8.0** | 986 | **15.4** | **15** | 5.41 Mb | 120 kb | 1.027 | 83 | 676.4 | **18.9** | **55.3** |
|  | v0.7.0 | **947** | 16.1 | 17 | 5.41 Mb | 120 kb | 1.027 | 83 | 676.6 | 19.1 | 45.8 |
| *E. coli* ATCC 25922 ONT (8t) | **v0.8.0** | **2,059** | **17.5** | 153 | **1.70 Mb** | **1.03 Mb** | 1.644 | 35 | **23.6** | **23.5** | **27.9** |
|  | v0.7.0 | 2,173 | 20.9 | **139** | 1.05 Mb | 827 kb | **1.392** | **23** | 29.5 | 44.8 | 26.2 |
| *S. cerevisiae* ONT (8t) | **v0.8.0** | **1,988** | **16.1** | 269 | **653 kb** | **245 kb** | 1.386 | 274 | **501.7** | **107.6** | **32.5** |
|  | v0.7.0 | 2,542 | 17.1 | **266** | 613 kb | 202 kb | **1.250** | **268** | 502.9 | 109.4 | 32.4 |
| *V. cholerae* 675× ONT (16t) | **v0.8.0** | **1,505** | **21.5** | **1,314** | **43.2 kb** | 550 kb | **2.060** | **117** | 584.9 | **61.7** | — |
|  | v0.7.0 | 3,993 | 65.0 | 1,438 | 41.3 kb | **1.01 Mb** | 2.247 | 129 | **578.2** | 83.4 | — |
| *V. cholerae* 675× Hybrid (16t) | **v0.8.0** | **2,154** | **27.2** | **1,673** | **35.3 kb** | 216 kb | **1.813** | **111** | **606.9** | **73.1** | 31.4 |
|  | v0.7.0 (32t quality; 16t >5,000 s) | >5,000 | 71.5 | 2,582 | 34.5 kb | **352 kb** | 2.220 | 246 | 620.8 | 114.6 | — |
| *V. cholerae* Illumina (8t) | **v0.8.0** | 129 | **13.1** | 522 | 178.0 kb | 178 kb | 1.001 | 13 | 565.7 | 15.4 | 30.6 |
|  | v0.7.0 | **122** | 13.2 | 522 | 178.0 kb | 178 kb | 1.001 | 13 | 565.7 | 15.4 | 30.6 |

## What's new in v0.7.0

- **2.6–2.7× longer 3.1-Gb human WGS contigs (`--external-mem`):** on HG002 Trio HiFi (truth-derived haplotype k-mer oracle, matched for hifiasm; 109.1 Gb, 32-thread x86_64 CPU; see Known issues), N50 rises from 5.90 / 6.37 Mb to 16.05 / 16.52 Mb (alignment-broken NGA50 against T2T HG002v1.1: 16.60 / 16.52 Mb, up from 6.51 / 6.56 Mb; max contig 58.52 / 79.65 Mb).
- **Higher accuracy, fewer misjoins, and lower phasing error:** WGS yak QV_adj jumps +7.4 / +6.6 to 58.34 / 57.39 overall (60.63 / 61.59 on contigs ≥ 1 Mb), switch error falls to 0.195% / 0.141%, Hamming error falls to 0.114% / 0.082%, and structural splits ≥ 50 kb drop to 0 / 0 (2 / 4 at ≥ 10 kb, vs 32 / 33 for hifiasm 0.25.0).
- **Faster and lighter at full WGS scale:** finishes in 4.74 h (53 min faster than v0.6.1; 1.82× faster than hifiasm 0.25.0 at 8.62 h) and 103.7 GB peak RAM (14.3 GB less than hifiasm 0.25.0), with zero tuning knobs added; the 9 non-short-read in-memory headers are unchanged, while `carina_short_multik.hpp` derives its paired-end gap-closure ceiling from the empirical insert-size upper bound and refuses cyclic tandem bridges.
- **Chromosome-scale and 5-Mb gains:** 5-Mb chr20:10–15 Mb Trio resolves into 2 end-to-end contigs (1 per haplotype, 5.05 / 5.05 Mb) in 49.2 s; full chr20 Trio (oracle) reaches 22.83 / 26.52 Mb NGA50 (exceeding hifiasm 0.25.0 on Hap2 at 25.21 Mb) in 4.06 min; chr1 (oracle-phased) reaches 40.50 / 11.75 Mb NGA50 (QV_adj 67.47 / 57.60).

Full release history: [CHANGELOG.md](CHANGELOG.md) · Verification & constant-sensitivity summary: [CLAIM.md](CLAIM.md).

## Install

```bash
pip install carina-asm
```

Prebuilt wheels (Linux `manylinux_2_28` x86_64, macOS arm64/x86_64) bundle the compiled `carina_core` binary, so no compiler is needed. Source installs build it with `g++` or `clang++` (C++20) and `zlib`.

## Quick start

```bash
# Long reads: HiFi, ONT, or an unlabeled mixture
carina assemble --reads reads.fastq.gz --out assembly.fasta --gfa assembly.gfa --threads 16

# Paired-end Illumina
carina assemble -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz --out assembly.fasta --threads 16

# Trio-phased diploid assembly (FASTQ, FASTA, or uBAM/BAM)
carina assemble --reads proband.ubam --maternal mother.fq.gz --paternal father.fq.gz \
    --out assembly.fasta --out-hap1 hap1_pat.fasta --out-hap2 hap2_mat.fasta --threads 16

# External-memory human-scale WGS assembly (with optional parental .yak databases)
carina assemble --reads hg002_hifi.fastq.gz --hap1-yak pat.yak --hap2-yak mat.yak \
    --out all.fasta --primary pri.fasta --hap1 hap1.fasta --hap2 hap2.fasta --external-mem --threads 32
```

```python
import carina

res = carina.assemble("reads.fastq.gz", "assembly.fasta", out_gfa="assembly.gfa", threads=16)
print(res.n_contigs, res.n50, res.n_circular, res.regimes_detected)
```

## How it works

1. **Read regimes.** A Gaussian mixture over read length and background-debiased solid 21-mer survival, chosen by BIC, separates unlabeled technologies without platform tags or FASTQ quality scores.
2. **Short reads.** A Poisson-tail null sets the k-mer floor; reads are corrected by local relative coverage, then a multi-k de Bruijn graph is simplified and gap-closed with read pairs.
3. **Long-read correction.** Two rounds of windowed POA with a per-regime Beta-Binomial error model, strand-concordance tests, and scale-free removal of corrupted outlier reads.
4. **Ploidy and phasing.** MDL flags chimeras, Bethe-Hessian eigenvalues give local ploidy (1–6), and Potts belief propagation phases reads on a bidirected string graph that is unzipped and polished.
5. **Trio phasing.** Parent-unique 31-mers label proband reads, and three damped message-passing rounds spread that phase across read overlaps.
6. **External-memory WGS.** Large HiFi corpora (selected explicitly with `--external-mem`, `--hap1-yak`/`--hap2-yak`, or a comma-separated multi-file `--reads` list; concatenate multi-file ONT runs for the default in-memory engine) stream through 64-shard 2-bit stores with LCHIL SNP lifting, coalescent LLR voting, cavity Ising BP, and insertion-complete polishing.

An optional CUDA eigensolver lives in `carina.gpu_bethe`.

## Benchmarks

Historical baseline tables below reflect v0.5.1–v0.7.0 runs and predate the v0.8.0 ONT and hybrid improvements summarized above. Synthetic tests ran at 16t x86_64 CPU; real, blind, and WGS runs used 32t x86_64 CPU (16t for 5-Mb) against hifiasm v0.25.0-r726, Flye v2.9.7-b1802, SPAdes v4.3.0, and MEGAHIT v1.2.9 (`benchmarks/`).

### Synthetic stress suite (14 tests, 16t x86_64 CPU)

![CARINA Unified Adversarial Stress Suite](figures/fig1_unified_adversarial.png)

| Test | Challenge | Time (s) | Contigs | GF | NGA50 (bp) | Dup | Misasm | QV | Switch | Circular |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `T1_hifi` | Haploid circular + 8 kb/4 kb repeats (HiFi) | 9.7 | 2 | 1.000 | 426,000 | 1.00 | **0** | 60.0 | 0.0000 | 2/2 |
| `T1_ont` | Haploid circular + repeats (4% ONT) | 19.6 | 2 | 1.000 | 426,000 | 1.00 | **0** | 56.6 | 0.0000 | 2/2 |
| `T1_illumina` | Haploid circular + repeats (150 bp PE) | 2.6 | 9 | 0.971 | 70,226 | 1.00 | **0** | 60.0 | 0.0000 | 0/2 |
| `T2_lowcov_ont_dip` | Low-cov diploid (8×/hap, 4.5% ONT) | 4.1 | 2 | 0.979 | 244,437 | 1.00 | **0** | 31.6 | 0.0015 | — |
| `T3_highhet_short_dip` | High-het 3% diploid (150 bp PE) | 1.9 | 15 | 0.999 | 51,738 | 1.00 | **0** | 60.0 | 0.0001 | — |
| `T4_tetraploid_hifi` | Tetraploid ABCD/AAAB/AABB (HiFi) | 14.6 | 6 | 0.691 | 95,224 | 1.24 | **0** | 48.4 | 0.0017 | — |
| `T4_tetraploid_ont` | Tetraploid ABCD/AAAB/AABB (ONT) | 29.7 | 5 | 0.730 | 97,768 | 1.00 | **0** | 37.1 | 0.0003 | — |
| `T5_unlabeled_3way` | Unlabeled Illumina + HiFi + ONT mix | 18.2 | 4 | 0.990 | 246,584 | 1.00 | **0** | 45.6 | 0.0020 | — |
| `T6_uneven_plasmid` | Uneven 20×/300×/500× chr + plasmid + org | 12.4 | 3 | 1.000 | 350,000 | 1.00 | **0** | 60.0 | 0.0000 | 3/3 |
| `T7_segdup_trisomy` | 20 kb 99.6% segdup + trisomy (HiFi) | 10.9 | 3 | 0.992 | 288,434 | 1.00 | **0** | 48.9 | 0.0000 | — |
| `T8_chimera_unlinked` | 1% chimeras + 30 kb unlinked repeat (HiFi) | 6.5 | 5 | 0.978 | 100,799 | 1.06 | **0** | 49.0 | 0.0000 | — |
| `T9_strand_sv` | 14% 1-strand motif + 20 kb inv + 10 kb ins | 9.1 | 6 | 0.991 | 133,104 | 1.07 | **0** | 45.0 | 0.0000 | — |

- **Pure random noise:** 0 bytes (0 contigs) in 0.34 s.
- **Order invariance:** shuffled read order, random reverse-complementing, and 4 vs 16 threads give bit-exact identical output.
- **Tetraploid completeness:** mean hap-mer completeness 98.4% (min 96.0%) on HiFi and 98.2% (min 96.7%, dup 1.00) on ONT.
- **Short-read depth × error sweep:** the genome is recovered completely in all 50 cells of a 100×–20,000× by 0.1%–2.0% error grid (one exact contig in 49/50).

### Real public genomes (32t x86_64 CPU)

![CARINA Real & Blind Genomes](figures/fig2_real_and_blind.png)

| Dataset | Assembler | Time (s) | RAM (GiB) | Contigs | Total (Mb) | N50 | GF | NGA50 | Misasm | Ref QV | yak QV |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *E. coli* HiFi (ERR10905741) | **CARINA** | 148.9 | 10.1 | 7 | 5.00 | 4.70 Mb | — | — | — | — | 57.4 |
|  | hifiasm | 63.9 | 16.7 | 3 | 4.95 | 4.70 Mb | — | — | — | — | ∞ |
|  | Flye | 174.3 | 1.7 | 3 | 4.92 | 4.70 Mb | — | — | — | — | 55.1 |
| *E. coli* ONT R10.4 (ERR8958471) | **CARINA** | 159.1 | 7.5 | 49 | 5.98 | 5.24 Mb | 0.999 | 1.11 Mb | 16 | 31.2 | — |
|  | Flye | 131.5 | 5.8 | 2 | 5.24 | 5.24 Mb | 1.000 | 2.73 Mb | 1 | 39.3 | — |
|  | hifiasm `--ont` | 61.9 | 16.7 | 4 | 5.39 | 5.29 Mb | 1.000 | 2.79 Mb | 2 | 38.5 | — |
| *S. cerevisiae* diploid HiFi (SRR13577847) | **CARINA** | 245.5 | 10.3 | 191 | 27.56 | 433.2 kb | — | — | — | — | 49.0 |
|  | hifiasm (dip) | 73.7 | 16.8 | 116 | 27.75 | 468.9 kb | — | — | — | — | 57.4 |
|  | Flye | 260.5 | 4.9 | 452 | 20.72 | 76.1 kb | — | — | — | — | 39.8 |
| *S. cerevisiae* PE (SRR4074258) | **CARINA** | 68.4 | 9.1 | 841 | 11.60 | 46.8 kb | 0.918 | 43.0 kb | 7 | 27.3 | 38.2 |
|  | SPAdes | 217.4 | 20.9 | 1,906 | 11.67 | 72.4 kb | 0.931 | 65.6 kb | 9 | 27.3 | 38.0 |
|  | MEGAHIT | 37.7 | 0.5 | 949 | 11.60 | 35.7 kb | 0.928 | 32.5 kb | 32 | 27.4 | 38.0 |
| *B. subtilis* ONT (SRR23725186) | **CARINA** | 147.9 | 6.0 | 11 | 4.24 | 3.24 Mb | 0.968 | 3.21 Mb | 1 | 26.4 | — |
|  | Flye | 113.5 | 1.8 | 2 | 4.14 | 4.14 Mb | 0.968 | 2.16 Mb | 1 | 29.1 | — |
|  | hifiasm `--ont` | 30.4 | 16.7 | 56 | 2.27 | 46.1 kb | 0.499 | 0.5 kb | 0 | 23.7 | — |
| *B. subtilis* PE (SRR27176209) | **CARINA** | 34.9 | 5.6 | 97 | 4.06 | 122.2 kb | 0.894 | 45.0 kb | 30 | 19.3 | 35.6 |
|  | MEGAHIT | 28.8 | 0.3 | 258 | 4.13 | 146.7 kb | 0.875 | 45.9 kb | 32 | 19.1 | 44.3 |

### Sealed blind holdouts (32t x86_64 CPU)

Three public isolates were downloaded from ENA only after the engine was frozen, then evaluated once with no code changes.

| Isolate | Assembler | Time (s) | RAM (GiB) | Contigs | Total (Mb) | N50 | GF | NGA50 | Misasm | Ref QV | yak QV |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *S. aureus* Illumina PE (DRR250750) | **CARINA** | 29.3 | 6.5 | 90 | 2.85 | 209.7 kb | 0.801 | 8.5 kb | 46 | 17.2 | 61.2 |
|  | SPAdes | 180.0 | 21.1 | 61 | 2.84 | 225.6 kb | 0.800 | 8.5 kb | 43 | 17.2 | 66.5 |
|  | MEGAHIT | 36.5 | 0.3 | 2,453 | 3.59 | 62.0 kb | 0.802 | 8.4 kb | 36 | 15.7 | 35.8 |
| *S. aureus* ONT (DRR546397) | **CARINA** | 116.9 | 5.6 | 7 | 2.96 | 2.90 Mb | 0.766 | 19.8 kb | 38 | 19.6 | — |
|  | Flye | 233.2 | 1.8 | 2 | 2.97 | 2.90 Mb | 0.766 | 20.3 kb | 37 | 19.4 | — |
|  | hifiasm `--ont` | 32.2 | 16.6 | 2 | 2.96 | 2.90 Mb | 0.758 | 19.2 kb | 38 | 19.4 | — |
| *E. coli* HiFi (ERR13744133) | **CARINA** | 114.3 | 8.5 | 7 | 5.37 | 2.86 Mb | — | — | — | — | 62.8 |
|  | hifiasm | 38.8 | 16.7 | 3 | 5.32 | 5.04 Mb | — | — | — | — | ∞ |
|  | Flye | 124.6 | 1.0 | 3 | 5.30 | 5.04 Mb | — | — | — | — | ∞ |

### In-memory trio phasing (GIAB Ashkenazim, 32t x86_64 CPU)

HG002 proband with HG003 (father) and HG004 (mother), scored by `yak trioeval` against the same k = 31 parental databases. Region: chr20:10–15 Mb.

| Mode | Hap1 contigs (Mb) | Hap1 switch | Hap1 Hamming | Hap2 contigs (Mb) | Hap2 switch | Hap2 Hamming |
|---|---|---:|---:|---|---:|---:|
| CARINA, proband only | 1 (5.06 Mb) | 1.64% | 26.10% | 1 (5.05 Mb) | 2.24% | 28.77% |
| CARINA, mother only (experimental) | 2 (6.02 Mb) | 5.32% | 29.79% | 3 (0.42 Mb) | 10.53% | 7.50% |
| CARINA, father only (experimental) | 4 (5.33 Mb) | 1.84% | 27.72% | 7 (6.31 Mb) | 1.14% | 23.72% |
| **CARINA, full trio** | 1 (5.05 Mb) | 1.48% | 1.26% | 1 (5.06 Mb) | 1.19% | 1.62% |
| hifiasm trio | 2 (5.08 Mb) | 0.38% | 1.20% | 1 (5.06 Mb) | 0.47% | 0.90% |

- **Synthetic families:** at ≥ 0.10% heterozygosity, full trio with HiFi (≥ 6×/hap) or Illumina 2×150 (20×/hap) parents keeps wrong-parent mixing ≤ 1.5% (≥ 98% haplotype purity).
- **uBAM parity:** the HG002 CMRG chr20 uBAM gives bit-exact identical combined and haplotype FASTAs to the FASTQ input.

### External-memory human WGS engine (HG002 HiFi, v0.7.0)

The external-memory engine (`--external-mem`, validated for HiFi long reads) raises contiguity, base accuracy, and phasing accuracy while lowering runtime and peak RAM across every human scale from 5 Mb to full 3.1-Gb diploid WGS (`benchmarks/v070_benchmarks.json`). Alignment-broken NGA50 is computed against each parental T2T HG002v1.1 haplotype with `minimap2 -x asm20 -c --secondary=no`, breaking blocks across separate primary chains and indels ≥ 10 kb.

![CARINA v0.7.0 Human WGS Benchmarks](figures/fig_v070_benchmarks.png)

> **Parental k-mer provenance:** The 5-Mb `chr20:10–15 Mb` trio rows use real HG003/HG004 parental sequencing reads. The full chr20, full chr1, and 3.1-Gb WGS trio rows (`Trio (oracle)`) use k-mer tables derived from 6× copies of the target T2T-HG002v1.1 haplotype assemblies passed identically to both CARINA and hifiasm 0.25.0 (matched oracle phasing, not independent trio binning). HiFi-only rows receive no parental input. (`figures/fig_v070_benchmarks.png` retains the original `Trio` label for those rows.)

| Scale / Mode (x86_64 CPU) | Assembler | Time | Peak RAM | Hap1 ctgs (size) | Hap1 N50 / NGA50 | Hap1 QV_adj | Hap1 sw / ham | Hap2 ctgs (size) | Hap2 N50 / NGA50 | Hap2 QV_adj | Hap2 sw / ham |
|---|---|---:|---:|---|---:|---:|---:|---|---:|---:|---:|
| 5-Mb chr20:10–15 Mb (16t Trio) | **CARINA v0.7.0** | **49.2 s** | **1.40 GB** | **1** (5.05 Mb) | **5.05 / 5.05 Mb** | **58.40** | **0.00% / 0.00%** | **1** (5.05 Mb) | 5.05 / 5.05 Mb | 39.82 | **0.24% / 0.85%** |
| 5-Mb chr20:10–15 Mb (16t Trio) | CARINA v0.6.1 | 64.6 s | 1.44 GB | 2 (4.95 Mb) | 4.12 Mb / — | 58.13 | 0.00% / 0.00% | 1 (5.05 Mb) | 5.05 Mb / — | 39.82 | 0.24% / 0.81% |
| 5-Mb chr20:10–15 Mb (Trio) | hifiasm 0.25.0 | — | — | 2 (5.08 Mb) | 4.75 Mb / — | 58.37 | 0.38% / 1.20% | 1 (5.06 Mb) | 5.06 Mb / — | 38.69 | 0.47% / 0.90% |
| 5-Mb chr20:10–15 Mb (16t HiFi-only) | **CARINA v0.7.0** | **49.7 s** | **1.46 GB** | 32 (5.27 Mb) | **292.1 kb** / — | 40.17 | 0.63% / 1.19% | 75 (6.74 Mb) | **153.6 kb** / — | **53.26** | **0.22% / 0.17%** |
| 5-Mb chr20:10–15 Mb (16t HiFi-only) | CARINA v0.6.1 | 67.0 s | 1.64 GB | 34 (5.10 Mb) | 217.3 kb / — | 40.02 | 0.55% / 1.14% | 111 (7.62 Mb) | 118.0 kb / — | 51.54 | 0.26% / 0.21% |
| Full chr20 (66.5 Mb, 32t Trio (oracle)) | **CARINA v0.7.0** | **4.06 min** | 9.16 GB | 123 (68.1 Mb) | 22.83 / 22.83 Mb | 55.56 | **0.43% / 0.24%** | 123 (67.6 Mb) | **26.52 / 26.52 Mb** | 56.65 | **0.38% / 0.22%** |
| Full chr20 (66.5 Mb, 32t Trio (oracle)) | CARINA v0.6.1 | 4.81 min | **8.98 GB** | 201 (69.2 Mb) | 10.13 / 10.13 Mb | 50.43 | 0.50% / 0.28% | 190 (68.4 Mb) | 7.92 / 7.92 Mb | 49.89 | 0.41% / 0.24% |
| Full chr20 (66.5 Mb, 32t Trio (oracle)) | hifiasm 0.25.0 | 4.93 min | 17.24 GB | 9 (66.5 Mb) | **62.34 Mb** / — | **60.23** | 0.47% / 0.37% | 6 (66.1 Mb) | 25.21 Mb / — | **63.84** | 0.44% / 0.28% |
| Full chr20 (66.5 Mb, 32t HiFi-only) | **CARINA v0.7.0** | 4.00 min | 9.59 GB | 479 (74.7 Mb) | **310.3 kb** / — | **52.68** | **0.49% / 0.90%** | 856 (80.8 Mb) | **235.0 kb** / — | **53.59** | 0.82% / 1.49% |
| Full chr20 (66.5 Mb, 32t HiFi-only) | CARINA v0.6.1 | — | — | 724 (78.2 Mb) | 239.3 kb / — | 47.37 | 0.53% / 0.68% | 1,091 (87.9 Mb) | 179.1 kb / — | 50.64 | 0.83% / 1.49% |
| Full chr1 (248 Mb, 32t Trio (oracle)) | **CARINA v0.7.0** | **14.7 min** | 29.10 GB | 1,383 (271.0 Mb) | 14.98 / 40.50 Mb | **67.47** | **0.28% / 0.16%** | 823 (253.1 Mb) | 10.25 / 11.75 Mb | 57.60 | **0.47% / 0.26%** |
| Full chr1 (248 Mb, 32t Trio (oracle)) | CARINA v0.6.1 | 17.6 min | 29.15 GB | 1,873 (277.6 Mb) | 5.16 Mb / — | 47.38 | 0.43% / 0.25% | 1,043 (255.0 Mb) | 6.66 Mb / — | 49.53 | 0.60% / 0.35% |
| Full chr1 (248 Mb, 32t Trio (oracle)) | hifiasm 0.25.0 | 24.3 min | **18.99 GB** | 11 (251.8 Mb) | **140.86 Mb** / — | 65.02 | 0.42% / 0.25% | 16 (244.0 Mb) | **76.83 Mb** / — | **60.81** | 0.55% / 0.34% |
| **3.1-Gb WGS (109.1 Gb, 32t Trio (oracle))** | **CARINA v0.7.0** | **4.74 h** | **103.7 GB** | 10,648 (3.06 Gb) | 16.05 / 16.60 Mb | 58.34 | **0.195% / 0.114%** | 8,786 (3.13 Gb) | 16.52 / 16.52 Mb | 57.39 | **0.141% / 0.082%** |
| 3.1-Gb WGS (109.1 Gb, 32t Trio (oracle)) | CARINA v0.6.1 | 5.63 h | 106.3 GB | 14,900 (3.12 Gb) | 5.90 / 6.51 Mb | 50.91 | 0.215% / 0.132% | 11,892 (3.17 Gb) | 6.37 / 6.56 Mb | 50.75 | 0.173% / 0.104% |
| 3.1-Gb WGS (109.1 Gb, 32t Trio (oracle)) | CARINA v0.4-ext | 5.94 h | 105.4 GB | 19,159 (3.28 Gb) | 1.90 Mb / — | 49.50 | 0.301% / 0.420% | 15,986 (3.35 Gb) | 2.21 Mb / — | 49.64 | 0.246% / 0.318% |
| 3.1-Gb WGS (109.1 Gb, 32t Trio (oracle)) | hifiasm 0.25.0 | 8.62 h | 118.0 GB | 297 (2.94 Gb) | **61.77 / 51.72 Mb** | **63.47** | 0.278% / 0.186% | 263 (3.03 Gb) | **69.46 / 54.86 Mb** | **64.13** | 0.177% / 0.119% |

- **Megabase contig quality & structural accuracy (WGS):** v0.7.0 reaches yak QV_adj 60.63 on Hap1 contigs ≥ 1 Mb (267 contigs, 2.62 Gb) and 61.59 on Hap2 contigs ≥ 1 Mb (277 contigs, 2.74 Gb). Unique reference coverage is 98.66% / 98.46% (up from 98.47% / 98.25% in v0.6.1; hifiasm 99.37% / 99.09%), alignment splits ≥ 50 kb are 0 / 0 (vs 24 / 28 for hifiasm), splits ≥ 10 kb are 2 / 4 (vs 32 / 33 for hifiasm), and same-prefix duplicate contigs ≥ 1 Mb across haplotypes are 0.
- **Note on v0.6.1 baseline:** v0.6.1's C++ assembly headers are identical to v0.6.0 (v0.6.1 added Linux `-fPIE -pie` wheel compilation only), so v0.6.0's measured assemblies serve as the v0.6.1 baseline and were re-evaluated with the same NGA50 alignment script.
- **Graph-cleaning mass budget:** across 6.19 Gb of diploid WGS assembly, the three tracked graph-cleaning counters (`sb_bp` 14.00 Mb, including same-polarity parallel-arm drops; `iso_bp` 3.50 Mb; `trim_bp` 5.00 Mb) remove 22.50 Mb (0.363% of total sequence).

<details><summary>More results: chr20 CMRG trio region and GPU eigensolver parity</summary>

![CARINA Runtime, Memory & GPU Parity](figures/fig3_systems_and_gpu.png)

**GIAB chr20 CMRG** (~1,000 parental markers per haplotype):

| Mode | Cross-hap cuts | Hap1 contigs (Mb) | Hap1 switch | Hap1 Hamming | Hap2 contigs (Mb) | Hap2 switch | Hap2 Hamming |
|---|---:|---|---:|---:|---|---:|---:|
| CARINA, proband only | 0 | 4 (2.10 Mb) | 1.88% | 19.73% | 2 (1.27 Mb) | 1.27% | 20.17% |
| CARINA, mother only (experimental) | 6,432 | 6 (3.10 Mb) | 0.58% | 17.16% | 4 (0.94 Mb) | 2.50% | 30.75% |
| CARINA, father only (experimental) | 5,780 | 2 (0.92 Mb) | 0.38% | 19.67% | 5 (3.21 Mb) | 1.36% | 19.21% |
| **CARINA, full trio** | 5,399 | 7 (1.69 Mb) | 0.63% | 7.53% | 5 (1.65 Mb) | 1.64% | 1.22% |
| hifiasm trio | — | 2 (1.11 Mb) | 0.34% | 17.20% | 2 (1.06 Mb) | 1.11% | 2.40% |

**Optional GPU Bethe-Hessian eigensolver** (batched problems):

| Problem | CPU (numpy) | H100 CUDA (torch) | Speedup | Max eigenvalue error | Local-ploidy parity |
|---|---:|---:|---:|---:|---:|
| 128 × (48×48) | 99.1 ms | 133.2 ms | 0.74× | 1.42e-14 | 100.0% |
| 512 × (64×64) | 600.0 ms | 36.8 ms | 16.31× | 1.95e-14 | 100.0% |
| 1,024 × (96×96) | 2645.0 ms | 145.8 ms | 18.14× | 2.75e-14 | 100.0% |

</details>

<details><summary>Fixed internal constants</summary>

CARINA exposes zero tuning knobs on its CLI or Python API. These fixed internal constants live in `src/carina/`:

| Constant | File | Value | Role |
|---|---|---|---|
| EM regime cap & solid 21-mer Bloom | `em_regime.hpp`, `carina_ext_store.hpp` | M ∈ [1, 4], 2 × 2²⁸ bitsets, k = 21 | Sequence-only BIC Gaussian mixture over (log L, debiased f_solid) |
| Pre-EC backbone saturation | `carina_ec_poa.hpp` | K_CAP = 120, K_HALF = 60, W = 1,500 RLE bp, excess mass > 1/3, (W >> shift) ≥ 8 | Compacts > 120× deep loci/plasmids while leaving standalone unsaturated genomes and high-Gbp corpora untouched |
| Per-contig polishing cap | `carina_ec_poa.hpp` | 80× per contig (min 64 kb), fast-path `tot_rd_bp > min_cap_c` | Prevents high-copy plasmids from starving chromosomes during polishing |
| Diploid triangle-bubble size | `carina_phased_graph.hpp` | `ins_rle >= 150` RLE bp, `arms_phased` (≥ 0.25) | Minimum inserted RLE span required to call a triangle bubble diploid |
| Short-read null threshold | `carina_short_multik.hpp` | c_null = 2 if λ_null < 0.05, else ⌈λ_null + 6√λ_null + 2⌉; N(≥c) < 100 or mass < 5% | Poisson-tail random-noise abstention |
| Short-read local EC ratios | `carina_short_multik.hpp` | `loc_weak = max(2, r_med/15)`, `loc_confirm = max(3, r_med/4)` | Local relative-coverage error correction |
| Tip / bubble / cross-link | `carina_short_multik.hpp` | Tip ≤ 2.5k (max(200, 2.5k) final); bubble ≤ 20% depth or span > μ + 2.5σ; cross-link 8× local ratio | De Bruijn graph simplification |
| Short-read PE gap ceiling | `carina_short_multik.hpp` | `clamp(ins_hi, 200, 4096)` (or `max_read_len` if single-end) | Operational BFS envelope for local paired-end gap closure (with exact directed-cycle refusal) |
| Neighbor-degree outlier ratio | `carina_ec_poa.hpp` | `raw_med_occ >= 8 && nbs < 2`, or `nb_med_deg >= 12 && nbs < 0.25 * nb_med_deg` | Corrupted-read exclusion on the final EC round |
| Strand-concordance G-test | `carina_ec_poa.hpp`, `bethe_potts_phase.hpp` | G > 10.83 with min(r₊, r₋) < 0.06 or max > 5.0 · min + 0.05 | Filters strand-asymmetric variant calls |
| Post-EC minimum read length | `main.cpp` | `seq.size() >= 400` | Drops emptied reads before graph build |
| One-sided overhang MDL | `bethe_potts_phase.hpp` | `fl_one >= 4 && cl >= 4 && sp == 0` | Catches unspanned messy ONT overhangs |
| Second-haplotype span gate | `carina_phased_graph.hpp` | `dip_arm_bp * 50 >= hap1_len` (≥ 2% chain span) | Prevents single-bubble chromosome duplication |
| Bethe-Hessian bulk margin | `bethe_potts_phase.hpp` | λ < −0.05 (−0.25 default in `gpu_bethe.py`) | Local ploidy count K_loc ∈ [1, 6] |
| Myers transitive fuzz | `carina_phased_graph.hpp` | `clamp(max(150, max_ext/10), 150, 1200)` RLE bp | String-graph transitive reduction |
| Homopolymer width | `common.hpp`, `carina_ec_poa.hpp` | `uint16_t` (exact up to 65,000 bp) | Long homopolymer run-length preservation |
| Trio hap-mer k and repeat ceiling | `trio_hapmer.hpp` | k = 31, c_max = clamp(3 · mode, 12, 65000) | Parent-unique marker extraction |
| Parental depth and identity checks | `trio_hapmer.hpp` | Weighted median (c ≥ 2) ≥ 12 (~6×/hap); ≥ 0.5% proband reads with ≥ 15 hits when ≥ 1,000 hap-mers | Exit code 2 on shallow or unrelated parents |
| Hap-mer LLR and propagation | `trio_hapmer.hpp`, `carina_phased_graph.hpp` | ε_h = 0.02 (3.89 nats/SNP); 3 Jacobi rounds (0.65 damping, `phase_prob >= 0.75`); cut at abs(LLR) ≥ 4.6 on both reads; junction/bridge abs(ΔLLR) ≥ 2.0; bubble/partition abs(LLR) ≥ 4.6 | Neighbor-consistent parental phasing |
| Duo Mendelian exclusion | `trio_hapmer.hpp` | ≥ 15 non-supplied-parent 31-mers vs 0 in a shared overlap (±45 bp margin), ≥ 2 opposing votes; partition density ≥ 0.5× sister | Single-parent cutting and assignment |
| Diploid contig partitioning | `trio_hapmer.hpp` | FracMinHash 1/64 (k = 31), sister containment ≥ 0.15 | Haplotype separation of contigs |
| External-memory trigger | `main.cpp` | Explicit `--external-mem`, `--hap1-yak`/`--hap2-yak`, or multi-file `--reads` (no automatic size switch) | Routes HiFi WGS corpora to 64-shard 2-bit stores while keeping single-file ONT/microbial runs in memory |
| LCHIL & coalescent LLR | `common.hpp`, `carina_ext_ec_ovl.hpp` | dL_raw = 0 SNP lifting; PairVote reject LLR < −3.0 × n_obs; 4× med_c yak repeat ceiling | Homopolymer-invariant phasing without over-filtering repeats |
| Cavity Ising BP & polishing | `carina_ext_graph.hpp` | Sparse damped BP over unitigs (J = 0 on 0-SNP edges); softmax E-step + op=1 insertion restoration | Switch-free haplotype phasing and insertion-complete consensus |
| Overhang & identity screening | `carina_ext_ec_ovl.hpp`, `carina_ext_graph.hpp` | max_oh = clamp(aln / 10, 80, 250); min_ec_id = max(0.78, 1 − max(0.015, 6ε + 0.005)); pol_err = max(0.015, 5ε) | Rejects mutually clipped paralog hits during EC, error calibration, and polishing |
| Multi-copy EC GLRT & PSV guard | `carina_ext_ec_ovl.hpp` | ε_p = clamp(2ε, 4×10⁻⁴, 0.08); drop if LLR > 2.0; preserve query allele with support ≥ 4 on both strands (BIC > 0.5 ln cov + 3.0) | Separates multi-copy paralogs while preserving single-base PSVs |
| Insertion vote span | `carina_ext_ec_ovl.hpp` | 1–6 RLE tokens; skip if no-insertion allele has ≥ 3 reads and ≥ 25% span | Restores short dinucleotide/STR deletion errors without collapsing het indels |
| Dense repeat overlap pass | `carina_ext_ec_ovl.hpp` | Starved read: L ≥ 1,000 RLE and < 25% minimizers ≤ 4× median; k₂ = odd clamp(⌊0.375 / ε⌋, K, 31); w₂ = max(11, W / 4) ∣ 1 | Recovers low-copy PSV overlaps in satellite and segmental-duplication arrays using the calibrator's seed-survival bound |
| Dead-end bridge rescue | `carina_ext_ec_ovl.hpp` | 3-hop containment neighborhood, BFS depth ≤ 4, ≤ 64 expansions; incompatible after ≥ 2 rejected Trio pairs | Bridges contained-read gaps at active dead ends without inflating non-contained reads |
| Homopolymer-masked Trio labeling | `carina_ext_store.hpp`, `carina_ext_graph.hpp` | max_hp = 11 bp, stride 4; multi-site threshold ≥ 2 × max(4, k / 4) deduplicated hap-mers (≥ 4× minor + 1) | Prevents RLE-collapsed long homopolymers and single isolated sites from flipping read or 2n-bridge polarity |
| String-graph exact-RLE & chord rules | `carina_ext_graph.hpp` | Exact-RLE arm diff ≤ 256 tokens; dominated chord < 0.75 × min(best_out); k-arm thinning < 6× read length; 5c2 bridge ≥ 0.90× local 1n | Simplifies redundant parallel arms, K_{2,2} knots, and unphased homozygous superbridges |

</details>

## Limitations

- **External-memory scope & contiguity:** `--external-mem` (also selected by `--hap1-yak`/`--hap2-yak` or comma-separated multi-file `--reads`) is validated for HiFi long reads only; pass `--external-mem` explicitly for large single-file HiFi sets and concatenate multi-file ONT runs for the default in-memory engine (BAM with `--external-mem` or multi-file `--reads` exits with code 2). On full 3.1-Gb HG002 Trio WGS, CARINA v0.7.0 beats hifiasm 0.25.0 on runtime (4.74 vs 8.62 h), peak RAM (103.7 vs 118.0 GB), switch error, Hamming error, and alignment splits ≥ 50 kb (0 / 0 vs 24 / 28), and raises overall QV_adj to 58.34 / 57.39 (60.63 / 61.59 on contigs ≥ 1 Mb), but still trails on WGS NGA50 (16.60 / 16.52 vs 51.72 / 54.86 Mb) and HiFi-only contiguity (chr20 310 / 235 kb, since proband-only runs do not phase arbitrarily across long homozygous blocks).
- **In-memory RAM:** 5 Mb bacterial HiFi on the default in-memory engine needs ~10 GiB RAM.
- **Real ONT:** complete chromosomes on the in-memory engine (*E. coli* CFT073 R10.4 improves to 38 contigs and adjusted yak QV 35.6 in v0.8.0), but still more fragmented than specialist ONT assemblers like Flye (2 contigs).
- **Real HiFi:** trails hifiasm on diploid yeast (N50 433.2 kb vs 468.9 kb; yak QV 49.0 vs 57.4).
- **Phasing:** in-memory trio needs a long-read proband and ~6×/hap parents, and trails hifiasm on switch rate; experimental single-parent duo mode can lose or duplicate sequence.
- **Multi-copy identical repeats:** on simulated 700 kb circular genomes with seven identical 5.5 kb repeats at 60× and 1% error, both v0.7.0 and v0.8.0 truncated 28–71% of the genome on 2 of 36 random seeds while reporting a closed circle.

Every measured edge case is listed in [CHANGELOG.md](CHANGELOG.md#known-limitations-in-detail).

## Citation

```bibtex
@software{tarashansky2026carina,
  author  = {Tarashansky, Alexander},
  title   = {CARINA: Zero-Tuning Haplotype-Resolved De Novo Genome Assembler},
  version = {0.8.0},
  year    = {2026},
  url     = {https://github.com/openevidence/carina}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
