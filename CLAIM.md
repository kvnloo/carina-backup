# CARINA v1.1.0 — Claims, Invariants & Verification

## Scope & Contract

- **Single unified long-read engine:** CARINA v1.1.0 deletes the entire legacy in-memory Branch 2B engine (11 legacy headers removed) and routes every long-read and unlabeled short+long hybrid dataset — PacBio HiFi, R10.4.1 ONT, noisy ONT, mixed HiFi+ONT, and ONT+Illumina hybrids — through one strand-symmetric, disk-backed copy-number-flow engine with zero technology flags and zero mode switches. Paired-end Illumina-only inputs continue through the adaptive multi-k de Bruijn engine (`carina_short_multik.hpp`).
- **Zero tuning knobs:** Zero algorithmic CLI flags or Python tuning arguments are exposed in `carina.assemble`, `CarinaAssembler`, `cli.py`, or `main.cpp`. CARINA v1.1.0 is described honestly as "zero tuning knobs" rather than strictly parameter-free because fixed dimensionless and engineering constants remain in `src/carina/cpp/` (inventoried mechanically in `C3_CONSTANT_AUDIT.md`).
- **Strictly paired hardware benchmarks:** Every v1.0.0-vs-v1.1.0 open comparison in `README.md` and `v110_release_bench.json` ran paired side-by-side on identical 30-vCPU x86_64 CPU machines with hard memory caps (`cap_memory=True`).

## On-Course Invariants & Exits

| Invariant | Condition | Verified Outcome (v1.1.0) |
|---|---|---|
| Compiler cleanliness | `-Wall -Wextra -Werror` C++20/OpenMP across engine and all 9 C++ unit suites | 0 errors, 0 warnings |
| Packaging & sdist check | `python3 -W error -m build --sdist --no-isolation` + `twine check --strict` | PASS (`carina_asm-1.1.0.tar.gz`) |
| Full test suite (unpacked sdist) | All 9 C++20 regression suites + all 4 pytest suites from unpacked `carina_asm-1.1.0.tar.gz` | 9 / 9 C++ PASS (95/95 copy-flow); 84 / 84 pytest PASS (`5+5+10+64`) |
| 5-class mandatory null suite | Depth skew, read shuffle + all-RC + 50%-RC, thread-count invariance (1t/4t/16t), Trio swap, 3 random-DNA noise scales (100k/500k/2M) | 5 / 5 PASS (0 false contigs, 0 flips) |
| Per-read 50% reverse-complement | Bit-exact canonical contig parity under independent 50% per-read RC on real HiFi, ONT, hybrid, and Trio datasets | 0 flips on *C. elegans*, *S. pombe* 20x/30x, *E. coli* 25922 ONT, *P. aeruginosa*, *V. cholerae* hybrid, HG00733 MHC, and HG002 chr20 Trio |
| Monotonic error sweep | 0.5%, 0.7%, 0.8%, 1.0%, 1.2%, 2.0%, 5.0% base error on 300-kb 3x-7kb repeat circle | 7 / 7 exact single 300,000-bp circles, 0 NaNs |
| Shuffled-mate Hi-C null | Real HG002 chr20 Hi-C with shuffled mates vs HiFi-only | 4 / 4 output FASTAs bit-exact identical (pre-unzip `hic_pairs = 0`, post-polish `z = 1.46`, `pass = 0`, 0 flips) |

## Primary Quantitative Claims (Matched 30-vCPU x86_64 Hardware, v1.0.0 vs v1.1.0)

1. **Noisy ONT & unlabeled short+long hybrids (eliminating legacy Branch 2B):**
   - *V. cholerae* 675x ONT: primary N50 jumps 71.2x (43.2 kb to 3.08 Mb; contigs drop 1,314 to 4 with 2 circles, above Flye's 3.06 Mb), peak RAM drops 1.91x (20.04 to 10.49 GiB), and absent 31-mers drop 217x (215,331 to 994; raw QV 30.92 to 51.17, adjusted QV 30.87 to 47.75; Flye retains higher whole-file QV at 54.0).
   - *V. cholerae* 675x ONT+Illumina hybrid: runs cleanly in the same unified engine with zero mode flags (4 contigs, 2 circles, primary N50 3.08 Mb = 2.76x SPAdes, 99.999% coverage, raw QV 51.41, adjusted QV 47.90, 10.53 GiB RAM, 0-flip 50%-RC invariance).
   - *L. monocytogenes* ONT: closes into 1 exact 2.945-Mb circle (down from 11 contigs / 1.30 Mb), absent 31-mers drop 3,015 to 0 (QV Inf vs 45.26), wall drops 385 s to 290 s, and RAM drops 10.19 to 6.23 GiB.
   - *E. coli* ATCC 25922 ONT: primary N50 rises 3.02x (1.70 to 5.13 Mb, 4 circular replicons, 6 primary contigs down from 153), absent 31-mers drop 154,890 to 0 (raw QV Inf, adjusted QV 64.96 vs 30.46 = +34.5 QV), 2.64x faster (494 to 187 s), and 2.65x less RAM (15.16 to 5.72 GiB), with 0-flip 50%-RC invariance.
   - *S. cerevisiae* ONT: contigs drop 10.3x (269 to 26, closed 84.3-kb mitochondrial circle), N50 rises 653 to 801 kb (tying hifiasm/Flye (802 kb)), QV rises +19.9 (33.86 to 53.79, exceeding hifiasm `--ont`'s 50.31), 2.91x faster (584 to 200 s), and 2.02x less RAM (13.96 to 6.92 GiB).
2. **Eukaryotic and microbial HiFi breakthroughs:**
   - *C. elegans* HiFi: primary N50 doubles to 10.41 Mb (2.08x v1.0.0's 5.01 Mb and 2.06x LJA/hifiasm's 5.06 Mb), QV rises to 59.55, with 0-flip 50%-RC invariance.
   - *D. melanogaster* F1 diploid HiFi: adjusted QV jumps +23.0 (32.81 to 55.83; absent 31-mers drop 26.3x from 520,157 to 19,764), all-contig diploid N50 rises 11.48 to 12.64 Mb (exceeding hifiasm's 9.48 Mb), and primary contigs drop 584 to 346 (primary N50 20.62 Mb = +18.6% over hifiasm at 8.76 GiB vs 19.2 GiB).
   - *A. thaliana* HiFi: adjusted QV jumps +20.1 (38.07 to 58.21, exceeding LJA's 57.92; absent 31-mers drop 37.1x from 238,698 to 6,434), primary contigs drop 135 to 85, primary N50 holds 22.17 Mb, and peak RAM drops 5.57 to 5.40 GiB.
   - *S. pombe* 20x and 30x HiFi: both reach 0 absent 31-mers (raw QV Inf, adjusted QV 76.42 and 78.56 vs 63.52 and 62.64), running faster (12.3 s and 20.0 s) with 0-flip 50%-RC invariance.
   - Human HG00733 MHC (5 Mb): 1 primary contig (4.98 Mb, 2 exact diploid haplotypes), absent 31-mers drop 52x (261 to 5, raw QV 74.90), faster (13.6 to 11.5 s), 0-flip 50%-RC invariance.
3. **Human diploid Trio, Hi-C, and 3.1-Gb WGS:**
   - HG002 chr20 Real-Parent Trio (independent HG003/HG004 adult parents): improves both switch rates (0.1253% / 0.1286% vs 0.1342% / 0.1337%) and haplotype 1 Hamming error (0.0792% vs 0.0944%; H2 0.0753% vs 0.0742%), raises all-contig N50 (24.06 to 25.85 Mb; primary/H1/H2 N50 36.53 / 23.26 / 35.15 Mb vs 38.54 / 24.06 / 37.16 Mb), lifts diploid adjusted QV by +8.83 (58.05 to 66.87; primary QV 58.37 to 66.21), runs 1.55x faster (376.8 to 243.3 s), and passes 4/4 bit-exact 50%-RC invariance.
   - HG002 chr20 Real Arima Hi-C: one haplotype 1 contig spans 97% of the chromosome (64.06 Mb of 66.07 Mb, 1.82x v1.0.0's 35.15 Mb) at 0.141% switch / 0.451% Hamming error, with 4/4 bit-exact shuffled-mate null parity.
   - Full 3.1-Gb HG002 Trio WGS (matched real HG003/HG004 adult parents): on matched inputs against hifiasm 0.25.0 (59.86 / 68.06 Mb NGA50, 78 structural flags, 0.222% switch, 0.201% Hamming, 100,074 read-absent 31-mers, T2T -l100k QV 58.15, 118.99 GiB RAM), the pre-final v1.1 development candidate (prior to the final EC, assembly-graph, polishing, and 16-shard `OvlSpill` updates; 90.13 GiB RAM, 2.39 h at 64 threads) achieved 59.34 / 60.73 Mb matched block NGA50, 18 structural flags (4.33x fewer than hifiasm), 99.46% / 99.12% reference coverage (higher than hifiasm), 0.0623% switch error (3.57x lower), 0.1752% Hamming error (lower than hifiasm), 96,443 read-absent 31-mers (Q62.85, fewer than hifiasm), and T2T -l100k QV 60.18 / 60.45 (+2.16 QV above hifiasm). Separately, the final v1.1.0 binary with 16-shard anonymous `OvlSpill` measured 56.20 GiB peak RAM through overlap discovery and 64.41 GiB through CopyFlow+SG on the same 3.1-Gb WGS dataset (1.85x below hifiasm).
