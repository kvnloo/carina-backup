# CARINA v1.1.0 Numeric Constant Inventory (`C3_CONSTANT_AUDIT.md`)

CARINA exposes **zero user-facing algorithmic tuning knobs** in its Python API, CLI, and native binary (only input and output paths, optional parental k-mer, FASTQ, ultra-long and Hi-C files, thread count, and temporary directory). CARINA is described honestly as **zero tuning knobs** rather than strictly parameter-free because fixed dimensionless, operational, and engineering constants remain in `src/carina/cpp/` and are inventoried exhaustively below.

All file paths and line numbers in this inventory were generated mechanically against CARINA v1.1.0 (45 C++ source/header files).

> **Classification key:** `DERIVED` (follows from likelihood, information theory, or mathematical definition), `INFRA` (memory budgets, I/O shards, bit widths, fixed-point scales, thread caps), `FLAT` (0.5x and 2x perturbations leave N50 within 5%, wrong joins, and coverage unchanged), `SENSITIVE` (derived or defined value whose 0.5x/2x change affects output), `OPEN` (un-derived sensitive constant kept on the open canonicalization list until replaced by a derived rule).

## 1. Major Constants and Legacy Heuristics Retired in v1.1.0

Relative to v1.0.0, CARINA v1.1.0 eliminated the entire legacy in-memory Branch 2B engine and retired multiple heuristic cliff constants:

| Retired Component / Constant (v1.0.0) | Status in v1.1.0 | Replacement |
|---|---|---|
| 11 legacy in-memory headers (`bethe_potts_phase.hpp`, `carina_ec_poa.hpp`, `carina_ext_ec_ovl.hpp`, `carina_ext_graph.hpp`, `carina_ext_index.hpp`, `carina_phased_graph.hpp`, `em_regime.hpp`, `rle_overlap.hpp`, `short_sa_lcp.hpp`, `string_graph.hpp`, `trio_hapmer.hpp`) | **DELETED** | Single unified disk-backed strand-symmetric long-read engine across HiFi, ONT, and unlabeled hybrids |
| Bimodal HiFi+ONT routing cliff (`main.cpp`: `0.04` error / `0.05` base share) & `kAutoExtMaxEpsHpc` scope guard | **DELETED** | Every long-read & hybrid input runs through the same self-calibrating error-rate and read-kind mixture model |
| `hap_ec.hpp` one-diff neighbor drop and one-place rescue (`n >= 3`, 2x ratio) | **DELETED** | Likelihood two-rate mixture split over informative sites (`hap_ec.hpp`) |
| `hap_ec.hpp` fixed 3-round EC budget | **DELETED** | Local self-stopping convergence (`n_changed^2 > n_voters` and flip-oscillation guard) |
| `copy_flow.hpp` `more=1` and `without_spare` heuristic refinement passes | **DELETED** | Zero-constant convex-kink dual pricing (`Ledger::correct`) + `take_off_what_is_not_due` |

## 2. Open Canonicalization Targets & Key Algorithmic Constants (Exact v1.1.0 Line Numbers)

| File:Line | Symbol / Expression | Value(s) | Class | Role |
|---|---|---|---|---|
| `src/carina/cpp/include/carina/carina_short_multik.hpp:3062-3064` | `max_bridge_gap` | `clamp(ins_hi, 200.0, 4096.0)` | `INFRA / DERIVED` | Paired-end Illumina gap-closer upper bound derived from empirical insert size within operational BFS envelope |
| `src/carina/cpp/include/carina/v10/alignment.hpp:120-122,181,331,333,420` | `PolGotohScratch` / `pol_align_rle_pair` (`MIS`, `GO`, `GE`, span/band/identity) | `-8`, `-10`, `-2`, `3500`, `240`, `0.16`, `0.78` | `HEURISTIC (open)` | Extracted intact from `carina_ext_graph.hpp`; live banded Gotoh RLE gap aligner called by `polish.hpp:382`, `read_consensus.hpp:411`, and `shown_versions.hpp:142` |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:1825` | `join_bar` | `-ln(sol.stop)` | `DERIVED (sensitive)` | Evidence threshold making a join as reliable as an ordinary walk step |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:1139` | `kModalityShrink` | `64.0` | `INFRA` | Preserves exact `0.25 * w` coupling shrinkage on small weights |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:282-285` | `kMatchLlr`, `kDiffLlr`, `kResidAlpha`, `kProtTol` | `0.788`, `1.609`, `0.05`, `60` | `DERIVED / HEURISTIC` | Post-EC overlap LLR weights, residual-error alpha, and containment protrusion tolerance |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:344` | `kOvlShards`, `N >= 65536` | `16`, `65536` | `INFRA (bit-exact)` | Anonymous disk-spill sharding for multi-million-read genomes; 100% bit-exact vs in-memory path |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:361-363` | `kShortMinOvl`, `kShortMaxOvl`, `kShortEndWin` | `150`, `300`, `350` | `HEURISTIC (open)` | Dead-end short exact overlap rescue window |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:327` | `kXdrop` | `54` | `HEURISTIC` | RLE alignment X-drop termination budget |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:246` | `word_budget` | `clamp(total_bp/3, 8 GiB, 32 GiB) / 16` | `INFRA (bit-exact)` | Memory-bounded adaptive tiling for raw-vs-corrected read comparison |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:305` | `base_at_256` stride | `256` | `INFRA (bit-exact)` | Run-length checkpoint stride bounding WGS polishing memory |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:124` | `kWitness` | `31` | `DOMAIN / DERIVED` | Exact witness k-mer width for read confirmation and contig-end trimming |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:212-226` | `kSpecK`, `kMinEpsHpc`, `kMaxEpsHpc`, `kDefaultEpsHpc`, `kNoPeakEpsHpc` | `21`, `1e-5`, `0.25`, `0.004`, `0.05` | `INFRA / DOMAIN` | HPC k-mer spectrum width and numeric bounds/fallbacks on degenerate/tiny inputs |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:49,54,59` | `4 ln 2`, `c / ln 2`, `2 c / ln 2` | `2.773`, derived | `DERIVED` | Parental evidence threshold and Poisson 1n/2n/repeat copy boundaries |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:478` | `kLongRead`, `kShortRead` | `605`, `50` | `DOMAIN` | Minimum base lengths distinguishing long reads from short reads and noise fragments |
| `src/carina/cpp/src/main.cpp:441` | Parental read labeling (`label_from_counts`) | `0.5 * 4 ln 2` | `OPEN` | Pre-overlap parental read-labeling threshold (inherited; kept on open canonicalization list) |
| `src/carina/cpp/src/main.cpp:194` | `GEOM_SPAN_BP` | `carina_ext::kLongRead` | `DOMAIN` | alias of kLongRead (605 bp) for initial streaming file geometry peek |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:3066-3068` | Low-depth contig majority-drop partition | `sqrt(flow_depth)`, `n_weak > n_strong` | `CLIFF, OPEN` | Drops `< sqrt(flow_depth)` contigs when they outnumber high-depth contigs; non-monotone when multiple low-copy plasmids accompany a single high-depth chromosome (targeted for monotone replacement in v1.2.0) |

## 3. Complete Named Numeric `constexpr` / `static const` Inventory (234 Symbols, Mechanically Verified)

| File:Line | Symbol | Expression | Class | Note |
|---|---|---|---|---|
| `src/carina/cpp/include/carina/allelic_contigs.hpp:19` | `k` | `31` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/allelic_contigs.hpp:20` | `mask` | `(1ULL << (2 * k)) - 1ULL` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:113` | `kBestQuality` | `3u` | `DERIVED / DOMAIN` | — |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:478` | `kLongRead` | `605, kShortRead = 50` | `DERIVED / DOMAIN` | — |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:490` | `kBatchBases` | `64 << 20` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:564` | `FAST_BITS` | `16` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:565` | `FAST_BKTS` | `1ULL << FAST_BITS` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:566` | `FAST_MASK` | `FAST_BKTS - 1ULL` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:588` | `kMaxYakLoadThreads` | `16` | `INFRA` | bounds concurrent per-bucket sort buffers (~42 MB/thread) on wide nodes |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:700` | `HIST_MAX` | `4096` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:791` | `HIST_MAX` | `4096` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:958` | `kShards` | `256` | `INFRA` | by the last bits of the hash |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:994` | `kMost` | `4096` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:62` | `BASE_N` | `4` | `INFRA / HEURISTIC` | — |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:370` | `N_SHARDS` | `256` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:371` | `EMPTY_SLOT` | `0xFFFFFFFFU` | `INFRA / HEURISTIC` | — |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:472` | `K0` | `21` | `INFRA / HEURISTIC` | — |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:473` | `N_SHARDS` | `256` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:503` | `MAX_HIST` | `4096` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:673` | `N_SHARDS` | `256` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:2072` | `N_SHARDS` | `256` | `INFRA` | — |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:3177` | `VCAP` | `16384` | `INFRA / HEURISTIC` | — |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:3343` | `K_END` | `21` | `INFRA / HEURISTIC` | — |
| `src/carina/cpp/include/carina/common.hpp:412` | `MAX_RAW_EXP` | `64` | `INFRA` | — |
| `src/carina/cpp/include/carina/common.hpp:504` | `block` | `16` | `INFRA` | one 16-byte base vector |
| `src/carina/cpp/include/carina/packed_runs.hpp:18` | `kRunLimit` | `65000u` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/packed_runs.hpp:163` | `slack` | `64` | `INFRA` | full-block stores |
| `src/carina/cpp/include/carina/v10/alignment.hpp:120` | `MIS` | `-8` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/alignment.hpp:121` | `GO` | `-10` | `AUDITED / SEE SEC 2` | first gap base cost |
| `src/carina/cpp/include/carina/v10/alignment.hpp:122` | `GE` | `-2` | `AUDITED / SEE SEC 2` | each additional gap base cost |
| `src/carina/cpp/include/carina/v10/alignment.hpp:187` | `step` | `2 - PolGotohScratch::GE` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/alignment.hpp:222` | `NEG` | `-100000000` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:85` | `kScaleStep` | `8` | `INFRA` | runtime only: epsilon divisor per phase |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:218` | `kNat` | `67108864.0` | `AUDITED / SEE SEC 2` | fixed-point resolution of one nat (2^26) |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:219` | `kFar` | `Wide(1) << 120` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:694` | `kAny` | `1 << 30` | `AUDITED / SEE SEC 2` | walks that may use an overlap, or start or end somewhere |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:727` | `kTieMask` | `65535` | `INFRA` | ties are broken below 0.001 nat |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:772` | `kNoLimit` | `1 << 24` | `AUDITED / SEE SEC 2` | more than any genome repeats a sequence; keeps sums in range |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1066` | `kShortest` | `1e-6` | `DERIVED / DOMAIN` | a unitig is longer than its overlaps; guards the logarithm only |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1067` | `kApart` | `1, kInStep = 2` | `AUDITED / SEE SEC 2` | chimeras: do the two unitigs they connect share sequence at that place? |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1182` | `kSame` | `1.0 / 64.0` | `AUDITED / SEE SEC 2` | of a read length: ways that arrive so close to each other are one |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:13` | `width` | `64` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:143` | `block` | `6` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:144` | `mask` | `(1 << block) - 1` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp:25` | `IO_BUF_BYTES` | `1u << 20` | `INFRA` | 1 MiB stdio buffer for streaming I/O |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp:26` | `FASTA_LINE_WIDTH` | `80u` | `INFRA` | Standard 80-column FASTA wrap width |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:31` | `kTipMargin` | `40` | `AUDITED / SEE SEC 2` | runs at either end of an alignment that do not count (as many as the extension may add in error) |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:32` | `kMinReads` | `6` | `AUDITED / SEE SEC 2` | over a place at which copies are told apart |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:45` | `kWeightScale` | `1ULL << 24` | `AUDITED / SEE SEC 2` | fixed-point 1/occ scale |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:94` | `kBkt` | `256` | `INFRA` | radix partition buckets (fits in L1) |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:278` | `kBlock` | `32` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:327` | `kXdrop` | `54` | `AUDITED / SEE SEC 2` | an alignment ends where it loses more points |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:336` | `kSure` | `64` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:543` | `kMaxBand` | `128` | `INFRA` | max DP half-band width (matches caller cap) |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:598` | `kMaxDpChunk` | `1200` | `INFRA` | per-step banded X-drop extension window |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:599` | `kBand` | `36` | `INFRA` | X-drop half-band width |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:668` | `kMaxChainGap` | `12000` | `AUDITED / SEE SEC 2` | max span between consecutive PSV anchors |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:757` | `kLookback` | `32` | `AUDITED / SEE SEC 2` | anchor chaining DP lookback window |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:961` | `kNoBase` | `255u` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:977` | `kLength` | `4u` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1219` | `kStride` | `256` | `AUDITED / SEE SEC 2` | of the places taken for that |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1755` | `kTileSize` | `2000` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1778` | `kBatchReads` | `32768u` | `INFRA` | deterministic bounded-RAM output batch |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1811` | `kLearnRuns` | `1ULL << 20` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1984` | `kShortest` | `350` | `AUDITED / SEE SEC 2` | runs of an alignment |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:47` | `kMinK` | `15` | `AUDITED / SEE SEC 2` | minimum odd K for unique short-read anchoring |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:48` | `kCollisionTarget` | `1e-4` | `AUDITED / SEE SEC 2` | pairwise random-collision probability target |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:49` | `kSurvLogBudget` | `0.75` | `DERIVED / DOMAIN` | -ln(exp(-0.75)) survival budget across a K-mer |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:50` | `kApproxCov` | `30.0` | `AUDITED / SEE SEC 2` | nominal diploid coverage scale for G estimate |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:51` | `kMinGenome` | `1e6` | `AUDITED / SEE SEC 2` | baseline effective genome size for collision bound |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:52` | `kEpsFloor` | `1e-6` | `AUDITED / SEE SEC 2` | numerical floor preventing division by zero |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:71` | `kRefCorpusBases` | `10000000ULL` | `AUDITED / SEE SEC 2` | 10 Mb RLE corpus scale anchor |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:72` | `kMinW` | `17` | `AUDITED / SEE SEC 2` | dense window for small corpora |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:73` | `kMaxW` | `71` | `AUDITED / SEE SEC 2` | compact window ceiling for 3.1 Gb WGS |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:74` | `kWSlope` | `13.0` | `AUDITED / SEE SEC 2` | window growth per decade of corpus size |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:75` | `kErrWBudget` | `0.45` | `AUDITED / SEE SEC 2` | inverse-error window scale for noisy reads |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:96` | `kBlockSlots` | `32` | `INFRA` | 32 * 2 bytes = 64-byte cache line |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:97` | `kSlotMask` | `kBlockSlots - 1` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:114` | `kSatMax` | `65535u` | `INFRA` | uint16_t saturation sentinel |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:127` | `kMinBlocks` | `4096` | `INFRA` | 256 KB minimum sketch size |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:314` | `kExactCutoff` | `50000000ULL` | `DERIVED / DOMAIN` | exact every-k-mer sketch below 50 Mb RLE |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:337` | `N_SHARDS` | `64` | `INFRA` | 64 parallel disk-spilled index shards |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:338` | `N_SUB_BITS` | `12` | `INFRA` | 4096 radix buckets per shard for O(1) lookup |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:339` | `N_SUB` | `1ULL << N_SUB_BITS` | `INFRA` | radix sub-bucket count (2^N_SUB_BITS) |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:552` | `batch_size` | `64` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:597` | `kStackCap` | `132` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:714` | `kHistLen` | `65536` | `INFRA` | matches full uint16_t CMS counter range |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:803` | `kFlushBuf` | `2048` | `INFRA` | per-shard write batch buffer size |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:854` | `kMinLowCopyOcc` | `4ULL` | `AUDITED / SEE SEC 2` | ignore occ=2..3 shared random error k-mers on ultra-deep replicons |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:855` | `kLowCopyFracDen` | `16ULL` | `AUDITED / SEE SEC 2` | <1/16 (6.25%) solid occ>=4 low-copy seeds (ignores ~3% 1-SNP error cluster while protecting >=800 bp unique fl |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:877` | `kRadix` | `256` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:998` | `kPiece` | `1 << 20` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:67` | `kCgroupUnlimitedSentinel` | `1ULL << 60` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:212` | `kSpecK` | `21` | `INFRA` | canonical HPC k-mer length (42 bits) |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:213` | `kMinLongReadBp` | `605u` | `DERIVED / DOMAIN` | minimum contiguous ACGT span for long-read routing |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:214` | `kMinLongReadRle` | `250u` | `DERIVED / DOMAIN` | minimum RLE length matching v10 read floor |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:215` | `kSpecMask` | `(1ULL << 42) - 1ULL` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:216` | `kSubsampleMask` | `255ULL` | `INFRA` | default deterministic 1/256 hash subsample |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:217` | `kFlushRawCount` | `1ULL << 22` | `INFRA` | initial flush threshold (4M occs = 32 MiB) |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:218` | `kMinModeCov` | `4` | `DERIVED / DOMAIN` | skip c <= 3 error tail when finding solid peak |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:219` | `kMinSampUniq` | `16ULL` | `DERIVED / DOMAIN` | min distinct sampled k-mers before fallback |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:220` | `kTinyStoreRle` | `65536ULL` | `DERIVED / DOMAIN` | use exact stride=1 below 64k RLE tokens |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:221` | `kTinyRetryRle` | `1000000ULL` | `INFRA` | retry exact stride=1 if <16 distinct under 1M RLE |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:222` | `kMinEpsHpc` | `1e-5` | `DERIVED / DOMAIN` | numeric lower bound matching polish.hpp |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:223` | `kMaxEpsHpc` | `0.25` | `DERIVED / DOMAIN` | numeric upper bound matching polish.hpp |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:224` | `kDefaultEpsHpc` | `0.004` | `DERIVED / DOMAIN` | fallback when spectrum has < kMinSampUniq keys |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:225` | `kNoPeakEpsHpc` | `0.05` | `DERIVED / DOMAIN` | fallback when no solid peak exists at c >= 4 |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:226` | `kMaxSpecThreads` | `32` | `INFRA` | cap parallel spectrum workers (~1 GiB peak raw buffers) |
| `src/carina/cpp/include/carina/v10/length_law.hpp:15` | `kRepeats` | `5` | `AUDITED / SEE SEC 2` | classes of places by the tandem repeat there: none of 8 runs or more, of up to 15, 31, 63, or longer |
| `src/carina/cpp/include/carina/v10/length_law.hpp:16` | `kSteps` | `8` | `AUDITED / SEE SEC 2` | classes of steps: 1 run, 2 or 3, 4 to 7, and so on |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:282` | `kMatchLlr` | `0.788` | `DERIVED / DOMAIN` | log(0.99 / 0.45) approx base-3 match score |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:283` | `kDiffLlr` | `1.609` | `DERIVED / DOMAIN` | -log(0.20) mismatch/indel penalty |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:284` | `kResidAlpha` | `0.05` | `DERIVED / DOMAIN` | residual-error tail threshold for exact 0-mismatch check |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:285` | `kProtTol` | `60` | `AUDITED / SEE SEC 2` | protrusion tolerance (RLE tokens) for containment |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:320` | `kRejected` | `1, kAlong = 2` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:344` | `kOvlShards` | `16` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:361` | `kShortMinOvl` | `150` | `DERIVED / DOMAIN` | minimum exact-0-diff dead-end bridge overlap (RLE) |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:362` | `kShortMaxOvl` | `300` | `AUDITED / SEE SEC 2` | upper bound (already covered by main overlap discovery) |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:363` | `kShortEndWin` | `350` | `AUDITED / SEE SEC 2` | terminal RLE window scanned for dead-end anchors |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:379` | `kFlushVote` | `4096, kFlushCont = 2048, kFlushDov = 2048, kFlushList = 8192` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1034` | `kDiagMaxContRescuePasses` | `64` | `INFRA` | diagnostic guard only; breaks on n_new == 0 |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1103` | `kSpanTriFuzz` | `16` | `AUDITED / SEE SEC 2` | RLE end-clip slack (<< 171 bp alpha-sat monomer ~128 RLE) |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1321` | `kDeadW` | `19` | `AUDITED / SEE SEC 2` | local minimizer window for dead-end terminal slices |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1388` | `kMaxDeadKeyOcc` | `8` | `AUDITED / SEE SEC 2` | skip repetitive dead-end tips |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:116` | `kOneMinusEps` | `1.0 - 1e-6` | `DERIVED / DOMAIN` | numerical guard preventing log(0) |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:254` | `kFieldScale` | `16.0` | `AUDITED / SEE SEC 2` | smooth saturation in nats (e^16 ~ 8.9e6 odds) |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:255` | `kCouplingScale` | `16.0` | `DERIVED / DOMAIN` | matches kFieldScale (~19-hop BP reach at \|b\| >= 8*ln(2)) |
| `src/carina/cpp/include/carina/v10/polish.hpp:54` | `kLocK` | `19` | `INFRA` | exact local seed length (38 bits) |
| `src/carina/cpp/include/carina/v10/polish.hpp:62` | `kStep` | `7` | `AUDITED / SEE SEC 2` | sparse local sampling stride inside anchored window |
| `src/carina/cpp/include/carina/v10/polish.hpp:245` | `kWUnit` | `16u` | `AUDITED / SEE SEC 2` | a vote in fixed point |
| `src/carina/cpp/include/carina/v10/polish.hpp:246` | `kMaxInsRle` | `128u` | `AUDITED / SEE SEC 2` | max inserted RLE token length |
| `src/carina/cpp/include/carina/v10/polish.hpp:247` | `kEnough` | `kConsensus * kWUnit` | `DERIVED` | minimum fixed-point read votes to apply a polish edit |
| `src/carina/cpp/include/carina/v10/polish.hpp:248` | `kConfirmed` | `2u` | `AUDITED / SEE SEC 2` | a read, and another one that confirms it: so many must show the end of a contig |
| `src/carina/cpp/include/carina/v10/polish_ranges.hpp:19` | `kVoteTile` | `uint32_t{1} << std::numeric_limits<uint16_t>::digits` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/polish_ranges.hpp:20` | `kCovShift` | `4u` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/read_breaks.hpp:109` | `kOctaves` | `32` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:22` | `word_length` | `31` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:76` | `shard_bits` | `6` | `INFRA` | one shard per bit of a machine word |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:77` | `shards` | `size_t{1} << shard_bits` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:78` | `width` | `64 - shard_bits` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:79` | `shard_mask` | `(uint64_t{1} << width) - 1` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:84` | `per_line` | `64 / sizeof(uint64_t)` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:89` | `bytes_per_entry` | `sizeof(uint64_t) + 2 * sizeof(Group) / per_line` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:95` | `alone` | `uint64_t{1} << 63` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:192` | `starts` | `size_t{1} << 7` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:124` | `kWitness` | `31` | `DERIVED / DOMAIN` | reads confirm a sequence by words of so many bases |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:129` | `kMask` | `(1ULL << (2 * kWitness)) - 1ULL` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:149` | `kPiece` | `1 << 20` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:26` | `kBeside` | `3` | `AUDITED / SEE SEC 2` | bases on either side that matter |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:27` | `kBases` | `1u << (2 * (2 * kBeside + 1)), kGaps = 1u << (2 * 2 * kBeside)` | `AUDITED / SEE SEC 2` | contexts of a base, and of a gap |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:28` | `kLost` | `4` | `AUDITED / SEE SEC 2` | after the four bases it is read as |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:34` | `kUnit` | `1048576.0` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:126` | `kWide` | `32` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/read_placements.hpp:26` | `kOtherBase` | `5.0f` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/read_placements.hpp:65` | `kFurther` | `0.25f` | `AUDITED / SEE SEC 2` | nats for every other one |
| `src/carina/cpp/include/carina/v10/read_support.hpp:30` | `kWordsPerBlock` | `8` | `INFRA` | 8 * 8 bytes = 64-byte cache line (256 2-bit slots) |
| `src/carina/cpp/include/carina/v10/read_support.hpp:31` | `kSlotsPerBlock` | `256u` | `INFRA` | 2-bit counters per cache line |
| `src/carina/cpp/include/carina/v10/read_support.hpp:43` | `kMinBlocks` | `16384` | `INFRA` | 1 MiB minimum filter size |
| `src/carina/cpp/include/carina/v10/read_support.hpp:130` | `kK` | `31` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/read_support.hpp:131` | `kMask` | `(1ULL << 62) - 1ULL` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/read_support.hpp:132` | `kMaxBytes` | `(size_t)8ULL << 30` | `AUDITED / SEE SEC 2` | memory ceiling for multi-gigabase genomes |
| `src/carina/cpp/include/carina/v10/read_support.hpp:149` | `batch` | `64` | `INFRA` | 512 bytes of thread-local staging |
| `src/carina/cpp/include/carina/v10/run_length.hpp:22` | `kPairs` | `2` | `AUDITED / SEE SEC 2` | A or T, C or G |
| `src/carina/cpp/include/carina/v10/run_length.hpp:23` | `kRows` | `256` | `AUDITED / SEE SEC 2` | lengths from here on share their frequencies |
| `src/carina/cpp/include/carina/v10/run_length.hpp:24` | `kShift` | `63` | `INFRA` | larger differences count as this one |
| `src/carina/cpp/include/carina/v10/run_length.hpp:25` | `kCols` | `2 * kShift + 1` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/run_length.hpp:26` | `kRead` | `16u` | `AUDITED / SEE SEC 2` | votes come in sixteenths of a read |
| `src/carina/cpp/include/carina/v10/run_length.hpp:50` | `kUnit` | `1048576.0` | `AUDITED / SEE SEC 2` | one nat in fixed point: sums do not depend on their order |
| `src/carina/cpp/include/carina/v10/run_length.hpp:113` | `kBlock` | `1ULL << 16` | `INFRA` | runs that one thread takes at a time |
| `src/carina/cpp/include/carina/v10/same_place.hpp:78` | `kUnits` | `4096.0` | `AUDITED / SEE SEC 2` | of one nat: sums of whole numbers do not depend on their order |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:76` | `kLongest` | `22` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:160` | `kKinds` | `2` | `AUDITED / SEE SEC 2` | long reads and short ones |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:219` | `kStray` | `1e-3` | `AUDITED / SEE SEC 2` | of the reads one in so many is not from here, and shows anything |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:220` | `kMostVersions` | `8` | `AUDITED / SEE SEC 2` | of every kind of reads, beside the present one |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:330` | `kWhole` | `16` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:464` | `kBeside` | `3` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/site_law.hpp:60` | `kMostNats` | `99` | `AUDITED / SEE SEC 2` | more evidence tells no more |
| `src/carina/cpp/include/carina/v10/site_law.hpp:66` | `kRuns` | `32` | `AUDITED / SEE SEC 2` | longer ones count as these |
| `src/carina/cpp/include/carina/v10/site_law.hpp:67` | `kKinds` | `2 * (size_t)kRuns` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/site_law.hpp:277` | `kFewReads` | `64` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/site_law.hpp:295` | `kOrders` | `5.0` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/splice_layout.hpp:143` | `kProbeLens` | `{49, 31, 19}` | `DERIVED / DOMAIN` | descending exact anchor lengths |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:257` | `kHapmerStride` | `4.0` | `AUDITED / SEE SEC 2` | matches step=4 in count_seq_dual |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:1139` | `kModalityShrink` | `64.0` | `DERIVED / DOMAIN` | 4 * kCouplingScale; preserves exact 0.25*w on small weights |
| `src/carina/cpp/include/carina/v10/types.hpp:113` | `kResidualEps` | `0.0005` | `AUDITED / SEE SEC 2` | errors that correction left in the reads and the estimated rate does not show |
| `src/carina/cpp/include/carina/v10/types.hpp:142` | `BIN_MAGIC` | `0x43563130u` | `AUDITED / SEE SEC 2` | "CV10" |
| `src/carina/cpp/include/carina/v10/types.hpp:143` | `BIN_VERSION` | `6u` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/types.hpp:315` | `kConsensus` | `3u` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:43` | `GZ_BUF_BYTES` | `1u << 20` | `INFRA` | 1 MiB zlib decompression buffer |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:1238` | `INVALID_PAIR` | `std::numeric_limits<uint64_t>::max()` | `INFRA` | sentinel value for unmapped Hi-C read pairs |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:44` | `LINE_BUF_BYTES` | `65536u` | `INFRA` | 64 KiB gz_readline scratch buffer |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:49` | `UL_MIN_K` | `19` | `INFRA / HEURISTIC` | Minimum odd HPC k-mer length for ONT error survival |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:50` | `UL_MAX_K` | `25` | `INFRA` | Maximum odd HPC k-mer length (50-bit exact key) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:51` | `UL_MINIMIZER_W` | `23` | `INFRA / HEURISTIC` | HPC winnowing window size (~2/(W+1) = 1/12 density) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:52` | `UL_SPACE_MULT` | `4ULL` | `DERIVED / DOMAIN` | Collision-free ratio 2*3^(K-1) >= 4 * total_hpc_bp |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:53` | `UL_MAX_OCC` | `2u` | `INFRA / HEURISTIC` | Keep unique (1n/2n) and sister-arm (2-copy) anchors only |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:54` | `UL_NUM_SHARDS` | `64u` | `INFRA` | Parallel radix shards for minimizer index build |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:55` | `UL_BKT_BITS` | `10` | `INFRA` | 1024 lookup buckets per shard (65536 total) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:56` | `UL_BKTS_PER_SHARD` | `1u << UL_BKT_BITS` | `INFRA` | Derived power-of-two bucket count per shard |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:57` | `UL_SHARD_SHIFT` | `58` | `INFRA` | Top 6 bits of 64-bit bijective hash select shard |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:58` | `UL_BKT_SHIFT` | `48` | `INFRA` | Next 10 bits select bucket within shard |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:59` | `UL_CHAIN_LOOKBACK` | `64` | `INFRA / HEURISTIC` | Predecessor window in collinear DP chaining |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:60` | `UL_MAX_GAP_HPC` | `12000` | `INFRA / HEURISTIC` | Maximum HPC gap between chained minimizers |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:61` | `UL_MIN_DRIFT_HPC` | `256` | `INFRA / HEURISTIC` | Minimum allowed \|dq - dt\| indel slack |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:62` | `UL_DRIFT_DENOM` | `4` | `INFRA / HEURISTIC` | Fractional indel slack max(dq, dt) / 4 |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:63` | `UL_GAP_PENALTY` | `1.0 / 16.0` | `DERIVED / DOMAIN` | Linear drift penalty per HPC bp (exact power of two) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:64` | `UL_MIN_CHAIN_HITS` | `4` | `INFRA / HEURISTIC` | Minimum collinear minimizers per anchored span |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:65` | `UL_MIN_SPAN_HPC` | `300` | `INFRA / HEURISTIC` | Minimum HPC span length for an anchored unitig |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:66` | `UL_MIN_UNIQ_HITS` | `2` | `INFRA / HEURISTIC` | Minimum unique (occ==1) minimizers to call an anchor |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:67` | `UL_DOM_MULT` | `3` | `INFRA / HEURISTIC` | Strict dominance ratio best >= 3*second + 1 (matches Trio) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:68` | `UL_MAX_BRIDGE_HOPS` | `8` | `INFRA / HEURISTIC` | Maximum consecutive 2n/repeat unitigs bridged per vote |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:69` | `UL_LINK_TOL_MIN_HPC` | `2048` | `INFRA / HEURISTIC` | Minimum coordinate tolerance across a graph link |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:70` | `UL_LINK_TOL_DENOM` | `2` | `INFRA / HEURISTIC` | Fractional tolerance (tail + head + ovl) / 2 |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:71` | `UL_BATCH_READS` | `256u` | `INFRA` | Max reads per parallel UL mapping batch |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:72` | `UL_BATCH_BASES` | `32u << 20` | `INFRA` | Max bases (32 MiB) per parallel UL batch |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:75` | `HIC_K` | `31` | `INFRA` | Exact 62-bit canonical k-mer length (zero collisions) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:76` | `HIC_K_MASK` | `(1ULL << (2 * HIC_K)) - 1ULL` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:77` | `HIC_K_SHIFT` | `(HIC_K - 1) * 2` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:78` | `HIC_BKT_BITS` | `16` | `INFRA` | 65,536 sorted buckets matching TrioYakFilter layout |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:79` | `HIC_NUM_BKTS` | `1u << HIC_BKT_BITS` | `INFRA` | Derived power-of-two total bucket count (2^16) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:80` | `HIC_BKT_MASK` | `HIC_NUM_BKTS - 1ULL` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:81` | `HIC_NUM_SHARDS` | `64u` | `INFRA` | 64 parallel shards (1024 buckets per shard) |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:82` | `HIC_SHARD_BKT_SHIFT` | `10` | `INFRA` | bkt >> 10 -> shard in [0, 63] |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:83` | `HIC_SHARDS_PER_PASS` | `8u` | `INFRA` | Bounds peak build RAM on multi-Gb diploid genomes |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:84` | `HIC_MULTIPASS_BP` | `500000000ULL` | `INFRA` | Use 8-pass shard build above 500 Mb total unitigs |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:85` | `HIC_UNITIG_CHUNK_BP` | `1u << 20` | `INFRA` | 1 MiB chunk size for parallel k-mer extraction |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:86` | `HIC_BATCH_PAIRS` | `16384u` | `INFRA` | Read pairs per parallel Hi-C mapping batch |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:87` | `HIC_DOM_MIN` | `2` | `INFRA / HEURISTIC` | Min best hits when competing unique unitig hits exist |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:88` | `HIC_DOM_MULT` | `3` | `INFRA / HEURISTIC` | Strict dominance ratio best >= 3*second + 1 |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:958` | `OWNER_BITS` | `64u - (2u * HIC_K - HIC_BKT_BITS)` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:959` | `OWNER_MASK` | `(uint32_t{1} << OWNER_BITS) - 1u` | `INFRA` | — |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp:18` | `kAnchor` | `2000` | `AUDITED / SEE SEC 2` | — |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp:64` | `K` | `40` | `AUDITED / SEE SEC 2` | — |

## 4. Unnamed Numeric Literals per File (Excluding 0, 1, 2, 0.5, Comments, Strings, Preprocessor, and Table 3)

| File | Occurrences |
|---|---:|
| `src/carina/cpp/include/carina/allelic_contigs.hpp` | 4 |
| `src/carina/cpp/include/carina/carina_ext_store.hpp` | 144 |
| `src/carina/cpp/include/carina/carina_short_multik.hpp` | 410 |
| `src/carina/cpp/include/carina/common.hpp` | 75 |
| `src/carina/cpp/include/carina/packed_runs.hpp` | 67 |
| `src/carina/cpp/include/carina/parent_markers.hpp` | 4 |
| `src/carina/cpp/include/carina/v10/alignment.hpp` | 42 |
| `src/carina/cpp/include/carina/v10/aln_pieces.hpp` | 2 |
| `src/carina/cpp/include/carina/v10/base_quality.hpp` | 51 |
| `src/carina/cpp/include/carina/v10/contact_information.hpp` | 0 |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp` | 20 |
| `src/carina/cpp/include/carina/v10/edit_band.hpp` | 20 |
| `src/carina/cpp/include/carina/v10/edit_distance.hpp` | 56 |
| `src/carina/cpp/include/carina/v10/exit_paths.hpp` | 0 |
| `src/carina/cpp/include/carina/v10/first_reading.hpp` | 3 |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp` | 43 |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp` | 206 |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp` | 121 |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp` | 24 |
| `src/carina/cpp/include/carina/v10/length_law.hpp` | 1 |
| `src/carina/cpp/include/carina/v10/length_places.hpp` | 5 |
| `src/carina/cpp/include/carina/v10/origin.hpp` | 4 |
| `src/carina/cpp/include/carina/v10/overlap_law.hpp` | 7 |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp` | 95 |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp` | 12 |
| `src/carina/cpp/include/carina/v10/polish.hpp` | 35 |
| `src/carina/cpp/include/carina/v10/polish_ranges.hpp` | 12 |
| `src/carina/cpp/include/carina/v10/primary_walks.hpp` | 5 |
| `src/carina/cpp/include/carina/v10/read_breaks.hpp` | 12 |
| `src/carina/cpp/include/carina/v10/read_choice.hpp` | 20 |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp` | 28 |
| `src/carina/cpp/include/carina/v10/read_errors.hpp` | 39 |
| `src/carina/cpp/include/carina/v10/read_placements.hpp` | 7 |
| `src/carina/cpp/include/carina/v10/read_support.hpp` | 42 |
| `src/carina/cpp/include/carina/v10/run_length.hpp` | 6 |
| `src/carina/cpp/include/carina/v10/same_place.hpp` | 2 |
| `src/carina/cpp/include/carina/v10/share_law.hpp` | 2 |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp` | 47 |
| `src/carina/cpp/include/carina/v10/site_law.hpp` | 53 |
| `src/carina/cpp/include/carina/v10/splice_layout.hpp` | 25 |
| `src/carina/cpp/include/carina/v10/string_graph.hpp` | 88 |
| `src/carina/cpp/include/carina/v10/types.hpp` | 26 |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp` | 28 |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp` | 1 |
| `src/carina/cpp/src/main.cpp` | 13 |

*Total across 45 C++ source files: 1907.*
