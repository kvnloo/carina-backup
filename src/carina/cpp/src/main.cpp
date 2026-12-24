#include "carina/common.hpp"
#include "carina/em_regime.hpp"
#include "carina/short_sa_lcp.hpp"
#include "carina/carina_short_multik.hpp"
#include "carina/carina_ec_poa.hpp"
#include "carina/carina_phased_graph.hpp"
#include "carina/trio_hapmer.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/carina_ext_index.hpp"
#include "carina/carina_ext_ec_ovl.hpp"
#include "carina/carina_ext_graph.hpp"

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

using namespace carina;

static void write_contigs_fasta(const std::string& path, const std::vector<ContigOut>& contigs) {
    std::ofstream ofs(path);
    if (!ofs.is_open()) {
        std::cerr << "[ERROR] Cannot write " << path << "\n";
        std::exit(2);
    }
    for (const auto& c : contigs) {
        ofs << ">" << c.name << " len=" << c.seq.size()
            << " circ=" << (c.is_circular ? 1 : 0)
            << " dosage=" << c.dosage
            << " depth=" << std::fixed << std::setprecision(1) << c.mean_depth << "\n";
        const size_t W = 80;
        for (size_t p = 0; p < c.seq.size(); p += W) {
            ofs.write(c.seq.data() + p, std::min(W, c.seq.size() - p));
            ofs << "\n";
        }
    }
}

static std::vector<std::string> split_read_paths(const std::vector<std::string>& raw_list) {
    std::vector<std::string> out;
    for (const auto& item : raw_list) {
        std::stringstream ss(item);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (!tok.empty()) out.push_back(tok);
        }
    }
    return out;
}

struct PeekFileResult {
    bool ok = false;
    bool is_bam = false;
    size_t n_seen = 0;
    bool has_long = false;
};

static PeekFileResult peek_seq_file(const std::string& rp, size_t geom_span_bp) {
    PeekFileResult res;
    if (is_bam_file(rp)) {
        res.is_bam = true;
        res.ok = peek_bam_zlib(rp, geom_span_bp, res.n_seen, res.has_long);
        return res;
    }
    gzFile gz = gzopen(rp.c_str(), "rb");
    if (!gz) return res;
    gzbuffer(gz, 1 << 20);
    std::vector<char> buf(65536);
    std::string line, seq, plus, qual;
    bool file_has_long = false;
    size_t file_seen = 0;
    while (gz_readline(gz, line, buf)) {
        if (line.empty()) continue;
        if (line[0] == '@') {
            if (!gz_readline(gz, seq, buf)) break;
            if (!gz_readline(gz, plus, buf)) break;
            if (!gz_readline(gz, qual, buf)) break;
            if (seq.empty()) continue;
            ++file_seen;
            if (seq.size() >= geom_span_bp) {
                file_has_long = true;
                break;
            }
        } else if (line[0] == '>') {
            size_t slen = 0;
            while (gz_readline(gz, line, buf)) {
                if (line.empty()) continue;
                if (line[0] == '>') {
                    if (slen > 0) {
                        ++file_seen;
                        if (slen >= geom_span_bp) { file_has_long = true; break; }
                    }
                    slen = 0;
                } else {
                    slen += line.size();
                }
            }
            if (!file_has_long && slen > 0) {
                ++file_seen;
                if (slen >= geom_span_bp) file_has_long = true;
            }
            break;
        } else {
            gzclose(gz);
            return res;
        }
    }
    int gz_err = Z_OK;
    gzerror(gz, &gz_err);
    bool eof_bad = !file_has_long && (gzeof(gz) == 0 || (gz_err != Z_OK && gz_err != Z_STREAM_END));
    int cl = gzclose(gz);
    if (eof_bad || (!file_has_long && cl != Z_OK)) return res;
    res.ok = true;
    res.n_seen = file_seen;
    res.has_long = file_has_long;
    return res;
}

int main(int argc, char** argv) {
    std::vector<std::string> fq1_list;
    std::string fq2, out_fa, out_gfa, out_stats;
    std::string maternal_fq, paternal_fq, out_hap1, out_hap2, out_primary;
    std::string hap1_yak, hap2_yak, tmp_dir;
    bool force_ext_mem = false;
    int n_threads = 16;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if ((a == "--reads" || a == "-1") && i + 1 < argc) fq1_list.push_back(argv[++i]);
        else if ((a == "--reads2" || a == "-2") && i + 1 < argc) fq2 = argv[++i];
        else if ((a == "--out" || a == "-o") && i + 1 < argc) out_fa = argv[++i];
        else if (a == "--gfa" && i + 1 < argc) out_gfa = argv[++i];
        else if (a == "--stats" && i + 1 < argc) out_stats = argv[++i];
        else if (a == "--maternal" && i + 1 < argc) maternal_fq = argv[++i];
        else if (a == "--paternal" && i + 1 < argc) paternal_fq = argv[++i];
        else if ((a == "--out-hap1" || a == "--hap1") && i + 1 < argc) out_hap1 = argv[++i];
        else if ((a == "--out-hap2" || a == "--hap2") && i + 1 < argc) out_hap2 = argv[++i];
        else if (a == "--primary" && i + 1 < argc) out_primary = argv[++i];
        else if (a == "--hap1-yak" && i + 1 < argc) hap1_yak = argv[++i];
        else if (a == "--hap2-yak" && i + 1 < argc) hap2_yak = argv[++i];
        else if (a == "--tmp-dir" && i + 1 < argc) tmp_dir = argv[++i];
        else if (a == "--external-mem") force_ext_mem = true;
        else if ((a == "--threads" || a == "-t") && i + 1 < argc) n_threads = std::max(1, std::atoi(argv[++i]));
        else {
            std::cerr << "[ERROR] Unknown argument: " << a << "\n";
            return 2;
        }
    }
    auto read_paths = split_read_paths(fq1_list);
    if (read_paths.empty() || out_fa.empty()) {
        std::cerr << "Usage: carina_core --reads <fq1[.gz|.bam]> [--reads2 <fq2[.gz]>] "
                     "[--maternal <mat.fq.gz|.bam>] [--paternal <pat.fq.gz|.bam>] "
                     "[--hap1-yak <pat.yak> --hap2-yak <mat.yak>] "
                     "--out <out.fa> [--primary <pri.fa>] [--out-hap1|--hap1 <h1.fa>] [--out-hap2|--hap2 <h2.fa>] "
                     "[--gfa <out.gfa>] [--stats <out.json>] [--tmp-dir <dir>] [--external-mem] [--threads N]\n";
        return 2;
    }
    if (hap1_yak.empty() != hap2_yak.empty()) {
        std::cerr << "[ERROR] Both --hap1-yak and --hap2-yak must be supplied together for Trio .yak mode.\n";
        return 2;
    }
    const std::string fq1 = read_paths[0];

    omp_set_num_threads(n_threads);
    auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };

    // 0. Validate incompatible CLI option combinations before streaming peek
    const bool has_raw_parents = (!maternal_fq.empty() || !paternal_fq.empty());
    const bool use_ext_mem = force_ext_mem
                          || (!hap1_yak.empty() && !hap2_yak.empty())
                          || (read_paths.size() > 1);
    if (use_ext_mem && has_raw_parents) {
        std::cerr << "[ERROR] Cannot combine --maternal/--paternal with --external-mem or --hap1-yak/--hap2-yak.\n";
        return 2;
    }
    if (use_ext_mem && !fq2.empty()) {
        std::cerr << "[ERROR] --reads2 is not supported with the external-memory/Trio long-read engine.\n";
        return 2;
    }
    if (!use_ext_mem && !out_primary.empty()) {
        std::cerr << "[ERROR] --primary requires the external-memory long-read engine (--external-mem).\n";
        return 2;
    }

    // 1. Fast O(1)-RAM streaming geometric span & quality peek across ALL input files
    //    (supports FASTQ/FASTA/.gz and native BGZF BAM/uBAM with record-geometry validation)
    constexpr size_t GEOM_SPAN_BP = 605;
    bool any_bam = false;
    for (const auto& rp : read_paths) {
        if (is_bam_file(rp)) { any_bam = true; break; }
    }
    if (!any_bam && !fq2.empty() && is_bam_file(fq2)) any_bam = true;
    if (any_bam && (use_ext_mem || !fq2.empty())) {
        std::cerr << "[ERROR] BAM/uBAM input is only supported by the in-memory engine "
                     "(single --reads file without --reads2, --external-mem, or --hap1-yak/--hap2-yak).\n";
        return 2;
    }

    bool input_is_bam = any_bam;
    bool all_short_geom = true;
    bool any_file_short_only = false;
    std::string first_short_file;
    size_t peek_count = 0;

    for (const auto& rp : read_paths) {
        PeekFileResult pr = peek_seq_file(rp, GEOM_SPAN_BP);
        if (!pr.ok) {
            std::cerr << "[ERROR] Cannot open or corrupt/truncated input: " << rp << "\n";
            return 2;
        }
        peek_count += pr.n_seen;
        if (pr.has_long) {
            all_short_geom = false;
        } else if (pr.n_seen > 0) {
            any_file_short_only = true;
            if (first_short_file.empty()) first_short_file = rp;
        }
    }
    if (!fq2.empty()) {
        PeekFileResult pr2 = peek_seq_file(fq2, GEOM_SPAN_BP);
        if (!pr2.ok) {
            std::cerr << "[ERROR] Cannot open or corrupt/truncated paired-end input: " << fq2 << "\n";
            return 2;
        }
        if (pr2.has_long) {
            all_short_geom = false;
        }
        if ((peek_count == 0) != (pr2.n_seen == 0)) {
            std::cerr << "[ERROR] Paired-end input mismatch: one of --reads / --reads2 is empty "
                         "while the other is non-empty.\n";
            return 2;
        }
    }
    if (read_paths.size() > 1 && any_file_short_only) {
        std::cerr << "[ERROR] Multi-file --reads requires long-read (>= 605 bp) files; "
                     "short-read-only file rejected: " << first_short_file << "\n";
        return 2;
    }
    if (peek_count == 0) {
        if (!maternal_fq.empty()) {
            PeekFileResult mp = peek_seq_file(maternal_fq, GEOM_SPAN_BP);
            if (!mp.ok || mp.n_seen == 0) {
                std::cerr << "[ERROR] Cannot open, parse, or empty maternal input: " << maternal_fq << "\n";
                return 2;
            }
        }
        if (!paternal_fq.empty()) {
            PeekFileResult pp = peek_seq_file(paternal_fq, GEOM_SPAN_BP);
            if (!pp.ok || pp.n_seen == 0) {
                std::cerr << "[ERROR] Cannot open, parse, or empty paternal input: " << paternal_fq << "\n";
                return 2;
            }
        }
        if (!hap1_yak.empty() && !hap2_yak.empty()) {
            carina_ext::TrioYakFilter trio;
            if (!trio.load_trio_yaks(hap1_yak, hap2_yak)) {
                return 2;
            }
        }
        std::ofstream ofs(out_fa);
        if (!ofs.good()) return 2;
        if (!out_primary.empty()) { std::ofstream pfs(out_primary); if (!pfs.good()) return 2; }
        if (!out_hap1.empty())    { std::ofstream h1f(out_hap1);    if (!h1f.good()) return 2; }
        if (!out_hap2.empty())    { std::ofstream h2f(out_hap2);    if (!h2f.good()) return 2; }
        if (!out_gfa.empty() && !write_gfa1(out_gfa, {})) return 2;
        if (!out_stats.empty()) {
            std::ofstream sfs(out_stats);
            sfs << "{\n  \"mode\": \"empty\",\n  \"regimes_M\": 0,\n  \"n_contigs\": 0,\n  \"n_circular\": 0,\n  \"elapsed_s\": 0.0\n}\n";
            if (!sfs.good()) return 2;
        }
        return 0;
    }

    // -------------------------------------------------------------------------
    // Branch 1: Short-Read-Only Streams (< 605 bp) -> Iterative Multi-k + PE Threading
    // -------------------------------------------------------------------------
    if (all_short_geom) {
        if (input_is_bam) {
            std::cerr << "[ERROR] Short-read BAM input is not supported; supply long-read BAM/uBAM or short-read FASTQ.\n";
            return 2;
        }
        if (force_ext_mem || !hap1_yak.empty()) {
            std::cerr << "[ERROR] --external-mem and Trio .yak options require long reads (>= 605 bp).\n";
            return 2;
        }
        if (!maternal_fq.empty() || !paternal_fq.empty()) {
            std::cerr << "[ERROR] Trio/duo hap-mer phasing requires long-read proband input; short-read child with parents is not supported.\n";
            return 2;
        }
        if (read_paths.size() > 1) {
            std::cerr << "[ERROR] Short-read engine expects a single --reads file (with optional --reads2).\n";
            return 2;
        }
        if (!out_primary.empty()) {
            std::cerr << "[ERROR] --primary is only supported in external-memory long-read mode (--external-mem).\n";
            return 2;
        }
        int rc = carina_short::assemble_short_multik(fq1, fq2, out_fa, out_gfa, out_stats, n_threads);
        if (rc == 0 && (!out_hap1.empty() || !out_hap2.empty())) {
            std::vector<std::pair<std::string, std::string>> c_raw;
            if (read_fastq_file(out_fa, c_raw)) {
                std::vector<ContigOut> c_out;
                for (size_t i = 0; i < c_raw.size(); ++i) {
                    ContigOut co; co.name = "ctg_" + std::to_string(i + 1); co.seq = std::move(c_raw[i].first);
                    c_out.push_back(std::move(co));
                }
                TrioHapmerIndex empty_idx;
                auto dip_s = partition_diploid_haplotypes(c_out, empty_idx);
                if (!out_hap1.empty()) write_contigs_fasta(out_hap1, dip_s.hap1);
                if (!out_hap2.empty()) write_contigs_fasta(out_hap2, dip_s.hap2);
            }
        }
        return rc;
    }

    // -------------------------------------------------------------------------
    // Branch 2A: External-Memory Sharded Long-Read Engine
    // -------------------------------------------------------------------------
    if (use_ext_mem) {
        bool created_tmp = false;
        if (tmp_dir.empty()) {
            tmp_dir = out_fa + ".carina_tmp." + std::to_string((long)::getpid());
            created_tmp = true;
        }
        std::error_code dir_ec;
        std::filesystem::create_directories(tmp_dir, dir_ec);
        if (dir_ec) {
            std::cerr << "[ERROR] Cannot create temp directory: " << tmp_dir << "\n";
            return 2;
        }
        auto cleanup_tmp = [&]() {
            if (created_tmp) {
                std::error_code ec;
                std::filesystem::remove_all(tmp_dir, ec);
            }
        };

        carina_ext::PackedReadStore raw_store;
        RegimeMixture raw_mix;
        if (!carina_ext::stream_load_packed_reads(read_paths, tmp_dir + "/raw_reads.2bit", raw_store, raw_mix, n_threads)) {
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }
        if (raw_store.empty()) {
            raw_store.close_mapping();
            std::ofstream ofs(out_fa);
            if (!ofs.good()) { cleanup_tmp(); return 2; }
            if (!out_gfa.empty()) write_gfa1(out_gfa, {});
            cleanup_tmp();
            return 0;
        }
        uint64_t n_long_rle = 0;
        for (const auto& m : raw_store.meta) if (m.rle_len >= 250) ++n_long_rle;
        if (n_long_rle == 0) {
            std::cerr << "[ERROR] External-memory long-read engine received no reads >= 250 RLE bases.\n";
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }
        std::cerr << "[CARINA-EXT] Loaded " << raw_store.size() << " reads ("
                  << std::fixed << std::setprecision(2) << (raw_store.total_raw_bases / 1e9)
                  << " Gb raw, " << (raw_store.total_rle_bases / 1e9) << " Gb RLE) in "
                  << elapsed() << "s | EM+BIC regimes M=" << raw_mix.M << "\n";

        // Optional native parental Trio .yak hap-mer loading & read labeling
        carina_ext::TrioYakFilter trio;
        if (!hap1_yak.empty() && !hap2_yak.empty()) {
            if (!trio.load_trio_yaks(hap1_yak, hap2_yak)) {
                raw_store.close_mapping();
                cleanup_tmp();
                return 2;
            }
            const uint32_t Nr = (uint32_t)raw_store.size();
            uint64_t n_h1 = 0, n_h2 = 0;
            #pragma omp parallel num_threads(n_threads) reduction(+:n_h1, n_h2)
            {
                std::string s;
                #pragma omp for schedule(dynamic, 128)
                for (uint32_t i = 0; i < Nr; ++i) {
                    raw_store.decode_seq(i, s);
                    uint8_t lab = trio.classify_seq(s);
                    raw_store.meta[i].trio_hap = lab;
                    if (lab == 1) ++n_h1;
                    else if (lab == 2) ++n_h2;
                }
            }
            std::cerr << "[CARINA-TRIO] Labeled reads in " << elapsed() << "s: hap1=" << n_h1
                      << " hap2=" << n_h2 << " hom/ambig=" << (Nr - n_h1 - n_h2) << "\n";
        }

        // Clone raw 2-bit backing file for EC working store (preserving raw_store on disk for polishing)
        carina_ext::PackedReadStore ec_store;
        if (!raw_store.clone_to(tmp_dir + "/ec_init.2bit", ec_store, true)) {
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }
        raw_store.release_page_cache();

        // Stage B: External-Memory Sharded Haplotype-Aware Error Correction
        auto ec_st = carina_ext::ext_haplotype_ec(ec_store, raw_mix, tmp_dir, n_threads, 2);
        if (!ec_st.ok) {
            ec_store.close_mapping();
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }

        // Refresh Trio hap-mer labels on error-corrected reads (recovers reads whose raw errors masked a hap-mer)
        if (trio.active) {
            const uint32_t Nr = (uint32_t)ec_store.size();
            uint64_t n_h1 = 0, n_h2 = 0;
            #pragma omp parallel num_threads(n_threads) reduction(+:n_h1, n_h2)
            {
                std::string s;
                #pragma omp for schedule(dynamic, 128)
                for (uint32_t i = 0; i < Nr; ++i) {
                    ec_store.decode_seq(i, s);
                    auto [lab_all, lab_rle] = trio.classify_seq_dual(s, 11, 4);
                    ec_store.meta[i].trio_hap = lab_rle;
                    if (i < raw_store.size()) {
                        uint8_t rlab = raw_store.meta[i].trio_hap;
                        // Keep uncollapsed raw-read label if EC changed only long-homopolymer k-mers;
                        // upgrade unlabeled reads (or refresh reads with non-homopolymer evidence).
                        raw_store.meta[i].trio_hap = (lab_rle != 0) ? lab_rle : rlab;
                    }
                    if (lab_rle == 1) ++n_h1;
                    else if (lab_rle == 2) ++n_h2;
                }
            }
            std::cerr << "[CARINA-TRIO] Re-labeled EC reads in " << elapsed() << "s: hap1=" << n_h1
                      << " hap2=" << n_h2 << " hom/ambig=" << (Nr - n_h1 - n_h2) << "\n";
        }

        // Stage C: Overlap Discovery + Reciprocal Phasing + Parallel Myers String Graph
        auto ovl_res = carina_ext::ext_discover_overlaps(ec_store, tmp_dir, n_threads, ec_st.emp_eps_rle);
        if (!ovl_res.ok) {
            ec_store.close_mapping();
            raw_store.close_mapping();
            cleanup_tmp();
            return 2;
        }
        auto asm_out = carina_ext::ext_assemble_string_graph(ec_store, ovl_res, trio, n_threads);
        ec_store.close_mapping();

        // Stage D: Chunked Strand-Concordant Polishing ONCE on all_contigs, propagated to primary/hap1/hap2
        if (!asm_out.all_contigs.empty()) {
            std::vector<Hash128> orig_h(asm_out.all_contigs.size());
            for (size_t i = 0; i < asm_out.all_contigs.size(); ++i) orig_h[i] = carina_ext::fast_hash_seq128(asm_out.all_contigs[i].seq);
            std::vector<uint8_t> contig_hap;
            if (trio.active) {
                contig_hap.assign(asm_out.all_contigs.size(), 0);
                for (size_t i = 0; i < asm_out.all_contigs.size(); ++i) {
                    if (asm_out.all_contigs[i].dosage == 1) {
                        auto [c1, c2] = trio.count_seq(asm_out.all_contigs[i].seq, 4);
                        if (c1 >= 4 && c1 >= 10 * c2) contig_hap[i] = 1;
                        else if (c2 >= 4 && c2 >= 10 * c1) contig_hap[i] = 2;
                    }
                }
            }
            carina_ext::ext_polish_contigs_stream(asm_out.all_contigs, raw_store, n_threads, ec_st.emp_eps_rle, trio.active ? &contig_hap : nullptr);

            std::vector<std::pair<Hash128, size_t>> hmap(orig_h.size());
            for (size_t i = 0; i < orig_h.size(); ++i) hmap[i] = {orig_h[i], i};
            std::sort(hmap.begin(), hmap.end(), [](const auto& a, const auto& b) {
                if (!(a.first == b.first)) return a.first < b.first;
                return a.second < b.second;
            });
            auto sync_vec = [&](std::vector<ContigOut>& vec) {
                for (auto& c : vec) {
                    Hash128 ch = carina_ext::fast_hash_seq128(c.seq);
                    auto it = std::lower_bound(hmap.begin(), hmap.end(), ch,
                        [](const std::pair<Hash128, size_t>& p, const Hash128& k) { return p.first < k; });
                    if (it != hmap.end() && it->first == ch) {
                        c.seq = asm_out.all_contigs[it->second].seq;
                    }
                }
            };
            if (!out_primary.empty()) sync_vec(asm_out.primary_contigs);
            if (!out_hap1.empty())    sync_vec(asm_out.hap1_contigs);
            if (!out_hap2.empty())    sync_vec(asm_out.hap2_contigs);
        }
        raw_store.close_mapping();

        // Write FASTA, GFA v1.0, and JSON telemetry with strict I/O error checks
        bool write_ok = carina_ext::write_fasta_contigs(out_fa, asm_out.all_contigs);
        if (write_ok && !out_primary.empty()) write_ok = carina_ext::write_fasta_contigs(out_primary, asm_out.primary_contigs);
        if (write_ok && !out_hap1.empty())    write_ok = carina_ext::write_fasta_contigs(out_hap1, asm_out.hap1_contigs);
        if (write_ok && !out_hap2.empty())    write_ok = carina_ext::write_fasta_contigs(out_hap2, asm_out.hap2_contigs);
        if (write_ok && !out_gfa.empty())     write_ok = carina_ext::write_ext_gfa1(out_gfa, asm_out);
        if (!write_ok) {
            std::cerr << "[ERROR] Failed writing output assembly file(s)\n";
            cleanup_tmp();
            return 2;
        }

        double total_s = elapsed();
        if (!out_stats.empty()) {
            std::ofstream sfs(out_stats);
            sfs << std::fixed << std::setprecision(5);
            sfs << "{\n"
                << "  \"mode\": \"external_mem_sharded_wgs\",\n"
                << "  \"trio_mode\": \"" << (trio.active ? "full_trio" : "proband_only") << "\",\n"
                << "  \"regimes_M\": " << raw_mix.M << ",\n"
                << "  \"n_contigs\": " << asm_out.all_contigs.size() << ",\n"
                << "  \"n_primary\": " << asm_out.primary_contigs.size() << ",\n"
                << "  \"n_hap1\": " << asm_out.hap1_contigs.size() << ",\n"
                << "  \"n_hap2\": " << asm_out.hap2_contigs.size() << ",\n"
                << "  \"n_circular\": " << asm_out.n_circular << ",\n"
                << "  \"n_chimeras_cut\": " << ovl_res.n_chim_cut << ",\n"
                << "  \"n_cross_hap_cut\": " << ovl_res.n_cross_cut << ",\n"
                << "  \"elapsed_s\": " << total_s << "\n"
                << "}\n";
            sfs.flush();
            if (!sfs.good()) {
                std::cerr << "[ERROR] Failed writing stats JSON: " << out_stats << "\n";
                cleanup_tmp();
                return 2;
            }
        }
        cleanup_tmp();
        std::cerr << "[CARINA-EXT] Done in " << std::setprecision(2) << total_s
                  << "s | contigs=" << asm_out.all_contigs.size()
                  << " pri=" << asm_out.primary_contigs.size()
                  << " h1=" << asm_out.hap1_contigs.size()
                  << " h2=" << asm_out.hap2_contigs.size()
                  << " circular=" << asm_out.n_circular << "\n";
        return 0;
    }


    if (!out_primary.empty()) {
        std::cerr << "[ERROR] --primary requires the external-memory long-read engine (--external-mem).\n";
        return 2;
    }
    // -------------------------------------------------------------------------
    // Branch 2: Long-Read, Trio/Duo Phased & Unlabeled Hybrid Streams
    //   Stage A: Canonical load + Unsupervised EM+BIC Regime Mixture (zero flags)
    //   Stage A2: Optional Exact Trio/Duo Canonical k=31 Hap-Mer Spectrum (0/1/2 parents)
    //   Stage B: 2-Round Haplotype-Aware Read Error Correction (Windowed DAG POA)
    //   Stage C: Containment-First High-Depth Phased String Graph + Trio/Duo Locking
    //   Stage D: Haplotype-Partitioned Windowed DAG POA Contig Polishing + Hap1/Hap2 Output
    // -------------------------------------------------------------------------
    auto raw_reads = load_canonical_reads(fq1, fq2);
    if (raw_reads.empty()) {
        std::ofstream ofs(out_fa);
        if (!out_hap1.empty()) { std::ofstream h1(out_hap1); }
        if (!out_hap2.empty()) { std::ofstream h2(out_hap2); }
        if (!out_gfa.empty()) write_gfa1(out_gfa, {});
        return 0;
    }

    RegimeMixture raw_mix = fit_regime_mixture(raw_reads);
    std::cerr << "[CARINA] Loaded " << raw_reads.size() << " reads in " << std::fixed
              << std::setprecision(2) << elapsed() << "s | EM+BIC regimes M=" << raw_mix.M << "\n";
    for (const auto& rp : raw_mix.regimes) {
        std::cerr << "  Regime " << rp.id << ": n=" << rp.count
                  << " meanL=" << std::setprecision(0) << rp.mean_len
                  << " meanQ=" << std::setprecision(1) << rp.mean_q
                  << " short_geom=" << (rp.is_short ? 1 : 0) << "\n";
    }

    // Stage A2: Exact Trio/Duo Canonical k=31 Hap-Mer Index (when 1 or 2 parents supplied)
    TrioHapmerIndex hapmer_idx = build_trio_hapmer_index(raw_reads, maternal_fq, paternal_fq, n_threads);
    const char* trio_mode_str = "proband_only";
    if (hapmer_idx.mode == TrioMode::FULL_TRIO) trio_mode_str = "full_trio";
    else if (hapmer_idx.mode == TrioMode::DUO_MATERNAL) trio_mode_str = "duo_maternal";
    else if (hapmer_idx.mode == TrioMode::DUO_PATERNAL) trio_mode_str = "duo_paternal";
    if (hapmer_idx.mode != TrioMode::NONE) {
        std::cerr << "[CARINA-TRIO] Mode=" << trio_mode_str
                  << " (" << std::setprecision(2) << elapsed() << "s)"
                  << " | pat_hapmers=" << hapmer_idx.n_pat_hapmers
                  << " mat_hapmers=" << hapmer_idx.n_mat_hapmers
                  << " | pat_thr=[" << hapmer_idx.pat_thr.c_min << "," << hapmer_idx.pat_thr.c_max << "]"
                  << " mat_thr=[" << hapmer_idx.mat_thr.c_min << "," << hapmer_idx.mat_thr.c_max << "]\n";
    }

    // Separate short & long indices strictly by geometric EM regime (is_short = mean_len < 1.8 * randstrobe_span;
    // zero error-rate cutoff!) and log any < 400 bp long-regime fragments below overlap length explicitly.
    std::vector<int> short_idx, long_idx;
    size_t n_below_ovl = 0;
    for (int i = 0; i < (int)raw_reads.size(); ++i) {
        const auto& rp = raw_mix.regimes[raw_reads[i].regime];
        if (rp.is_short) {
            short_idx.push_back(i);
        } else if (raw_reads[i].seq.size() >= 400) {
            long_idx.push_back(i);
        } else {
            ++n_below_ovl;
        }
    }
    if (n_below_ovl > 0) {
        std::cerr << "[CARINA] Skipped " << n_below_ovl
                  << " short fragments (< 400 bp) below long-read overlap length\n";
    }

    // Stage B: 2-Round Haplotype-Aware Windowed POA Read Error Correction on a working copy of ONLY long_idx
    // (Avoids copying millions of short Illumina reads in hybrid inputs, and prunes saturated ultra-deep raw_reads before Stage C!)
    std::vector<RawRead> ec_reads;
    ec_reads.reserve(long_idx.size());
    for (int ri : long_idx) ec_reads.push_back(raw_reads[ri]);
    RegimeMixture ec_mix = raw_mix;
    EcStats ec_st = correct_long_reads_poa(ec_reads, ec_mix, n_threads);
    std::cerr << "[CARINA] Read EC (" << std::setprecision(2) << elapsed() << "s): corrected="
              << ec_st.n_reads_corrected << " poly_r1=" << ec_st.poly_sites_r1 << " poly_r2=" << ec_st.poly_sites_r2 << "\n";

    // Build templates: super-reads from short regimes (if hybrid) + error-corrected long reads
    std::vector<Template> templates;
    std::vector<MateHyperedge> mate_edges;
    double est_ins_mean = 400.0, est_ins_std = 80.0;

    const size_t orig_n_raw = raw_reads.size();
    if (!short_idx.empty()) {
        auto sr = compress_short_reads_sa_lcp(raw_reads, short_idx, raw_mix, n_threads);
        est_ins_mean = sr.est_insert_mean;
        est_ins_std = sr.est_insert_std;
        int short_reg = raw_reads[short_idx[0]].regime;
        for (int idx_s : short_idx) {
            int rg = raw_reads[idx_s].regime;
            if (raw_mix.regimes[rg].eps_base < raw_mix.regimes[short_reg].eps_base) short_reg = rg;
        }
        for (auto& st : sr.super_reads) {
            st.regime = short_reg;
            if (!long_idx.empty() && st.seq.size() >= 400) {
                RawRead pr;
                pr.seq = st.seq;
                pr.regime = short_reg;
                pr.h = st.h;
                pr.flipped_canon = st.flipped_canon;
                raw_reads.push_back(std::move(pr));
            }
            templates.push_back(std::move(st));
        }
        mate_edges = std::move(sr.mate_edges);
    }

    std::vector<int> kept_ec;
    kept_ec.reserve(ec_reads.size());
    for (int k = 0; k < (int)ec_reads.size(); ++k) {
        if (ec_reads[k].seq.size() >= 400) kept_ec.push_back(k);
    }
    // Always compact raw_reads uniformly to retained long reads + appended hybrid Illumina super-reads
    // before Stage C overlaps (zero 50% retention discontinuity; raw <= 300 bp short reads are already compressed)!
    if (!kept_ec.empty()) {
        std::vector<uint8_t> keep_raw(raw_reads.size(), 0);
        for (int k : kept_ec) keep_raw[long_idx[k]] = 1;
        for (size_t i = orig_n_raw; i < raw_reads.size(); ++i) keep_raw[i] = 1;
        std::vector<RawRead> pruned_raw;
        pruned_raw.reserve((raw_reads.size() - orig_n_raw) + kept_ec.size());
        for (size_t i = 0; i < raw_reads.size(); ++i) {
            if (keep_raw[i]) pruned_raw.push_back(std::move(raw_reads[i]));
        }
        raw_reads.swap(pruned_raw);
    }
    size_t base_id = templates.size();
    templates.resize(base_id + kept_ec.size());
    #pragma omp parallel for num_threads(n_threads) schedule(static)
    for (int j = 0; j < (int)kept_ec.size(); ++j) {
        int k = kept_ec[j];
        Template tm;
        tm.seq = std::move(ec_reads[k].seq);
        tm.rle = rle_encode(tm.seq);
        tm.regime = ec_reads[k].regime;
        tm.err_rate = std::min(ec_mix.regimes[tm.regime].eps_base, 0.005);
        tm.rle_err_rate = std::min(ec_mix.regimes[tm.regime].eps_rle, 0.004);
        tm.hp_sigma = ec_mix.regimes[tm.regime].hp_sigma;
        tm.weight = 1.0;
        tm.support_reads = 1;
        tm.is_superread = false;
        tm.flipped_canon = ec_reads[k].flipped_canon;
        tm.h = ec_reads[k].h;
        templates[base_id + j] = std::move(tm);
    }
    ec_reads.clear();
    ec_reads.shrink_to_fit();
    for (int i = 0; i < (int)templates.size(); ++i) templates[i].id = i;

    // Stage C: Containment-First High-Depth Phased String Graph + Trio/Duo Hap-Mer Cross-Cutting
    auto [overlaps, phase] = carina_v02::discover_contained_overlaps_and_phase(templates, ec_mix, n_threads, 70);
    int n_trio_cuts = 0;
    std::vector<double> template_hap_llr;
    if (hapmer_idx.mode != TrioMode::NONE) {
        template_hap_llr = apply_trio_hapmer_phasing(templates, overlaps, phase, hapmer_idx, n_threads, n_trio_cuts);
        std::cerr << "[CARINA-TRIO] Applied hap-mer edge phasing: extra_cross_hap_cuts=" << n_trio_cuts << "\n";
    }

    std::array<int, 8> kh = {0};
    for (int k : phase.k_loc) if (k >= 1 && k < 8) kh[k]++;
    std::cerr << "[CARINA] Contained-Overlaps & Phasing (" << std::setprecision(2) << elapsed()
              << "s): ovls=" << overlaps.size()
              << " cross_cut=" << phase.n_cross_hap_cut
              << " chim=" << phase.n_chimeras_cut
              << " K=[1:" << kh[1] << ",2:" << kh[2] << ",3:" << kh[3] << ",4:" << kh[4] << "]\n";

    carina_v02::PhasedGraphOptions gopts;
    gopts.n_threads = n_threads;
    gopts.seed_sat_cap = 70;
    auto [contigs, gstats] = carina_v02::assemble_phased_string_graph(
        templates, overlaps, phase, mate_edges, est_ins_mean, est_ins_std, gopts,
        template_hap_llr.empty() ? nullptr : &template_hap_llr);

    std::cerr << "[CARINA] Phased String Graph (" << std::setprecision(2) << elapsed()
              << "s): active=" << gstats.n_active_templates
              << " non_cont=" << gstats.n_non_contained
              << " ctgs=" << gstats.n_final_contigs
              << " circ=" << gstats.n_circular << "\n";

    overlaps.clear(); overlaps.shrink_to_fit();
    templates.clear(); templates.shrink_to_fit();

    // Stage D: Haplotype-Partitioned Windowed DAG POA Contig Polishing using original raw_reads
    if (!contigs.empty()) {
        PolishPoaStats pst = polish_contigs_poa(contigs, raw_reads, raw_mix, n_threads, 2);
        std::cerr << "[CARINA] Windowed POA Polish (" << std::setprecision(2) << elapsed()
                  << "s): windows=" << pst.windows_polished << " changed=" << pst.bases_changed << "\n";
    }

    // Write deterministic combined FASTA & GFA v1.0
    write_contigs_fasta(out_fa, contigs);
    if (!out_gfa.empty()) write_gfa1(out_gfa, contigs);

    // Optional diploid haplotype-partitioned FASTAs (hap1 = paternal/H1, hap2 = maternal/H2)
    DiploidPartition dip;
    if (!out_hap1.empty() || !out_hap2.empty()) {
        dip = partition_diploid_haplotypes(contigs, hapmer_idx);
        if (!out_hap1.empty()) write_contigs_fasta(out_hap1, dip.hap1);
        if (!out_hap2.empty()) write_contigs_fasta(out_hap2, dip.hap2);
        std::cerr << "[CARINA] Diploid partition: hap1_ctgs=" << dip.hap1.size()
                  << " hap2_ctgs=" << dip.hap2.size()
                  << " (pat=" << dip.n_pat_assigned << ", mat=" << dip.n_mat_assigned
                  << ", hom_shared=" << dip.n_hom_shared << ")\n";
    }

    int final_circ = 0;
    for (const auto& c : contigs) if (c.is_circular) ++final_circ;
    double total_s = elapsed();
    if (!out_stats.empty()) {
        std::ofstream sfs(out_stats);
        sfs << std::fixed << std::setprecision(5);
        sfs << "{\n"
            << "  \"mode\": \"unified_ec_phased_graph_poa\",\n"
            << "  \"trio_mode\": \"" << trio_mode_str << "\",\n"
            << "  \"pat_hapmers\": " << hapmer_idx.n_pat_hapmers << ",\n"
            << "  \"mat_hapmers\": " << hapmer_idx.n_mat_hapmers << ",\n"
            << "  \"trio_cross_hap_cuts\": " << n_trio_cuts << ",\n"
            << "  \"hap1_contigs\": " << dip.hap1.size() << ",\n"
            << "  \"hap2_contigs\": " << dip.hap2.size() << ",\n"
            << "  \"hom_shared_contigs\": " << dip.n_hom_shared << ",\n"
            << "  \"regimes_M\": " << raw_mix.M << ",\n"
            << "  \"n_contigs\": " << contigs.size() << ",\n"
            << "  \"n_circular\": " << final_circ << ",\n"
            << "  \"n_chimeras_cut\": " << phase.n_chimeras_cut << ",\n"
            << "  \"elapsed_s\": " << total_s << ",\n"
            << "  \"regimes\": [\n";
        for (int m = 0; m < (int)raw_mix.regimes.size(); ++m) {
            const auto& rp = raw_mix.regimes[m];
            sfs << "    {\"id\": " << rp.id << ", \"count\": " << rp.count
                << ", \"mean_len\": " << std::setprecision(1) << rp.mean_len
                << ", \"mean_q\": " << rp.mean_q
                << ", \"eps_rle\": " << std::setprecision(5) << rp.eps_rle
                << ", \"phi_bb\": " << rp.phi_bb << "}"
                << (m + 1 < (int)raw_mix.regimes.size() ? "," : "") << "\n";
        }
        sfs << "  ]\n}\n";
    }
    std::cerr << "[CARINA] Done in " << std::setprecision(2) << total_s
              << "s | contigs=" << contigs.size() << " circular=" << final_circ << "\n";
    return 0;
}
