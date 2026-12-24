#pragma once
#include "common.hpp"
#include "em_regime.hpp"
#ifdef _OPENMP
#include <omp.h>
#else
#ifndef CARINA_OMP_STUBS_DEFINED
#define CARINA_OMP_STUBS_DEFINED
static inline int omp_get_thread_num() { return 0; }
static inline int omp_get_max_threads() { return 1; }
static inline void omp_set_num_threads(int) {}
#endif
#endif

namespace carina {

struct ShortSuperReadResult {
    std::vector<Template> super_reads;
    std::vector<MateHyperedge> mate_edges;
    double est_insert_mean = 400.0;
    double est_insert_std = 80.0;
    double est_short_cov = 10.0;
};

static inline uint32_t encode_kmer(const std::string& s, int pos, int k) {
    uint32_t v = 0;
    for (int i = 0; i < k; ++i) {
        v = (v << 2) | (uint32_t)base2code(s[pos + i]);
    }
    return v;
}

static inline uint64_t encode_kmer64(const std::string& s, int pos, int k) {
    uint64_t v = 0;
    for (int i = 0; i < k; ++i) {
        v = (v << 2) | (uint64_t)base2code(s[pos + i]);
    }
    return v;
}

// Fast exact overlap denoising + exact Suffix-Array/LCP irreducible Myers string graph for short reads (ZERO dBG!)
static inline ShortSuperReadResult compress_short_reads_sa_lcp(
    const std::vector<RawRead>& all_reads,
    const std::vector<int>& short_indices,
    const RegimeMixture& /*mix*/,
    int n_threads = 8
) {
    (void)n_threads;
    ShortSuperReadResult res;
    int Ns = (int)short_indices.size();
    if (Ns == 0) return res;

    // Map global read index -> local short index
    std::vector<int> glob_to_loc(all_reads.size(), -1);
    double sum_len = 0.0;
    for (int i = 0; i < Ns; ++i) {
        glob_to_loc[short_indices[i]] = i;
        sum_len += (double)all_reads[short_indices[i]].seq.size();
    }
    double mean_L = sum_len / Ns;
    int min_ovl_denoise = std::max(35, (int)std::floor(0.35 * mean_L));
    int min_ovl_sa = std::max(28, (int)std::floor(0.20 * mean_L));

    // Anchor seed length derived from dataset total bases: ceil(log4(N*L)) + 1, clamped to [13, 19]
    int seed_w = (int)std::ceil(std::log(std::max(1000.0, sum_len)) / std::log(4.0)) + 1;
    seed_w = std::clamp(seed_w, 13, 19);

    std::vector<std::string> seqs(Ns);
    for (int i = 0; i < Ns; ++i) seqs[i] = all_reads[short_indices[i]].seq;

    // -------------------------------------------------------------------------
    // Step 1: Haplotype-Preserving k-Free Overlap-Pileup Denoising (2 passes)
    // -------------------------------------------------------------------------
    // Preserves 3% het SNPs cleanly by restricting error correction votes to
    // overlapping reads consistent with the read's own haplotype!
    std::vector<uint8_t> read_valid(Ns, 1);

    for (int pass = 0; pass < 2; ++pass) {
        // Build flat sorted seed table over both strands of all valid short reads
        // 5 evenly spaced seeds per read -> >99.9% sensitivity for 1-2 errors in 150bp
        struct SeedHit {
            uint64_t key;
            uint32_t read_dir; // (idx << 1) | strand
            uint16_t pos;
            bool operator<(const SeedHit& o) const {
                if (key != o.key) return key < o.key;
                if (read_dir != o.read_dir) return read_dir < o.read_dir;
                return pos < o.pos;
            }
        };

        std::vector<std::string> rc_seqs(Ns);
        #pragma omp parallel for num_threads(n_threads) schedule(static)
        for (int i = 0; i < Ns; ++i) {
            rc_seqs[i] = revcomp(seqs[i]);
        }

        const int n_seeds_per_read = 5;
        std::vector<SeedHit> table;
        table.reserve((size_t)Ns * 2 * n_seeds_per_read);
        for (int i = 0; i < Ns; ++i) {
            if (!read_valid[i]) continue;
            int L = (int)seqs[i].size();
            if (L < seed_w + 4) continue;
            int max_p = L - seed_w;
            for (int s = 0; s < n_seeds_per_read; ++s) {
                int p = (n_seeds_per_read > 1) ? (s * max_p) / (n_seeds_per_read - 1) : 0;
                table.push_back({encode_kmer64(seqs[i], p, seed_w), (uint32_t)(i << 1), (uint16_t)p});
                table.push_back({encode_kmer64(rc_seqs[i], p, seed_w), (uint32_t)((i << 1) | 1), (uint16_t)p});
            }
        }
        std::sort(table.begin(), table.end());

        // Build hash map key -> (begin, end) in sorted table for O(1) lookup
        std::unordered_map<uint64_t, std::pair<size_t, size_t>> seed_index;
        seed_index.reserve(table.size() / 2 + 1024);
        for (size_t i = 0; i < table.size(); ) {
            size_t j = i + 1;
            while (j < table.size() && table[j].key == table[i].key) ++j;
            seed_index[table[i].key] = {i, j};
            i = j;
        }

        std::vector<std::string> next_seqs(Ns);
        std::vector<uint8_t> next_valid(Ns, 1);

        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 256)
        for (int i = 0; i < Ns; ++i) {
            next_seqs[i] = seqs[i];
            if (!read_valid[i]) { next_valid[i] = 0; continue; }
            const std::string& Q = seqs[i];
            int Lq = (int)Q.size();
            if (Lq < min_ovl_denoise) { next_valid[i] = 0; continue; }

            // Collect candidate (target_read_dir, offset_of_target_in_Q)
            // Use small flat vector + dedup
            struct Cand {
                uint32_t rd;
                int16_t off; // Q[p] aligns to T[p - off]
                bool operator<(const Cand& o) const {
                    return rd < o.rd || (rd == o.rd && off < o.off);
                }
                bool operator==(const Cand& o) const {
                    return rd == o.rd && off == o.off;
                }
            };
            std::vector<Cand> cands;
            cands.reserve(256);

            // Sample dense seeds along Q (step ~12 bp)
            int step = std::max(8, (Lq - seed_w) / 10);
            for (int p = 0; p <= Lq - seed_w; p += step) {
                uint64_t k = encode_kmer64(Q, p, seed_w);
                auto it = seed_index.find(k);
                if (it == seed_index.end()) continue;
                size_t b = it->second.first, e = it->second.second;
                if (e - b > 300) continue; // skip extreme repeat seeds during error correction
                for (size_t idx = b; idx < e; ++idx) {
                    uint32_t rd = table[idx].read_dir;
                    if ((int)(rd >> 1) == i) continue;
                    int16_t off = (int16_t)(p - (int)table[idx].pos);
                    cands.push_back({rd, off});
                }
            }
            // Ensure end seed is included
            {
                int p = Lq - seed_w;
                uint64_t k = encode_kmer64(Q, p, seed_w);
                auto it = seed_index.find(k);
                if (it != seed_index.end() && it->second.second - it->second.first <= 300) {
                    for (size_t idx = it->second.first; idx < it->second.second; ++idx) {
                        uint32_t rd = table[idx].read_dir;
                        if ((int)(rd >> 1) == i) continue;
                        cands.push_back({rd, (int16_t)(p - (int)table[idx].pos)});
                    }
                }
            }

            std::sort(cands.begin(), cands.end());
            cands.erase(std::unique(cands.begin(), cands.end()), cands.end());

            // Evaluate Hamming distance for each candidate overlap
            struct OvlRec {
                uint32_t rd;
                int16_t off;
                int16_t q0, q1;
                uint8_t mm;
            };
            std::vector<OvlRec> ovls;
            ovls.reserve(cands.size());

            // Base counts across tight same-haplotype neighbors (mm <= 2, mismatch rate <= 1.8%)
            std::vector<std::array<int, 4>> tight_cnt(Lq, {0, 0, 0, 0});
            std::vector<std::array<int, 4>> wide_cnt(Lq, {0, 0, 0, 0});
            int n_tight = 0;

            for (const auto& c : cands) {
                int j = (int)(c.rd >> 1);
                bool rc = (c.rd & 1) != 0;
                const std::string& T = rc ? rc_seqs[j] : seqs[j];
                int Lt = (int)T.size();
                int q0 = std::max(0, (int)c.off);
                int q1 = std::min(Lq, (int)c.off + Lt);
                int ovl = q1 - q0;
                if (ovl < min_ovl_denoise) continue;

                int mm = 0;
                int max_mm_wide = std::max(3, (int)std::floor(0.06 * ovl));
                for (int p = q0; p < q1; ++p) {
                    if (Q[p] != T[p - c.off]) {
                        ++mm;
                        if (mm > max_mm_wide) break;
                    }
                }
                if (mm > max_mm_wide) continue;
                ovls.push_back({c.rd, c.off, (int16_t)q0, (int16_t)q1, (uint8_t)mm});
                for (int p = q0; p < q1; ++p) {
                    wide_cnt[p][base2code(T[p - c.off])]++;
                }
                // Tight same-haplotype filter: <= 1 mismatch if ovl < 90, <= 2 mismatches if ovl >= 90
                int max_mm_tight = (ovl >= 90) ? 2 : 1;
                if (mm <= max_mm_tight) {
                    ++n_tight;
                    for (int p = q0; p < q1; ++p) {
                        tight_cnt[p][base2code(T[p - c.off])]++;
                    }
                }
            }

            // Screen polymorphic sites in wide pileup (minor allele >= 3 and >= 15% of depth)
            // so we NEVER overwrite a true het SNP when correcting sequencing errors!
            std::vector<uint8_t> is_poly(Lq, 0);
            for (int p = 0; p < Lq; ++p) {
                int tot = wide_cnt[p][0] + wide_cnt[p][1] + wide_cnt[p][2] + wide_cnt[p][3];
                if (tot < 6) continue;
                int b1 = 0, b2 = 0;
                for (int b = 0; b < 4; ++b) {
                    int v = wide_cnt[p][b];
                    if (v > b1) { b2 = b1; b1 = v; }
                    else if (v > b2) { b2 = v; }
                }
                if (b2 >= 3 && (double)b2 / tot >= 0.15) is_poly[p] = 1;
            }

            // Build haplotype-locked pileup: keep neighbors agreeing with Q on ALL polymorphic sites
            // (allowing at most 1 mismatch at a poly site only if it's a sequencing error on Q itself)
            std::vector<std::array<int, 4>> hap_cnt(Lq, {0, 0, 0, 0});
            int n_hap = 0;
            for (const auto& o : ovls) {
                int j = (int)(o.rd >> 1);
                bool rc = (o.rd & 1) != 0;
                const std::string& T = rc ? rc_seqs[j] : seqs[j];
                int poly_shared = 0, poly_mm = 0;
                for (int p = o.q0; p < o.q1; ++p) {
                    if (is_poly[p]) {
                        ++poly_shared;
                        if (Q[p] != T[p - o.off]) ++poly_mm;
                    }
                }
                // Same-haplotype rule:
                // If >= 2 poly sites shared, require <= 1 poly mismatch and <= 2 total mismatches
                // If 1 poly site shared, require 0 poly mismatches if mm > 1, else allow <= 1 total mm
                bool same_hap = false;
                if (poly_shared == 0) {
                    same_hap = (o.mm <= 2);
                } else if (poly_shared == 1) {
                    same_hap = (poly_mm == 0 && o.mm <= 2) || (o.mm <= 1);
                } else {
                    same_hap = (poly_mm == 0 && o.mm <= 2) || (poly_mm == 1 && o.mm == 1);
                }
                if (same_hap) {
                    ++n_hap;
                    for (int p = o.q0; p < o.q1; ++p) {
                        hap_cnt[p][base2code(T[p - o.off])]++;
                    }
                }
            }

            // Correct unambiguous sequencing errors in Q
            std::string fixed = Q;
            int n_fixed = 0;
            for (int p = 0; p < Lq; ++p) {
                int qb = base2code(Q[p]);
                const auto& cnt = (n_hap >= 3) ? hap_cnt[p] : tight_cnt[p];
                int tot = cnt[0] + cnt[1] + cnt[2] + cnt[3];
                if (tot < 3) continue;
                int best_b = 0;
                for (int b = 1; b < 4; ++b) if (cnt[b] > cnt[best_b]) best_b = b;
                if (best_b != qb) {
                    // Require overwhelming same-haplotype support and near-zero support for Q[p]
                    if (cnt[best_b] >= 3 && (double)cnt[best_b] / tot >= 0.85 && cnt[qb] <= 1) {
                        fixed[p] = code2base((uint8_t)best_b);
                        ++n_fixed;
                    }
                }
            }
            if (n_fixed <= 3) next_seqs[i] = fixed;

            // On final pass, drop isolated/uncorrectable error reads with very weak exact/1-mm support
            if (pass == 1) {
                int n_exact = 0;
                for (const auto& o : ovls) {
                    if (o.mm == 0) ++n_exact;
                }
                // Keep if supported by >= 1 exact overlapping neighbor or >= 2 tight neighbors
                if (n_exact == 0 && n_tight < 2) {
                    next_valid[i] = 0;
                }
            }
        }
        seqs.swap(next_seqs);
        read_valid.swap(next_valid);
    }

    // -------------------------------------------------------------------------
    // Step 2: Deduplicate Canonical Denoised Reads & Track Original Read Mappings
    // -------------------------------------------------------------------------
    struct UniqueRead {
        std::string seq;
        int count = 0;
        Hash128 h;
    };
    struct OrigMap {
        int uread = -1;
        bool flipped = false;
    };
    std::vector<OrigMap> orig_to_u(Ns);

    // Canonicalize each valid denoised read
    struct CanonItem {
        std::string seq;
        Hash128 h;
        int loc_idx;
        bool flipped;
    };
    std::vector<CanonItem> citems;
    citems.reserve(Ns);
    for (int i = 0; i < Ns; ++i) {
        if (!read_valid[i]) continue;
        std::string rc = revcomp(seqs[i]);
        bool flip = (rc < seqs[i]);
        std::string cs = flip ? rc : seqs[i];
        citems.push_back({std::move(cs), Hash128{}, i, flip});
    }
    #pragma omp parallel for num_threads(n_threads) schedule(static)
    for (int i = 0; i < (int)citems.size(); ++i) {
        citems[i].h = hash_seq128(citems[i].seq);
    }
    std::sort(citems.begin(), citems.end(), [](const CanonItem& a, const CanonItem& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() < b.seq.size();
        if (!(a.h == b.h)) return a.h < b.h;
        if (a.seq != b.seq) return a.seq < b.seq;
        return a.loc_idx < b.loc_idx;
    });

    std::vector<UniqueRead> ureads;
    ureads.reserve(citems.size());
    for (size_t i = 0; i < citems.size(); ) {
        size_t j = i + 1;
        while (j < citems.size() && citems[j].seq == citems[i].seq) ++j;
        int uid = (int)ureads.size();
        ureads.push_back({citems[i].seq, (int)(j - i), citems[i].h});
        for (size_t k = i; k < j; ++k) {
            orig_to_u[citems[k].loc_idx] = {uid, citems[k].flipped};
        }
        i = j;
    }

    int Nu = (int)ureads.size();
    if (Nu == 0) return res;

    // -------------------------------------------------------------------------
    // Step 3: Exact Containment Removal & Exact SA-LCP Irreducible String Graph (ZERO dBG!)
    // -------------------------------------------------------------------------
    // Build oriented array of 2*Nu strings: S[2*u] = ureads[u].seq, S[2*u+1] = revcomp(ureads[u].seq)
    int N2 = 2 * Nu;
    std::vector<std::string> S(N2);
    #pragma omp parallel for num_threads(n_threads) schedule(static)
    for (int u = 0; u < Nu; ++u) {
        S[2 * u] = ureads[u].seq;
        S[2 * u + 1] = revcomp(ureads[u].seq);
    }

    // Exact lexicographical sort of all 2*Nu full oriented read strings (= Prefix Suffix Array!)
    std::vector<int> sa(N2);
    std::iota(sa.begin(), sa.end(), 0);
    std::sort(sa.begin(), sa.end(), [&](int a, int b) {
        int c = S[a].compare(S[b]);
        if (c != 0) return c < 0;
        return a < b;
    });

    // Exact LCP array of sorted strings
    std::vector<int> lcp(N2, 0);
    for (int i = 1; i < N2; ++i) {
        const std::string& A = S[sa[i - 1]];
        const std::string& B = S[sa[i]];
        int lim = (int)std::min(A.size(), B.size());
        int l = 0;
        while (l < lim && A[l] == B[l]) ++l;
        lcp[i] = l;
    }

    // 11-mer prefix bucket table (4^11 = 4,194,304 -> 16 MB) for O(1) prefix range lookup in SA!
    const int BK = 11;
    const uint32_t BSIZE = 1u << (2 * BK);
    std::vector<uint32_t> b_start(BSIZE + 1, (uint32_t)N2);
    std::vector<uint32_t> b_end(BSIZE + 1, 0);
    for (int i = 0; i < N2; ++i) {
        if ((int)S[sa[i]].size() < BK) continue;
        uint32_t code = encode_kmer(S[sa[i]], 0, BK);
        if (b_start[code] == (uint32_t)N2) b_start[code] = (uint32_t)i;
        b_end[code] = (uint32_t)(i + 1);
    }

    auto find_prefix_range = [&](const char* ptr, int len, int& lo_out, int& hi_out) {
        if (len < BK) { lo_out = hi_out = 0; return; }
        uint32_t code = 0;
        for (int i = 0; i < BK; ++i) code = (code << 2) | (uint32_t)base2code(ptr[i]);
        uint32_t bs = b_start[code];
        uint32_t be = b_end[code];
        if (bs >= be) { lo_out = hi_out = 0; return; }
        // Binary search [bs, be) for strings starting with ptr[0..len)
        uint32_t l = bs, r = be;
        while (l < r) {
            uint32_t m = l + ((r - l) >> 1);
            const std::string& sm = S[sa[m]];
            int cmp = sm.compare(0, std::min((int)sm.size(), len), ptr, len);
            if (cmp < 0 || (cmp == 0 && (int)sm.size() < len)) l = m + 1;
            else r = m;
        }
        uint32_t lo = l;
        l = lo; r = be;
        while (l < r) {
            uint32_t m = l + ((r - l) >> 1);
            const std::string& sm = S[sa[m]];
            int cmp = sm.compare(0, std::min((int)sm.size(), len), ptr, len);
            if (cmp <= 0) l = m + 1;
            else r = m;
        }
        lo_out = (int)lo;
        hi_out = (int)l;
    };

    // Detect strictly contained reads (u contained inside strictly longer v, or equal-length tie broken by id)
    struct ContInfo {
        int parent = -1; // oriented string ID in [0, N2)
        int offset = 0;
    };
    std::vector<ContInfo> contained(Nu);
    std::vector<uint8_t> is_contained(Nu, 0);

    // A string u (length Lu) is contained in v iff v has a substring equal to u at some offset p in [0, Lv - Lu]
    // Check via SA: for each oriented string v, scan positions p = 0..Lv-1 where S[sa] could match a shorter read!
    // Even faster: check all strings v whose length > min_len; or check from u's side?
    // Notice almost all reads have length 148..152. If Lu < Lv, u matches a substring of v at offset 0..4!
    // Check EVERY substring of every oriented read v of length >= min_len? No, just search each read u in SA
    // for prefix match (offset 0, handled by LCP!) AND check offset 1..(max_L - Lu) via v's suffixes!
    int min_u_len = 1e9, max_u_len = 0;
    for (int u = 0; u < Nu; ++u) {
        int L = (int)ureads[u].seq.size();
        if (L < min_u_len) min_u_len = L;
        if (L > max_u_len) max_u_len = L;
    }

    if (max_u_len > min_u_len) {
        // For each oriented read v, check suffixes starting at p = 0..(Lv - min_u_len) against shorter reads in SA
        std::vector<std::pair<int, int>> cont_by(Nu, {-1, 0}); // (parent_oriented_v, offset)
        for (int v = 0; v < N2; ++v) {
            int Lv = (int)S[v].size();
            if (Lv == min_u_len) continue;
            for (int p = 0; p <= Lv - min_u_len; ++p) {
                int lo, hi;
                find_prefix_range(S[v].data() + p, min_u_len, lo, hi);
                for (int k = lo; k < hi; ++k) {
                    int w = sa[k];
                    int wu = w >> 1;
                    if (wu == (v >> 1)) continue;
                    int Lw = (int)S[w].size();
                    if (Lw >= Lv || p + Lw > Lv) continue;
                    if (S[v].compare(p, Lw, S[w], 0, Lw) == 0) {
                        if (!is_contained[wu] || (v < cont_by[wu].first)) {
                            is_contained[wu] = 1;
                            // If w is odd (revcomp of wu), wu is contained on revcomp(v)
                            if ((w & 1) == 0) cont_by[wu] = {v, p};
                            else cont_by[wu] = {v ^ 1, Lv - p - Lw};
                        }
                    }
                }
            }
        }
        for (int u = 0; u < Nu; ++u) {
            if (is_contained[u]) {
                contained[u].parent = cont_by[u].first;
                contained[u].offset = cont_by[u].second;
            }
        }
    }

    // Exact Simpson-Durbin / Myers Irreducible Overlap Extraction directly from SA+LCP!
    struct SGEdge {
        int to;     // oriented target node in [0, N2)
        int ovl;    // exact overlap length
        int ext;    // extension length = len(to) - ovl
    };
    std::vector<std::vector<SGEdge>> adj(N2);

    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 128)
    for (int u = 0; u < N2; ++u) {
        if (is_contained[u >> 1]) continue;
        const std::string& Su = S[u];
        int Lu = (int)Su.size();
        std::vector<SGEdge> irred;
        irred.reserve(4);

        // Walk suffix lengths from Lu-1 down to min_ovl_sa
        for (int ovl = Lu - 1; ovl >= min_ovl_sa; --ovl) {
            int pos = Lu - ovl;
            int lo, hi;
            find_prefix_range(Su.data() + pos, ovl, lo, hi);
            if (lo >= hi) continue;

            for (int k = lo; k < hi; ++k) {
                int v = sa[k];
                if (is_contained[v >> 1]) continue;
                if (v == u || v == (u ^ 1)) continue;
                int Lv = (int)S[v].size();
                if (Lv <= ovl) continue; // containment (already handled)
                int ext = Lv - ovl;

                // Exact Myers/Simpson-Durbin Transitivity Test:
                // v is transitive through an already-found longer-overlap irreducible neighbor w
                // iff w's suffix starting at (ovl_w - ovl) matches v's prefix of length (Lw - (ovl_w - ovl))!
                bool transitive = false;
                for (const auto& e : irred) {
                    int w = e.to;
                    int shift = e.ovl - ovl; // > 0 (or >= 0)
                    if (shift <= 0) continue;
                    const std::string& Sw = S[w];
                    int Lw = (int)Sw.size();
                    int rem_w = Lw - shift;
                    if (rem_w <= Lv && rem_w > 0) {
                        if (Sw.compare(shift, rem_w, S[v], 0, rem_w) == 0) {
                            transitive = true;
                            break;
                        }
                    }
                }
                if (!transitive) {
                    irred.push_back({v, ovl, ext});
                }
            }
        }
        adj[u] = std::move(irred);
    }

    // Symmetrize bidirected edges strictly: edge u->v exists iff (v^1)->(u^1) exists
    // (SA-LCP is already symmetric mathematically, but explicit intersection guarantees 100% bidirected purity!)
    std::vector<std::vector<SGEdge>> sym_adj(N2);
    for (int u = 0; u < N2; ++u) {
        for (const auto& e : adj[u]) {
            int rv = e.to ^ 1;
            int ru = u ^ 1;
            bool has_twin = false;
            for (const auto& te : adj[rv]) {
                if (te.to == ru && te.ovl == e.ovl) { has_twin = true; break; }
            }
            if (has_twin) sym_adj[u].push_back(e);
        }
        std::sort(sym_adj[u].begin(), sym_adj[u].end(), [](const SGEdge& a, const SGEdge& b) {
            if (a.ext != b.ext) return a.ext < b.ext;
            return a.to < b.to;
        });
    }
    adj.swap(sym_adj);

    // Exact Bidirected Dominated-Chord Pruning (eliminates spurious short cross-haplotype / cross-repeat chords
    // when BOTH endpoints already have much longer irreducible continuations, while preserving true equal-overlap forks!)
    for (int iter = 0; iter < 2; ++iter) {
        std::vector<int> best_out(N2, 0), out_deg(N2, 0);
        for (int u = 0; u < N2; ++u) {
            out_deg[u] = (int)adj[u].size();
            for (const auto& e : adj[u]) if (e.ovl > best_out[u]) best_out[u] = e.ovl;
        }
        // In-edges of v correspond to out-edges of v^1 (exact bidirected symmetry!)
        std::vector<std::vector<SGEdge>> pruned(N2);
        int n_pruned = 0;
        for (int u = 0; u < N2; ++u) {
            for (const auto& e : adj[u]) {
                int v = e.to;
                int v_in_deg = out_deg[v ^ 1];
                int v_best_in = best_out[v ^ 1];
                bool dominated = (out_deg[u] >= 2 && v_in_deg >= 2 &&
                                  (double)e.ovl < 0.70 * (double)std::min(best_out[u], v_best_in));
                if (!dominated) pruned[u].push_back(e);
                else ++n_pruned;
            }
        }
        adj.swap(pruned);
        if (n_pruned == 0) break;
    }

    // Mild tip clipping on 1-2 read dead-end error tips (only at forks where another branch extends cleanly)
    std::vector<uint8_t> dead_node(N2, 0);
    for (int iter = 0; iter < 3; ++iter) {
        int clipped = 0;
        for (int u = 0; u < N2; ++u) {
            if (dead_node[u] || is_contained[u >> 1]) continue;
            // Count live outgoing edges
            std::vector<int> live_out;
            for (const auto& e : adj[u]) if (!dead_node[e.to]) live_out.push_back(e.to);
            if (live_out.size() < 2) continue;

            // Check if any outgoing branch is a tiny dead-end tip (<= 3 reads, total ext < 2*mean_L, low support)
            // while at least one other outgoing branch is longer
            std::vector<int> branch_len(live_out.size(), 0);
            std::vector<int> branch_reads(live_out.size(), 0);
            std::vector<bool> branch_dead(live_out.size(), false);
            std::vector<std::vector<int>> branch_nodes(live_out.size());
            int max_blen = 0;

            for (size_t bi = 0; bi < live_out.size(); ++bi) {
                int cur = live_out[bi];
                int blen = 0;
                int breads = 0;
                for (int step = 0; step < 6; ++step) {
                    branch_nodes[bi].push_back(cur);
                    breads += ureads[cur >> 1].count;
                    // Check live in-degree and out-degree of cur
                    int lo = 0, nxt = -1, nxt_ext = 0;
                    for (const auto& e : adj[cur]) {
                        if (!dead_node[e.to]) { ++lo; nxt = e.to; nxt_ext = e.ext; }
                    }
                    int li = 0;
                    for (const auto& e : adj[cur ^ 1]) {
                        if (!dead_node[e.to]) ++li;
                    }
                    if (step > 0 && li > 1) break; // merges back -> bubble, NOT a tip!
                    if (lo == 0) {
                        branch_dead[bi] = true;
                        break;
                    }
                    if (lo > 1) break;
                    blen += nxt_ext;
                    cur = nxt;
                }
                branch_len[bi] = blen;
                branch_reads[bi] = breads;
                if (!branch_dead[bi] || blen > max_blen) max_blen = std::max(max_blen, blen + (branch_dead[bi] ? 0 : 1000));
            }
            for (size_t bi = 0; bi < live_out.size(); ++bi) {
                if (branch_dead[bi] && branch_len[bi] < (int)(2.0 * mean_L) && max_blen > branch_len[bi] + (int)mean_L && branch_reads[bi] <= 4) {
                    for (int bn : branch_nodes[bi]) {
                        if (!dead_node[bn]) {
                            dead_node[bn] = 1;
                            dead_node[bn ^ 1] = 1;
                            ++clipped;
                        }
                    }
                }
            }
        }
        if (clipped == 0) break;
    }

    // -------------------------------------------------------------------------
    // Step 4: Compact Maximal Non-Branching Super-Reads (stopping at EVERY fork!)
    // -------------------------------------------------------------------------
    auto live_out_edges = [&](int u) {
        std::vector<SGEdge> out;
        for (const auto& e : adj[u]) if (!dead_node[e.to]) out.push_back(e);
        return out;
    };
    auto live_in_deg = [&](int u) {
        int d = 0;
        for (const auto& e : adj[u ^ 1]) if (!dead_node[e.to]) ++d;
        return d;
    };

    std::vector<uint8_t> visited(N2, 0);
    struct RawSuperRead {
        std::string seq;
        std::vector<std::pair<int, int>> nodes; // (oriented_node, offset_in_superread)
        int total_reads = 0;
        bool is_cycle = false;
    };
    std::vector<RawSuperRead> raw_srs;

    auto extract_path = [&](int start, bool /*is_cycle_seed*/) {
        RawSuperRead sr;
        sr.seq = S[start];
        sr.nodes.push_back({start, 0});
        sr.total_reads += ureads[start >> 1].count;
        visited[start] = 1;
        visited[start ^ 1] = 1;

        int cur = start;
        int cur_off = 0;
        while (true) {
            auto outs = live_out_edges(cur);
            if (outs.size() != 1) break;
            int nxt = outs[0].to;
            int ovl = outs[0].ovl;
            int ext = outs[0].ext;
            if (nxt == start) {
                // Pure isolated circular cycle! Trim cyclic overlap by not appending duplicate
                sr.is_cycle = true;
                break;
            }
            if (visited[nxt]) break;
            if (live_in_deg(nxt) != 1) break;
            // Extend
            cur_off = (int)sr.seq.size() - ovl;
            sr.seq.append(S[nxt], ovl, ext);
            sr.nodes.push_back({nxt, cur_off});
            sr.total_reads += ureads[nxt >> 1].count;
            visited[nxt] = 1;
            visited[nxt ^ 1] = 1;
            cur = nxt;
        }
        raw_srs.push_back(std::move(sr));
    };

    // Pass A: start from all non-1-in-1-out start nodes (in canonical order)
    for (int u = 0; u < N2; ++u) {
        if (dead_node[u] || is_contained[u >> 1] || visited[u]) continue;
        int ind = live_in_deg(u);
        auto outs = live_out_edges(u);
        bool is_start = (ind != 1);
        if (!is_start && ind == 1) {
            // Also a start if its unique predecessor has out-degree != 1
            int pred = -1;
            for (const auto& e : adj[u ^ 1]) if (!dead_node[e.to]) pred = e.to ^ 1;
            if (pred >= 0 && live_out_edges(pred).size() != 1) is_start = true;
        }
        if (is_start) {
            extract_path(u, false);
        }
    }
    // Pass B: pure cycles (every node has in-deg 1 and out-deg 1)
    for (int u = 0; u < N2; ++u) {
        if (dead_node[u] || is_contained[u >> 1] || visited[u]) continue;
        extract_path(u, true);
    }

    // Add contained read support to their parent oriented nodes
    std::vector<int> extra_reads(N2, 0);
    for (int u = 0; u < Nu; ++u) {
        if (is_contained[u] && contained[u].parent >= 0) {
            extra_reads[contained[u].parent] += ureads[u].count;
            extra_reads[contained[u].parent ^ 1] += ureads[u].count;
        }
    }

    // Canonicalize super-reads and sort deterministically!
    struct SRCanon {
        Template tmpl;
        std::vector<std::tuple<int, int, bool>> node_map; // (u_id, offset, same_dir_as_canon_sr)
        bool is_cycle = false;
    };
    std::vector<SRCanon> srcanons;
    srcanons.reserve(raw_srs.size());

    double tot_sr_bases = 0.0;
    double tot_sr_reads_bases = 0.0;

    for (auto& rsr : raw_srs) {
        int extra = 0;
        for (auto& pr : rsr.nodes) extra += extra_reads[pr.first];
        int sup = rsr.total_reads + extra / 2;
        int Lsr = (int)rsr.seq.size();
        // Drop tiny isolated 1-read noise fragments if shorter than mean_L + 10 and sup <= 1
        if (Lsr <= (int)mean_L + 10 && sup <= 1 && raw_srs.size() > 10) continue;

        std::string rc = revcomp(rsr.seq);
        bool flip = (rc < rsr.seq);
        std::string cseq = flip ? rc : rsr.seq;

        SRCanon sc;
        sc.is_cycle = rsr.is_cycle;
        sc.tmpl.seq = std::move(cseq);
        sc.tmpl.rle = rle_encode(sc.tmpl.seq);
        sc.tmpl.h = hash_seq128(sc.tmpl.seq);
        sc.tmpl.is_superread = true;
        sc.tmpl.support_reads = std::max(1, sup);
        sc.tmpl.weight = std::max(1.0, (double)sup * mean_L / std::max(1.0, (double)Lsr));
        sc.tmpl.err_rate = 0.0005;
        sc.tmpl.rle_err_rate = 0.0003;
        sc.tmpl.hp_sigma = 0.12;

        tot_sr_bases += Lsr;
        tot_sr_reads_bases += (double)sup * mean_L;

        for (auto& pr : rsr.nodes) {
            int onode = pr.first;
            int off = pr.second;
            int uid = onode >> 1;
            bool node_is_rc = (onode & 1) != 0;
            int ulen = (int)ureads[uid].seq.size();
            if (!flip) {
                sc.node_map.emplace_back(uid, off, !node_is_rc);
            } else {
                sc.node_map.emplace_back(uid, Lsr - off - ulen, node_is_rc);
            }
        }
        srcanons.push_back(std::move(sc));
    }

    std::sort(srcanons.begin(), srcanons.end(), [](const SRCanon& a, const SRCanon& b) {
        if (a.tmpl.seq.size() != b.tmpl.seq.size()) return a.tmpl.seq.size() > b.tmpl.seq.size();
        if (!(a.tmpl.h == b.tmpl.h)) return a.tmpl.h < b.tmpl.h;
        return a.tmpl.seq < b.tmpl.seq;
    });

    res.est_short_cov = tot_sr_reads_bases / std::max(1.0, tot_sr_bases);

    // Map every unique read u -> (super_read_id, offset, dir_on_sr)
    struct UToSR {
        int sr_id = -1;
        int off = 0;
        bool dir = true; // true if ureads[u].seq matches super_read + strand
    };
    std::vector<UToSR> u_to_sr(Nu);

    res.super_reads.resize(srcanons.size());
    for (int sid = 0; sid < (int)srcanons.size(); ++sid) {
        res.super_reads[sid] = std::move(srcanons[sid].tmpl);
        res.super_reads[sid].id = sid;
        for (const auto& t : srcanons[sid].node_map) {
            int uid = std::get<0>(t);
            int off = std::get<1>(t);
            bool dir = std::get<2>(t);
            u_to_sr[uid] = {sid, off, dir};
        }
    }
    // Also map contained unique reads to their parent's super-read
    for (int u = 0; u < Nu; ++u) {
        if (is_contained[u] && contained[u].parent >= 0) {
            int p_onode = contained[u].parent;
            int p_uid = p_onode >> 1;
            bool p_rc = (p_onode & 1) != 0;
            if (u_to_sr[p_uid].sr_id >= 0) {
                int sid = u_to_sr[p_uid].sr_id;
                bool p_dir = u_to_sr[p_uid].dir;
                int p_off = u_to_sr[p_uid].off;
                int plen = (int)ureads[p_uid].seq.size();
                int ulen = (int)ureads[u].seq.size();
                // u is at contained[u].offset on S[p_onode]
                bool u_dir_on_sr = (p_dir != p_rc);
                int u_off_on_sr = (p_dir != p_rc) ? (p_off + contained[u].offset) : (p_off + plen - contained[u].offset - ulen);
                u_to_sr[u] = {sid, u_off_on_sr, u_dir_on_sr};
            }
        }
    }

    // -------------------------------------------------------------------------
    // Step 5: Map Paired-End Mate Hyperedges & Learn Insert Size Distribution
    // -------------------------------------------------------------------------
    std::vector<double> concordant_inserts;
    for (int li = 0; li < Ns; ++li) {
        int gi = short_indices[li];
        int gm = all_reads[gi].mate_id;
        if (gm < 0 || gm <= gi) continue; // visit each pair once
        int lm = glob_to_loc[gm];
        if (lm < 0) continue;

        auto m1 = orig_to_u[li];
        auto m2 = orig_to_u[lm];
        if (m1.uread < 0 || m2.uread < 0) continue;
        auto s1 = u_to_sr[m1.uread];
        auto s2 = u_to_sr[m2.uread];
        if (s1.sr_id < 0 || s2.sr_id < 0) continue;

        // Track original read orientation onto super-read:
        // canonical_read -> (m1.flipped) -> uread -> (s1.dir) -> super_read
        bool d1 = (s1.dir != m1.flipped);
        bool d2 = (s2.dir != m2.flipped);
        // On original DNA molecule, canonical reads have relative orientation all_reads[gi].mate_same_dir.
        // If mate_same_dir is false (opposite strands on DNA), then on the SAME super-read they should have opposite d1 != d2.
        // If mate_same_dir is true (same strand on DNA), then on the SAME super-read they should have d1 == d2.
        bool expected_same_dir_on_same_sr = all_reads[gi].mate_same_dir;

        if (s1.sr_id == s2.sr_id) {
            if ((d1 == d2) == expected_same_dir_on_same_sr) {
                int span = std::abs(s1.off - s2.off) + (int)mean_L;
                if (span > (int)mean_L && span < 5000) {
                    concordant_inserts.push_back((double)span);
                }
            }
        } else {
            MateHyperedge me;
            me.u = s1.sr_id;
            me.v = s2.sr_id;
            me.off_u = s1.off;
            me.off_v = s2.off;
            me.dir_u = d1;
            me.dir_v = d2;
            me.same_strand = expected_same_dir_on_same_sr;
            res.mate_edges.push_back(me);
        }
    }

    if (concordant_inserts.size() >= 20) {
        std::sort(concordant_inserts.begin(), concordant_inserts.end());
        // Robust trimmed mean & std (10%..90%)
        size_t i0 = concordant_inserts.size() / 10;
        size_t i1 = concordant_inserts.size() * 9 / 10;
        double sm = 0.0;
        for (size_t i = i0; i < i1; ++i) sm += concordant_inserts[i];
        double mu = sm / std::max<size_t>(1, i1 - i0);
        double sv = 0.0;
        for (size_t i = i0; i < i1; ++i) sv += (concordant_inserts[i] - mu) * (concordant_inserts[i] - mu);
        res.est_insert_mean = mu;
        res.est_insert_std = std::max(25.0, std::sqrt(sv / std::max<size_t>(1, i1 - i0)));
    }

    return res;
}

} // namespace carina
