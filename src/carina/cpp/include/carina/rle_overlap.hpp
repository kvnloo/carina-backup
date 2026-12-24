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

enum class OvlType : uint8_t {
    NONE = 0,
    DOVETAIL = 1,
    CONTAINMENT = 2,
    INTERNAL_BREAK = 3
};

// Compact per-overlap alignment CIGAR: packed uint32_t (len << 2) | op where op: 0=M/X, 1=I(advance v), 2=D(advance u)
struct Overlap {
    int32_t u = -1;
    int32_t v = -1;
    bool rc = false;       // false: u+ aligns to v+; true: u+ aligns to v- (revcomp of v)
    int32_t u_beg = 0, u_end = 0; // RLE coordinates on u+
    int32_t v_beg = 0, v_end = 0; // RLE coordinates on v+ (if !rc) or v- (if rc)
    int32_t u_len = 0, v_len = 0; // RLE lengths
    int32_t n_match = 0;
    int32_t n_sub = 0;
    int32_t n_indel = 0;
    int32_t aln_len = 0;
    double rle_ident = 0.0;
    double ovl_llr = 0.0;
    OvlType type = OvlType::NONE;
    // Direction of dovetail (only meaningful when type == DOVETAIL):
    // true if u's SUFFIX overlaps v's PREFIX (edge u+ -> v_orient),
    // false if u's PREFIX overlaps v's SUFFIX (edge v_orient -> u+)
    bool u_suffix = true;
    // Compact CIGAR in RLE space aligning u[u_beg..u_end) to v_orient[v_beg..v_end)
    // op: 0 = align(u++, v++), 1 = ins in v (v++), 2 = del in v (u++)
    std::vector<uint32_t> cigar;

    // Phase & filter metadata filled in Stage 3 (Bethe Hessian + Potts BP)
    double j_llr = 0.0;
    int shared_poly = 0;
    double phase_prob = 1.0;
    bool keep_edge = true;
};

// Extract closed syncmers of length k_s (s = 5) from an RLE base string
struct Syncmer {
    uint32_t kmer;
    int32_t pos;
};

static inline std::vector<Syncmer> extract_rle_closed_syncmers(const std::string& rle_bases, int k_s = 9, int s = 5) {
    std::vector<Syncmer> out;
    int n = (int)rle_bases.size();
    if (n < k_s) return out;
    out.reserve(n / 2 + 8);

    const uint32_t smask = (1u << (2 * s)) - 1u;
    const uint32_t kmask = (1u << (2 * k_s)) - 1u;
    int n_sub = k_s - s + 1;

    std::vector<uint64_t> shash(n - s + 1);
    uint32_t scode = 0;
    for (int i = 0; i < n; ++i) {
        scode = ((scode << 2) | (uint32_t)base2code(rle_bases[i])) & smask;
        if (i >= s - 1) {
            shash[i - s + 1] = splitmix64((uint64_t)scode + 0x123456789abcdefULL);
        }
    }

    uint32_t kcode = 0;
    for (int i = 0; i < n; ++i) {
        kcode = ((kcode << 2) | (uint32_t)base2code(rle_bases[i])) & kmask;
        if (i >= k_s - 1) {
            int p = i - k_s + 1;
            uint64_t min_h = shash[p];
            int min_off = 0;
            for (int off = 1; off < n_sub; ++off) {
                uint64_t h = shash[p + off];
                if (h < min_h) { min_h = h; min_off = off; }
            }
            if (min_off == 0 || min_off == n_sub - 1) {
                out.push_back({kcode, p});
            }
        }
    }
    return out;
}

struct Randstrobe {
    uint64_t hash;
    int32_t pos;     // RLE position of first syncmer
    int32_t pos2;    // RLE position of second syncmer
};

// Order-2 RLE Syncmer Randstrobes: links each syncmer i to best partner j in [i+w_min, i+w_max]
static inline std::vector<Randstrobe> extract_rle_randstrobes(
    const std::string& rle_bases,
    int k_s = 9, int s = 5, int w_min = 3, int w_max = 18
) {
    auto syns = extract_rle_closed_syncmers(rle_bases, k_s, s);
    std::vector<Randstrobe> out;
    int ns = (int)syns.size();
    if (ns <= w_min) return out;
    out.reserve(ns);

    for (int i = 0; i + w_min < ns; ++i) {
        uint64_t h1 = splitmix64((uint64_t)syns[i].kmer ^ 0x9e3779b97f4a7c15ULL);
        int j_end = std::min(ns, i + w_max + 1);
        uint64_t best_link = std::numeric_limits<uint64_t>::max();
        int best_j = i + w_min;
        for (int j = i + w_min; j < j_end; ++j) {
            uint64_t link = splitmix64(h1 ^ ((uint64_t)syns[j].kmer * 0xbf58476d1ce4e5b9ULL));
            if (link < best_link) {
                best_link = link;
                best_j = j;
            }
        }
        // Exact collision-free 36-bit strobe key: (kmer1 << 18) | kmer2 (since k_s=9 -> 18 bits each!)
        uint64_t exact_key = ((uint64_t)syns[i].kmer << (2 * k_s)) | (uint64_t)syns[best_j].kmer;
        out.push_back({exact_key, syns[i].pos, syns[best_j].pos});
    }
    return out;
}

static inline void append_cigar(std::vector<uint32_t>& cigar, uint32_t op, uint32_t len) {
    if (len == 0) return;
    if (!cigar.empty() && (cigar.back() & 3u) == op) {
        cigar.back() += (len << 2);
    } else {
        cigar.push_back((len << 2) | op);
    }
}

// Fast exact banded Needleman-Wunsch between A[a0..a1) and B[b0..b1)
// Appends CIGAR ops (0=match/sub, 1=ins in B, 2=del in B) to `out_cigar`
static inline void banded_nw_segment(
    const char* A, int la,
    const char* B, int lb,
    int extra_band,
    std::vector<uint32_t>& out_cigar,
    int& n_match, int& n_sub, int& n_indel
) {
    if (la == 0 && lb == 0) return;
    if (la == 0) { append_cigar(out_cigar, 1, (uint32_t)lb); n_indel += lb; return; }
    if (lb == 0) { append_cigar(out_cigar, 2, (uint32_t)la); n_indel += la; return; }
    // Fast exact match check!
    if (la == lb && std::memcmp(A, B, (size_t)la) == 0) {
        append_cigar(out_cigar, 0, (uint32_t)la);
        n_match += la;
        return;
    }

    int diff = std::abs(la - lb);
    int band = std::max(extra_band, diff + 6);
    if (band > std::max(la, lb)) band = std::max(la, lb);
    int W = 2 * band + 1;
    const int NEG_INF = -100000000;

    // Score: match = +2, mismatch = -4, indel = -5
    // Store traceback bytes: 0=diag, 1=ins(j-1), 2=del(i-1)
    std::vector<uint8_t> tb((size_t)(la + 1) * (size_t)W, 0);
    std::vector<int> prev(W, NEG_INF), cur(W, NEG_INF);

    // Coordinate mapping: at row i, column j corresponds to offset k = (j - center_i) + band
    // where center_i = (int)((int64_t)i * lb / std::max(1, la))
    auto center = [&](int i) -> int {
        return (int)((int64_t)i * lb / std::max(1, la));
    };

    // Row 0
    for (int k = 0; k < W; ++k) {
        int j = k - band;
        if (j >= 0 && j <= lb) {
            prev[k] = -5 * j;
            tb[k] = 1;
        }
    }

    for (int i = 1; i <= la; ++i) {
        int c_prev = center(i - 1);
        int c_cur = center(i);
        int shift = c_cur - c_prev;
        std::fill(cur.begin(), cur.end(), NEG_INF);
        uint8_t* tb_row = tb.data() + (size_t)i * (size_t)W;
        char ai = A[i - 1];

        for (int k = 0; k < W; ++k) {
            int j = c_cur + k - band;
            if (j < 0 || j > lb) continue;

            int best = NEG_INF;
            uint8_t bop = 0;

            // Del in B: from (i-1, j) -> k_prev = j - c_prev + band = k + shift
            int kp_del = k + shift;
            if (kp_del >= 0 && kp_del < W && prev[kp_del] > NEG_INF / 2) {
                int s = prev[kp_del] - 5;
                if (s > best) { best = s; bop = 2; }
            }
            // Diag: from (i-1, j-1) -> k_prev = (j-1) - c_prev + band = k + shift - 1
            if (j > 0) {
                int kp_diag = k + shift - 1;
                if (kp_diag >= 0 && kp_diag < W && prev[kp_diag] > NEG_INF / 2) {
                    int s = prev[kp_diag] + ((ai == B[j - 1]) ? 2 : -4);
                    if (s > best) { best = s; bop = 0; }
                }
            }
            // Ins in B: from (i, j-1) -> k - 1
            if (j > 0 && k > 0 && cur[k - 1] > NEG_INF / 2) {
                int s = cur[k - 1] - 5;
                if (s > best) { best = s; bop = 1; }
            }
            cur[k] = best;
            tb_row[k] = bop;
        }
        prev.swap(cur);
    }

    // Traceback from (la, lb)
    int i = la, j = lb;
    std::vector<uint8_t> ops;
    ops.reserve((size_t)(la + lb));
    while (i > 0 || j > 0) {
        int k = j - center(i) + band;
        uint8_t op = 0;
        if (k >= 0 && k < W) {
            op = tb[(size_t)i * (size_t)W + (size_t)k];
        } else {
            op = (i > 0 && (j == 0 || i > j)) ? 2 : 1;
        }
        if (op == 0 && i > 0 && j > 0) {
            ops.push_back(0);
            if (A[i - 1] == B[j - 1]) ++n_match; else ++n_sub;
            --i; --j;
        } else if (op == 1 && j > 0) {
            ops.push_back(1);
            ++n_indel;
            --j;
        } else if (i > 0) {
            ops.push_back(2);
            ++n_indel;
            --i;
        } else {
            ops.push_back(1);
            ++n_indel;
            --j;
        }
    }
    for (int p = (int)ops.size() - 1; p >= 0; --p) {
        append_cigar(out_cigar, ops[p], 1);
    }
}

// Fast X-drop banded extension (forward if dir=+1, backward if dir=-1) from (u0, v0)
// Stops when score drops by X_drop below peak OR hits either sequence end!
static inline void banded_xdrop_extend(
    const std::string& U, const std::string& V,
    int u0, int v0, int dir, int band, int x_drop,
    int& u_ext, int& v_ext,
    std::vector<uint32_t>& ext_cigar,
    int& n_match, int& n_sub, int& n_indel
) {
    int max_lu = (dir > 0) ? ((int)U.size() - u0) : u0;
    int max_lv = (dir > 0) ? ((int)V.size() - v0) : v0;
    if (max_lu <= 0 || max_lv <= 0) { u_ext = 0; v_ext = 0; return; }

    int lim = std::min(max_lu, max_lv + band);
    int W = 2 * band + 1;
    const int NEG_INF = -100000000;

    // Limit extension rows to reasonable max (avoid wasting work on huge non-matching overhangs)
    std::vector<uint8_t> tb;
    tb.reserve((size_t)(std::min(lim, 4096) + 1) * (size_t)W);
    std::vector<int> prev(W, NEG_INF), cur(W, NEG_INF);

    // Row 0
    tb.resize((size_t)W, 1);
    for (int j = 0; j <= std::min(band, max_lv); ++j) {
        prev[j + band] = -5 * j;
    }

    int best_score = 0;
    int best_i = 0, best_j = 0;
    int rows_done = 0;

    for (int i = 1; i <= lim; ++i) {
        tb.resize((size_t)(i + 1) * (size_t)W, 0);
        uint8_t* tb_row = tb.data() + (size_t)i * (size_t)W;
        std::fill(cur.begin(), cur.end(), NEG_INF);

        char ai = (dir > 0) ? U[u0 + i - 1] : U[u0 - i];
        int row_max = NEG_INF;

        for (int k = 0; k < W; ++k) {
            int j = i + k - band;
            if (j < 0 || j > max_lv) continue;
            int best = NEG_INF;
            uint8_t bop = 0;

            // Del in V: from (i-1, j) -> k_prev = j - (i-1) + band = k + 1
            if (k + 1 < W && prev[k + 1] > NEG_INF / 2) {
                int s = prev[k + 1] - 5;
                if (s > best) { best = s; bop = 2; }
            }
            // Diag: from (i-1, j-1) -> k_prev = (j-1) - (i-1) + band = k
            if (j > 0 && prev[k] > NEG_INF / 2) {
                char bj = (dir > 0) ? V[v0 + j - 1] : V[v0 - j];
                int s = prev[k] + ((ai == bj) ? 2 : -4);
                if (s > best) { best = s; bop = 0; }
            }
            // Ins in V: from (i, j-1) -> k - 1
            if (j > 0 && k > 0 && cur[k - 1] > NEG_INF / 2) {
                int s = cur[k - 1] - 5;
                if (s > best) { best = s; bop = 1; }
            }
            cur[k] = best;
            tb_row[k] = bop;
            if (best > row_max) row_max = best;
            if (best > best_score) {
                best_score = best;
                best_i = i;
                best_j = j;
            }
        }
        prev.swap(cur);
        rows_done = i;
        if (row_max < best_score - x_drop) break;
    }

    // If best_i/best_j is very close to the end of U or V (within 30 bases), snap to end if score doesn't collapse
    u_ext = best_i;
    v_ext = best_j;
    if (best_i == 0 && best_j == 0) return;

    int i = best_i, j = best_j;
    std::vector<uint8_t> ops;
    ops.reserve((size_t)(i + j));
    while (i > 0 || j > 0) {
        int k = j - i + band;
        uint8_t op = (k >= 0 && k < W && i <= rows_done) ? tb[(size_t)i * (size_t)W + (size_t)k] : ((i > 0) ? 2 : 1);
        if (op == 0 && i > 0 && j > 0) {
            char ai = (dir > 0) ? U[u0 + i - 1] : U[u0 - i];
            char bj = (dir > 0) ? V[v0 + j - 1] : V[v0 - j];
            ops.push_back(0);
            if (ai == bj) ++n_match; else ++n_sub;
            --i; --j;
        } else if (op == 1 && j > 0) {
            ops.push_back(1);
            ++n_indel;
            --j;
        } else if (i > 0) {
            ops.push_back(2);
            ++n_indel;
            --i;
        } else {
            ops.push_back(1);
            ++n_indel;
            --j;
        }
    }
    if (dir > 0) {
        for (int p = (int)ops.size() - 1; p >= 0; --p) append_cigar(ext_cigar, ops[p], 1);
    } else {
        // For backward extension, ops is already from (u0 - best_i) toward u0!
        for (size_t p = 0; p < ops.size(); ++p) append_cigar(ext_cigar, ops[p], 1);
    }
}

} // namespace carina
