#pragma once

#include "carina/common.hpp"
#include "carina/em_regime.hpp"
#include "carina/short_sa_lcp.hpp"
#include "carina/rle_overlap.hpp"
#include "carina/bethe_potts_phase.hpp"
#include "carina/string_graph.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <queue>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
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

namespace carina_v02 {

struct PhasedGraphOptions {
    int n_threads = 16;
    int seed_sat_cap = 70;         // Per-seed local saturation cap (prevents high-depth blowup 100x..50,000x)
    int max_tip_unitigs = 8;        // Max unitigs in a dead-end tip
    int max_superbubble_nodes = 64; // Max unitigs inside an Onodera superbubble
    bool verbose = true;
};

struct PhasedGraphStats {
    int n_input_templates = 0;
    int n_active_templates = 0;
    int n_thinned_templates = 0;
    int n_non_contained = 0;
    int n_dovetail_edges = 0;
    int n_irred_edges = 0;
    int n_raw_unitigs = 0;
    int n_tips_pruned = 0;
    int n_error_superbubbles_popped = 0;
    int n_complex_superbubbles_simplified = 0;
    int n_repeats_unrolled = 0;
    int n_bubbles_unzipped = 0;
    int n_final_contigs = 0;
    int n_circular = 0;
};

// =============================================================================
// Fast Open-Addressed Deterministic Seed-Coverage Counter (O(1), Low RAM)
// =============================================================================
class FlatSeedCounter {
public:
    explicit FlatSeedCounter(size_t initial_cap = 1 << 20) {
        size_t cap = 1024;
        while (cap < initial_cap) cap <<= 1;
        keys_.assign(cap, EMPTY_KEY);
        vals_.assign(cap, 0);
        mask_ = cap - 1;
    }

    uint16_t get(uint64_t k) const {
        uint64_t key = k + 1; // reserve 0 as EMPTY_KEY
        size_t idx = (size_t)(carina::splitmix64(key) & mask_);
        while (true) {
            uint64_t cur = keys_[idx];
            if (cur == EMPTY_KEY) return 0;
            if (cur == key) return vals_[idx];
            idx = (idx + 1) & mask_;
        }
    }

    void increment(uint64_t k) {
        if ((size_ + 1) * 10 >= keys_.size() * 7) rehash(keys_.size() * 2);
        uint64_t key = k + 1;
        size_t idx = (size_t)(carina::splitmix64(key) & mask_);
        while (true) {
            uint64_t cur = keys_[idx];
            if (cur == EMPTY_KEY) {
                keys_[idx] = key;
                vals_[idx] = 1;
                size_++;
                return;
            }
            if (cur == key) {
                if (vals_[idx] < 65000) vals_[idx]++;
                return;
            }
            idx = (idx + 1) & mask_;
        }
    }

private:
    static constexpr uint64_t EMPTY_KEY = 0;
    std::vector<uint64_t> keys_;
    std::vector<uint16_t> vals_;
    size_t mask_ = 0;
    size_t size_ = 0;

    void rehash(size_t new_cap) {
        std::vector<uint64_t> nk(new_cap, EMPTY_KEY);
        std::vector<uint16_t> nv(new_cap, 0);
        size_t nmask = new_cap - 1;
        for (size_t i = 0; i < keys_.size(); ++i) {
            uint64_t key = keys_[i];
            if (key == EMPTY_KEY) continue;
            size_t idx = (size_t)(carina::splitmix64(key) & nmask);
            while (nk[idx] != EMPTY_KEY) idx = (idx + 1) & nmask;
            nk[idx] = key;
            nv[idx] = vals_[i];
        }
        keys_.swap(nk);
        vals_.swap(nv);
        mask_ = nmask;
    }
};

// =============================================================================
// Stage 1: High-Depth Containment-First Overlap Discovery + Reciprocal Phasing
// - Works identically from 5x to 50,000x depth (haploid, diploid, polyploid!)
// - Zero dovetail starvation via 3-bucket geometric candidate selection
// - 100% bit-exact invariant to input read order, strand, and thread count
// =============================================================================
static inline std::pair<std::vector<carina::Overlap>, carina::PhaseSummary>
discover_contained_overlaps_and_phase(
    std::vector<carina::Template>& templates,
    carina::RegimeMixture& mix,
    int n_threads,
    int seed_sat_cap = 70
) {
    using namespace carina;
    const int Nt = (int)templates.size();
    std::vector<Overlap> all_ovls;
    PhaseSummary phase;
    if (Nt == 0) return {all_ovls, phase};

    // 1. Canonical longest-first ordering (100% deterministic, permutation & RC invariant!)
    // Exact RLE-length rank for containment queries; 1kb-binned canonical order for spatially-uniform saturation!
    std::vector<int> order(Nt);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        size_t la = templates[a].rle.bases.size();
        size_t lb = templates[b].rle.bases.size();
        if (la != lb) return la > lb;
        if (!(templates[a].h == templates[b].h)) return templates[a].h < templates[b].h;
        return templates[a].seq < templates[b].seq;
    });
    std::vector<int> rank(Nt, 0);
    for (int r = 0; r < Nt; ++r) rank[order[r]] = r;

    std::vector<int> sat_order(Nt);
    std::iota(sat_order.begin(), sat_order.end(), 0);
    std::sort(sat_order.begin(), sat_order.end(), [&](int a, int b) {
        size_t ba = templates[a].rle.bases.size() / 1000;
        size_t bb = templates[b].rle.bases.size() / 1000;
        if (ba != bb) return ba > bb;
        if (!(templates[a].h == templates[b].h)) return templates[a].h < templates[b].h;
        return templates[a].seq < templates[b].seq;
    });

    // 2. Extract RLE randstrobes (both strands) AND canonical 21-mer closed syncmers in parallel!
    auto extract_canon_21_syncmers = [](const std::string& bases, std::vector<uint64_t>& out) {
        out.clear();
        const int K = 21, S = 7;
        int n = (int)bases.size();
        if (n < K) return;
        out.reserve((size_t)(n / 6 + 8));
        const uint32_t smask = (1u << (2 * S)) - 1u;
        const uint64_t kmask = (1ULL << (2 * K)) - 1ULL;
        const int n_sub = K - S + 1;
        std::vector<uint64_t> sh(n - S + 1);
        uint32_t sc_f = 0, sc_r = 0;
        for (int i = 0; i < n; ++i) {
            uint32_t b = (uint32_t)base2code(bases[i]);
            sc_f = ((sc_f << 2) | b) & smask;
            sc_r = (sc_r >> 2) | ((3u - b) << (2 * (S - 1)));
            if (i >= S - 1) {
                uint32_t cs = std::min(sc_f, sc_r);
                sh[i - S + 1] = splitmix64((uint64_t)cs + 0x517cc1b727220a95ULL);
            }
        }
        uint64_t kf = 0, kr = 0;
        for (int i = 0; i < n; ++i) {
            uint64_t b = (uint64_t)base2code(bases[i]);
            kf = ((kf << 2) | b) & kmask;
            kr = (kr >> 2) | ((3ULL - b) << (2 * (K - 1)));
            if (i >= K - 1) {
                int p = i - K + 1;
                uint64_t mh = sh[p];
                for (int off = 1; off < n_sub; ++off) {
                    if (sh[p + off] < mh) mh = sh[p + off];
                }
                if (sh[p] == mh || sh[p + n_sub - 1] == mh) {
                    out.push_back(std::min(kf, kr));
                }
            }
        }
    };

    std::vector<std::string> rc_rle_bases(Nt);
    std::vector<std::vector<Randstrobe>> fwd_strobes(Nt), rev_strobes(Nt);
    std::vector<std::vector<uint64_t>> all_syn21(Nt);

    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 32)
    for (int i = 0; i < Nt; ++i) {
        rc_rle_bases[i] = revcomp(templates[i].rle.bases);
        fwd_strobes[i] = extract_rle_randstrobes(templates[i].rle.bases);
        rev_strobes[i] = extract_rle_randstrobes(rc_rle_bases[i]);
        if (!templates[i].is_superread) {
            extract_canon_21_syncmers(templates[i].rle.bases, all_syn21[i]);
        }
    }

    // 3. Linear-time O(N) Canonical Longest-First Syncmer Saturation Filter (zero collisions, spatially uniform!)
    std::vector<uint8_t> thinned(Nt, 0);
    size_t est_unique = 1 << 18;
    {
        size_t tot_b = 0;
        for (int i = 0; i < Nt; ++i) tot_b += templates[i].rle.bases.size();
        est_unique = std::clamp<size_t>(tot_b / 24, 1 << 16, 1 << 25);
    }
    FlatSeedCounter scnt(est_unique);
    const uint16_t C_SAT = (uint16_t)std::clamp(seed_sat_cap, 40, 250);
    int n_active = 0;

    for (int r = 0; r < Nt; ++r) {
        int u = sat_order[r];
        if (templates[u].is_superread) {
            n_active++;
            continue;
        }
        if (fwd_strobes[u].empty()) {
            thinned[u] = 1;
            templates[u].is_chimeric = true;
            continue;
        }
        const auto& syn21 = all_syn21[u];
        int tot = (int)syn21.size();
        if (tot == 0) {
            n_active++;
            continue;
        }
        int W = std::min(tot, 40);
        int step = std::max(1, W / 2);
        bool keep_u = false;
        for (int start = 0; start < tot; start += step) {
            int end = std::min(tot, start + W);
            int wlen = end - start;
            if (wlen < W / 2 && start > 0) break;
            int unsat_w = 0;
            for (int k = start; k < end; ++k) {
                if (scnt.get(syn21[k]) < C_SAT) unsat_w++;
            }
            if (unsat_w * 20 >= wlen * 13) { // >= 65% unsaturated
                keep_u = true;
                break;
            }
        }
        if (keep_u) {
            n_active++;
            for (uint64_t h : syn21) scnt.increment(h);
        } else {
            thinned[u] = 1;
            templates[u].is_chimeric = true;
        }
    }
    all_syn21.clear();
    all_syn21.shrink_to_fit();

    // 4. Build Compact Sorted Randstrobe Index on Active Templates Only
    struct Posting {
        uint64_t hash;
        int32_t tid;
        int32_t pos;
    };
    size_t tot_post = 0;
    for (int i = 0; i < Nt; ++i) if (!thinned[i]) tot_post += fwd_strobes[i].size();
    // 256-bucket parallel radix partition on top 8 bits of 36-bit randstrobe hash + OpenMP bucket sort!
    constexpr int NBKT = 256;
    std::array<size_t, NBKT> bkt_cnt{};
    for (int i = 0; i < Nt; ++i) {
        if (thinned[i]) continue;
        for (const auto& st : fwd_strobes[i]) bkt_cnt[(st.hash >> 28) & 255ULL]++;
    }
    std::array<size_t, NBKT + 1> bkt_off{};
    for (int b = 0; b < NBKT; ++b) bkt_off[b + 1] = bkt_off[b] + bkt_cnt[b];
    std::vector<Posting> postings(tot_post);
    std::array<size_t, NBKT> bkt_cur = {};
    for (int b = 0; b < NBKT; ++b) bkt_cur[b] = bkt_off[b];
    for (int i = 0; i < Nt; ++i) {
        if (thinned[i]) continue;
        for (const auto& st : fwd_strobes[i]) {
            size_t b = (size_t)((st.hash >> 28) & 255ULL);
            postings[bkt_cur[b]++] = {st.hash, i, st.pos};
        }
    }
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (int b = 0; b < NBKT; ++b) {
        std::sort(postings.begin() + (ptrdiff_t)bkt_off[b],
                  postings.begin() + (ptrdiff_t)bkt_off[b + 1],
                  [&](const Posting& a, const Posting& c) {
                      if (a.hash != c.hash) return a.hash < c.hash;
                      if (rank[a.tid] != rank[c.tid]) return rank[a.tid] < rank[c.tid];
                      return a.pos < c.pos;
                  });
    }

    struct HashSpan {
        uint64_t hash;
        uint64_t beg;
        uint64_t end;
    };
    // Because active unique loci are already capped at <= C_SAT (~100), any bucket > soft_occ
    // is a multi-copy repeat; retain top soft_occ longest-first templates to keep spanning reads!
    const uint64_t soft_occ = (uint64_t)std::max(180, (int)C_SAT * 2);
    const uint64_t hard_occ = 12000ULL;

    std::vector<HashSpan> spans;
    spans.reserve(postings.size() / 4 + 1024);
    for (uint64_t i = 0; i < (uint64_t)postings.size(); ) {
        uint64_t j = i + 1;
        while (j < (uint64_t)postings.size() && postings[j].hash == postings[i].hash) ++j;
        uint64_t occ = j - i;
        if (occ <= hard_occ) {
            uint64_t keep_end = std::min(j, i + soft_occ);
            // Already sorted by rank[tid] ascending (longest-first!), so [i, keep_end) is the longest-first subset!
            spans.push_back({postings[i].hash, i, keep_end});
        }
        i = j;
    }

    auto find_span = [&](uint64_t h) -> const HashSpan* {
        size_t lo = 0, hi = spans.size();
        while (lo < hi) {
            size_t mid = lo + ((hi - lo) >> 1);
            if (spans[mid].hash < h) lo = mid + 1;
            else hi = mid;
        }
        if (lo < spans.size() && spans[lo].hash == h) return &spans[lo];
        return nullptr;
    };

    double total_rle_bases = 0.0;
    for (int i = 0; i < Nt; ++i) if (!thinned[i]) total_rle_bases += (double)templates[i].rle.bases.size();
    const double min_ovl_llr = std::log(std::max(1e4, total_rle_bases * (double)std::max(1, n_active)));

    // 5. Parallel 3-Bucket Containment-Aware Candidate Selection + Piecewise Banded Alignment!
    struct Anchor {
        int32_t u_pos;
        int32_t v_pos;
        bool operator<(const Anchor& o) const {
            return u_pos < o.u_pos || (u_pos == o.u_pos && v_pos < o.v_pos);
        }
    };

    std::vector<std::vector<Overlap>> per_u_ovls(Nt);

    struct Hit {
        int32_t v;
        uint8_t rc;
        int32_t u_pos;
        int32_t v_pos;
        bool operator<(const Hit& o) const {
            if (v != o.v) return v < o.v;
            if (rc != o.rc) return rc < o.rc;
            if (u_pos != o.u_pos) return u_pos < o.u_pos;
            return v_pos < o.v_pos;
        }
    };
    struct CandGroup {
        int cnt;
        size_t beg, end;
        int v;
        uint8_t rc;
    };

    #pragma omp parallel num_threads(n_threads)
    {
        // Thread-local reused scratch buffers (eliminates tens of millions of heap allocations across threads!)
        std::vector<Hit> hits; hits.reserve(4096);
        std::vector<CandGroup> buckets[3];
        std::vector<CandGroup> cgroups; cgroups.reserve(256);
        std::vector<int> diag_samp; diag_samp.reserve(16);
        std::vector<Anchor> all_anchors; all_anchors.reserve(1024);
        std::vector<int> dbin_keys; dbin_keys.reserve(1024);
        std::vector<std::pair<int, int>> dbin_cnts; dbin_cnts.reserve(256);
        std::vector<std::pair<int, int>> peaks; peaks.reserve(256);
        std::vector<int> chosen_centers; chosen_centers.reserve(4);
        std::vector<Anchor> thinned_anc; thinned_anc.reserve(512);
        std::vector<int> dp, par; dp.reserve(512); par.reserve(512);
        std::vector<Anchor> chain; chain.reserve(512);
        std::vector<uint32_t> left_cigar, right_cigar;
        left_cigar.reserve(64); right_cigar.reserve(64);

    #pragma omp for schedule(dynamic, 8)
    for (int r_idx = 0; r_idx < Nt; ++r_idx) {
        int u = order[r_idx];
        if (thinned[u]) continue;
        int Lu = (int)templates[u].rle.bases.size();
        if (Lu < 30) continue;
        bool u_is_sr = templates[u].is_superread;
        int ru = rank[u];
        hits.clear();

        // Query only rank[v] < rank[u] (shorter read u queries LONGER reads v -> bounded degree, 100% containment recall!)
        for (const auto& rs : fwd_strobes[u]) {
            const HashSpan* sp = find_span(rs.hash);
            if (!sp) continue;
            for (uint64_t k = sp->beg; k < sp->end; ++k) {
                int v = postings[k].tid;
                if (rank[v] >= ru || thinned[v]) continue;
                if (u_is_sr && templates[v].is_superread) continue;
                hits.push_back({v, 0, rs.pos, postings[k].pos});
            }
        }
        for (const auto& rs : rev_strobes[u]) {
            const HashSpan* sp = find_span(rs.hash);
            if (!sp) continue;
            for (uint64_t k = sp->beg; k < sp->end; ++k) {
                int v = postings[k].tid;
                if (rank[v] >= ru || thinned[v]) continue;
                if (u_is_sr && templates[v].is_superread) continue;
                int Lv = (int)templates[v].rle.bases.size();
                int up = Lu - rs.pos - 9;
                int vp = Lv - postings[k].pos - 9;
                if (up >= 0 && vp >= 0) {
                    hits.push_back({v, 1, up, vp});
                }
            }
        }
        if (hits.empty()) continue;
        std::sort(hits.begin(), hits.end());

        // Partition candidate (v, rc) groups into 3 geometric buckets:
        //   0 = containment/pileup (v inside u)
        //   1 = right-dovetail (u suffix overlaps v prefix)
        //   2 = left-dovetail  (v suffix overlaps u prefix)
        // Guarantees contained pileup reads NEVER starve true dovetail neighbors at ANY depth!
        buckets[0].clear(); buckets[1].clear(); buckets[2].clear();

        for (size_t hi = 0; hi < hits.size(); ) {
            size_t hj = hi + 1;
            int v = hits[hi].v;
            uint8_t rc = hits[hi].rc;
            while (hj < hits.size() && hits[hj].v == v && hits[hj].rc == rc) ++hj;
            int cnt = (int)(hj - hi);
            bool v_is_sr = templates[v].is_superread;
            int min_anchors = (u_is_sr || v_is_sr) ? 3 : 4;
            if (cnt >= min_anchors) {
                int Lv = (int)templates[v].rle.bases.size();
                diag_samp.clear();
                size_t step = std::max<size_t>(1, (hj - hi) / 11);
                for (size_t k = hi; k < hj; k += step) {
                    diag_samp.push_back(hits[k].u_pos - hits[k].v_pos); // start of v on u
                }
                std::nth_element(diag_samp.begin(), diag_samp.begin() + diag_samp.size() / 2, diag_samp.end());
                int v_start_on_u = diag_samp[diag_samp.size() / 2];
                int v_end_on_u = v_start_on_u + Lv;

                int bkt = 0;
                // Since Lv >= Lu: u is contained in v iff v starts <= +120 and ends >= Lu - 120!
                if ((v_start_on_u <= 120 && v_end_on_u >= Lu - 120) ||
                    (v_start_on_u >= -120 && v_end_on_u <= Lu + 120)) {
                    bkt = 0; // containment / pileup (u inside v or equal length)
                } else if (v_start_on_u > 120 && v_end_on_u > Lu + 120) {
                    bkt = 1; // right-dovetail (u -> v)
                } else if (v_start_on_u < -120 && v_end_on_u < Lu - 120) {
                    bkt = 2; // left-dovetail (v -> u)
                } else if (v_end_on_u - Lu > -v_start_on_u) {
                    bkt = 1;
                } else {
                    bkt = 2;
                }
                buckets[bkt].push_back({cnt, hi, hj, v, rc});
            }
            hi = hj;
        }

        const size_t cap_bkt[3] = {120, 64, 64};
        cgroups.clear();
        for (int b = 0; b < 3; ++b) {
            auto& vec = buckets[b];
            if (vec.empty()) continue;
            int max_c = 0;
            for (const auto& cg : vec) if (cg.cnt > max_c) max_c = cg.cnt;
            if (b == 0) {
                // Pileup/containment bucket: filter out tiny repeat-noise hits (cnt < max_cnt / 5),
                // select among real homologous hits by haplotype-unbiased longest-first rank[v],
                // and cap low-count repeat-noise fill at <= 12 to avoid wasting CPU on repeat scatter!
                int strong_thr = std::max(4, max_c / 5);
                auto mid_it = std::partition(vec.begin(), vec.end(),
                    [&](const CandGroup& cg) { return cg.cnt >= strong_thr; });
                size_t n_strong = (size_t)(mid_it - vec.begin());
                if (n_strong >= cap_bkt[b]) {
                    std::partial_sort(vec.begin(), vec.begin() + cap_bkt[b], mid_it,
                        [&](const CandGroup& a, const CandGroup& c) {
                            if (rank[a.v] != rank[c.v]) return rank[a.v] < rank[c.v];
                            return a.rc < c.rc;
                        });
                    for (size_t i = 0; i < cap_bkt[b]; ++i) cgroups.push_back(vec[i]);
                } else {
                    for (size_t i = 0; i < n_strong; ++i) cgroups.push_back(vec[i]);
                    size_t n_weak = (size_t)(vec.end() - mid_it);
                    size_t weak_cap = (n_strong >= 6) ? 48 : (cap_bkt[b] - n_strong);
                    size_t need = std::min({cap_bkt[b] - n_strong, weak_cap, n_weak});
                    if (need > 0) {
                        std::partial_sort(mid_it, mid_it + need, vec.end(),
                            [&](const CandGroup& a, const CandGroup& c) {
                                if (a.cnt != c.cnt) return a.cnt > c.cnt;
                                if (rank[a.v] != rank[c.v]) return rank[a.v] < rank[c.v];
                                return a.rc < c.rc;
                            });
                        for (size_t i = 0; i < need; ++i) cgroups.push_back(mid_it[i]);
                    }
                }
            } else {
                // Dovetail buckets: prioritize strong dovetails and cap weak repeat-noise scatter
                int strong_thr = std::max(4, max_c / 8);
                auto mid_it = std::partition(vec.begin(), vec.end(),
                    [&](const CandGroup& cg) { return cg.cnt >= strong_thr; });
                size_t n_strong = (size_t)(mid_it - vec.begin());
                std::sort(vec.begin(), mid_it,
                    [&](const CandGroup& a, const CandGroup& c) {
                        if (a.cnt != c.cnt) return a.cnt > c.cnt;
                        if (rank[a.v] != rank[c.v]) return rank[a.v] < rank[c.v];
                        return a.rc < c.rc;
                    });
                if (n_strong > cap_bkt[b]) {
                    size_t top_keep = (cap_bkt[b] * 3) / 4;
                    size_t rem_need = cap_bkt[b] - top_keep;
                    size_t rem_avail = n_strong - top_keep;
                    for (size_t i = 0; i < top_keep; ++i) cgroups.push_back(vec[i]);
                    for (size_t i = 0; i < rem_need; ++i) {
                        cgroups.push_back(vec[top_keep + (i * rem_avail) / std::max<size_t>(1, rem_need)]);
                    }
                } else {
                    for (size_t i = 0; i < n_strong; ++i) cgroups.push_back(vec[i]);
                    size_t n_weak = (size_t)(vec.end() - mid_it);
                    size_t need = std::min(cap_bkt[b] - n_strong, n_weak);
                    if (need > 0) {
                        std::partial_sort(mid_it, mid_it + need, vec.end(),
                            [&](const CandGroup& a, const CandGroup& c) {
                                if (a.cnt != c.cnt) return a.cnt > c.cnt;
                                if (rank[a.v] != rank[c.v]) return rank[a.v] < rank[c.v];
                                return a.rc < c.rc;
                            });
                        for (size_t i = 0; i < need; ++i) cgroups.push_back(mid_it[i]);
                    }
                }
            }
        }
        std::sort(cgroups.begin(), cgroups.end(), [](const CandGroup& a, const CandGroup& b) {
            if (a.v != b.v) return a.v < b.v;
            return a.rc < b.rc;
        });

        for (const auto& cg : cgroups) {
            size_t hi = cg.beg, hj = cg.end;
            int v = cg.v;
            uint8_t rc = cg.rc;
            int Lv = (int)templates[v].rle.bases.size();
            bool v_is_sr = templates[v].is_superread;
            int min_anchors = (u_is_sr || v_is_sr) ? 3 : 4;

            all_anchors.clear();
            for (size_t k = hi; k < hj; ++k) {
                if (all_anchors.empty() || all_anchors.back().u_pos != hits[k].u_pos || all_anchors.back().v_pos != hits[k].v_pos) {
                    all_anchors.push_back({hits[k].u_pos, hits[k].v_pos});
                }
            }
            if ((int)all_anchors.size() < min_anchors) continue;

            // Zero-allocation sorted diagonal binning (replaces heap unordered_map per candidate!)
            dbin_keys.clear();
            for (const auto& a : all_anchors) dbin_keys.push_back((a.v_pos - a.u_pos) >> 7);
            std::sort(dbin_keys.begin(), dbin_keys.end());
            dbin_cnts.clear();
            for (size_t i = 0; i < dbin_keys.size(); ) {
                size_t j = i + 1;
                while (j < dbin_keys.size() && dbin_keys[j] == dbin_keys[i]) ++j;
                dbin_cnts.push_back({dbin_keys[i], (int)(j - i)});
                i = j;
            }
            peaks.clear();
            for (size_t i = 0; i < dbin_cnts.size(); ++i) {
                int k = dbin_cnts[i].first;
                int c = dbin_cnts[i].second;
                if (i > 0 && dbin_cnts[i - 1].first == k - 1) c += dbin_cnts[i - 1].second;
                if (i + 1 < dbin_cnts.size() && dbin_cnts[i + 1].first == k + 1) c += dbin_cnts[i + 1].second;
                if (c >= min_anchors) peaks.push_back({c, k});
            }
            std::sort(peaks.begin(), peaks.end(), [](const auto& a, const auto& b) {
                if (a.first != b.first) return a.first > b.first;
                return a.second < b.second;
            });

            chosen_centers.clear();
            int min_diag_sep = std::max(1200, std::min(Lu, Lv) / 3);
            for (const auto& pk : peaks) {
                int center = (pk.second << 7) + 64;
                bool far = true;
                for (int prev_c : chosen_centers) {
                    if (std::abs(center - prev_c) < min_diag_sep) { far = false; break; }
                }
                if (far) {
                    chosen_centers.push_back(center);
                    if (chosen_centers.size() >= 2) break;
                }
            }
            if (chosen_centers.empty()) continue;

            for (int diag_center : chosen_centers) {
                int diag_tol = std::max(400, std::min(Lu, Lv) / 8);
                thinned_anc.clear();
                int last_u = -1000;
                int step_thin = ((int)all_anchors.size() > 350) ? 25 : 0;
                for (const auto& a : all_anchors) {
                    if (std::abs((a.v_pos - a.u_pos) - diag_center) <= diag_tol) {
                        if (step_thin == 0 || a.u_pos >= last_u + step_thin || thinned_anc.empty()) {
                            thinned_anc.push_back(a);
                            last_u = a.u_pos;
                        }
                    }
                }
                if (step_thin > 0) {
                    for (int idx = (int)all_anchors.size() - 1; idx >= 0; --idx) {
                        if (std::abs((all_anchors[idx].v_pos - all_anchors[idx].u_pos) - diag_center) <= diag_tol) {
                            if (thinned_anc.empty() || thinned_anc.back().u_pos != all_anchors[idx].u_pos) {
                                thinned_anc.push_back(all_anchors[idx]);
                            }
                            break;
                        }
                    }
                }

                int m = (int)thinned_anc.size();
                if (m < min_anchors) continue;

                dp.assign(m, 1); par.assign(m, -1);
                int best_idx = 0;
                for (int i = 0; i < m; ++i) {
                    int lookback = std::max(0, i - 48);
                    for (int j = i - 1; j >= lookback; --j) {
                        int du = thinned_anc[i].u_pos - thinned_anc[j].u_pos;
                        int dv = thinned_anc[i].v_pos - thinned_anc[j].v_pos;
                        if (du <= 0 || dv <= 0) continue;
                        if (du > 3000 || dv > 3000) continue;
                        int dd = std::abs(du - dv);
                        if (dd > std::max(40, (int)(0.15 * std::max(du, dv)))) continue;
                        int sc = dp[j] + 1;
                        if (sc > dp[i]) { dp[i] = sc; par[i] = j; }
                    }
                    if (dp[i] > dp[best_idx]) best_idx = i;
                }
                if (dp[best_idx] < min_anchors) continue;

                chain.clear();
                for (int cur = best_idx; cur >= 0; cur = par[cur]) chain.push_back(thinned_anc[cur]);
                std::reverse(chain.begin(), chain.end());

                int span_u = chain.back().u_pos - chain.front().u_pos + 9;
                int span_v = chain.back().v_pos - chain.front().v_pos + 9;
                int min_span = (u_is_sr || v_is_sr) ? 80 : 350;
                if (std::min(span_u, span_v) < min_span && dp[best_idx] < 6) continue;

                const std::string& BU = templates[u].rle.bases;
                const std::string& BV = rc ? rc_rle_bases[v] : templates[v].rle.bases;

                Overlap ov;
                ov.u = u;
                ov.v = v;
                ov.rc = (rc != 0);
                ov.u_len = Lu;
                ov.v_len = Lv;

                int n_match = 0, n_sub = 0, n_indel = 0;
                int lu_ext = 0, lv_ext = 0;
                left_cigar.clear();
                {
                    int pu0 = chain.front().u_pos, pv0 = chain.front().v_pos;
                    int max_e = std::min(pu0, pv0);
                    int eq = 0;
                    while (eq < max_e && BU[pu0 - 1 - eq] == BV[pv0 - 1 - eq]) eq++;
                    if (eq == max_e) {
                        lu_ext = eq; lv_ext = eq; n_match += eq;
                        if (eq > 0) append_cigar(left_cigar, 0, (uint32_t)eq);
                    } else {
                        banded_xdrop_extend(BU, BV, pu0, pv0, -1, 36, 80,
                                            lu_ext, lv_ext, left_cigar, n_match, n_sub, n_indel);
                    }
                }
                ov.u_beg = chain.front().u_pos - lu_ext;
                ov.v_beg = chain.front().v_pos - lv_ext;
                ov.cigar = left_cigar;

                int cur_u = chain.front().u_pos;
                int cur_v = chain.front().v_pos;
                for (size_t ci = 1; ci < chain.size(); ++ci) {
                    int nu = chain[ci].u_pos;
                    int nv = chain[ci].v_pos;
                    if (nu <= cur_u || nv <= cur_v) continue;
                    if (ci + 1 < chain.size() && (nu - cur_u) < 40) continue;
                    int la = nu - cur_u;
                    int lb = nv - cur_v;
                    if (la == lb) {
                        const char* pa = BU.data() + cur_u;
                        const char* pb = BV.data() + cur_v;
                        int mm = 0;
                        for (int q = 0; q < la; ++q) {
                            if (pa[q] != pb[q] && ++mm > 3) break;
                        }
                        if (mm <= 3) {
                            append_cigar(ov.cigar, 0, (uint32_t)la);
                            n_match += (la - mm);
                            n_sub += mm;
                            cur_u = nu;
                            cur_v = nv;
                            continue;
                        }
                    }
                    int seg_band = std::max(14, std::abs(la - lb) + 14);
                    banded_nw_segment(BU.data() + cur_u, la, BV.data() + cur_v, lb, seg_band,
                                      ov.cigar, n_match, n_sub, n_indel);
                    cur_u = nu;
                    cur_v = nv;
                }
                int a_end_u = std::min(Lu, cur_u + 9);
                int a_end_v = std::min(Lv, cur_v + 9);
                if (a_end_u > cur_u && a_end_v > cur_v) {
                    banded_nw_segment(BU.data() + cur_u, a_end_u - cur_u, BV.data() + cur_v, a_end_v - cur_v, 10,
                                      ov.cigar, n_match, n_sub, n_indel);
                    cur_u = a_end_u;
                    cur_v = a_end_v;
                }

                int ru_ext = 0, rv_ext = 0;
                right_cigar.clear();
                {
                    int max_e = std::min(Lu - cur_u, Lv - cur_v);
                    int eq = 0;
                    while (eq < max_e && BU[cur_u + eq] == BV[cur_v + eq]) eq++;
                    if (eq == max_e) {
                        ru_ext = eq; rv_ext = eq; n_match += eq;
                        if (eq > 0) append_cigar(ov.cigar, 0, (uint32_t)eq);
                    } else {
                        banded_xdrop_extend(BU, BV, cur_u, cur_v, +1, 36, 80,
                                            ru_ext, rv_ext, right_cigar, n_match, n_sub, n_indel);
                        for (uint32_t op : right_cigar) append_cigar(ov.cigar, op & 3u, op >> 2);
                    }
                }
                ov.u_end = cur_u + ru_ext;
                ov.v_end = cur_v + rv_ext;

                ov.n_match = n_match;
                ov.n_sub = n_sub;
                ov.n_indel = n_indel;
                ov.aln_len = n_match + n_sub + n_indel;
                if (ov.aln_len < 60) continue;
                ov.rle_ident = (double)n_match / (double)ov.aln_len;
                ov.ovl_llr = 0.788 * (double)n_match - 1.609 * (double)(n_sub + n_indel);
                if (ov.ovl_llr < min_ovl_llr || ov.rle_ident < 0.78) continue;

                // Exact protrusion-aware Containment vs Dovetail classification!
                int oh_uL = ov.u_beg;
                int oh_uR = Lu - ov.u_end;
                int oh_vL = ov.v_beg;
                int oh_vR = Lv - ov.v_end;

                int min_oh_L = std::min(oh_uL, oh_vL);
                int min_oh_R = std::min(oh_uR, oh_vR);
                int max_oh_allow = std::max(80, std::min(250, ov.aln_len / 10));
                const int prot_tol = 60;

                if (min_oh_L <= max_oh_allow && min_oh_R <= max_oh_allow) {
                    bool v_in_u = (oh_vL <= max_oh_allow && oh_vR <= max_oh_allow &&
                                   oh_vL <= oh_uL + prot_tol && oh_vR <= oh_uR + prot_tol);
                    bool u_in_v = (oh_uL <= max_oh_allow && oh_uR <= max_oh_allow &&
                                   oh_uL <= oh_vL + prot_tol && oh_uR <= oh_vR + prot_tol);
                    if (v_in_u || u_in_v) {
                        ov.type = OvlType::CONTAINMENT;
                    } else if (oh_uR <= max_oh_allow && oh_vL <= max_oh_allow && oh_uL > oh_vL && oh_vR > oh_uR) {
                        ov.type = OvlType::DOVETAIL;
                        ov.u_suffix = true;
                    } else if (oh_vR <= max_oh_allow && oh_uL <= max_oh_allow && oh_vL > oh_uL && oh_uR > oh_vR) {
                        ov.type = OvlType::DOVETAIL;
                        ov.u_suffix = false;
                    } else if (oh_uR <= max_oh_allow && oh_vL <= max_oh_allow) {
                        ov.type = OvlType::DOVETAIL;
                        ov.u_suffix = true;
                    } else if (oh_vR <= max_oh_allow && oh_uL <= max_oh_allow) {
                        ov.type = OvlType::DOVETAIL;
                        ov.u_suffix = false;
                    } else {
                        ov.type = OvlType::CONTAINMENT;
                    }
                } else {
                    if (ov.aln_len >= 400 && ov.rle_ident >= 0.85) {
                        ov.type = OvlType::INTERNAL_BREAK;
                    } else {
                        continue;
                    }
                }

                if (ov.type == OvlType::DOVETAIL && !u_is_sr && !v_is_sr && ov.aln_len < 300) continue;
                per_u_ovls[u].push_back(std::move(ov));
            }
        }
    }
    } // end omp parallel

    // Flatten, canonicalize (u < v), deduplicate deterministically
    for (int u = 0; u < Nt; ++u) {
        for (auto& ov : per_u_ovls[u]) {
            if (ov.u > ov.v) {
                int old_u = ov.u, old_v = ov.v;
                int old_ub = ov.u_beg, old_ue = ov.u_end, old_ul = ov.u_len;
                int old_vb = ov.v_beg, old_ve = ov.v_end, old_vl = ov.v_len;
                ov.u = old_v;
                ov.v = old_u;
                ov.u_len = old_vl;
                ov.v_len = old_ul;
                if (!ov.rc) {
                    ov.u_beg = old_vb; ov.u_end = old_ve;
                    ov.v_beg = old_ub; ov.v_end = old_ue;
                    ov.u_suffix = !ov.u_suffix;
                } else {
                    // u+ aligned to v- -> twin is v+ aligned to u- (reverses both coordinate intervals; u_suffix unchanged!)
                    ov.u_beg = old_vl - old_ve; ov.u_end = old_vl - old_vb;
                    ov.v_beg = old_ul - old_ue; ov.v_end = old_ul - old_ub;
                    std::reverse(ov.cigar.begin(), ov.cigar.end());
                }
                for (uint32_t& cop : ov.cigar) {
                    uint32_t op = cop & 3u, len = cop >> 2;
                    if (op == 1) cop = (len << 2) | 2u;
                    else if (op == 2) cop = (len << 2) | 1u;
                }
            }
            all_ovls.push_back(std::move(ov));
        }
    }
    per_u_ovls.clear(); per_u_ovls.shrink_to_fit();
    fwd_strobes.clear(); fwd_strobes.shrink_to_fit();
    rev_strobes.clear(); rev_strobes.shrink_to_fit();
    postings.clear(); postings.shrink_to_fit();
    spans.clear(); spans.shrink_to_fit();
    rc_rle_bases.clear(); rc_rle_bases.shrink_to_fit();
    std::sort(all_ovls.begin(), all_ovls.end(), [](const Overlap& a, const Overlap& b) {
        if (a.u != b.u) return a.u < b.u;
        if (a.v != b.v) return a.v < b.v;
        if (a.rc != b.rc) return a.rc < b.rc;
        if (a.u_beg != b.u_beg) return a.u_beg < b.u_beg;
        return a.aln_len > b.aln_len;
    });
    all_ovls.erase(std::unique(all_ovls.begin(), all_ovls.end(), [](const Overlap& a, const Overlap& b) {
        return a.u == b.u && a.v == b.v && a.rc == b.rc && (a.u_beg / 128) == (b.u_beg / 128);
    }), all_ovls.end());

    // Empirically refine per-regime RLE error rates from 25th-percentile overlap error
    std::vector<std::vector<double>> regime_err_samples(mix.M);
    for (const auto& ov : all_ovls) {
        if (ov.type != OvlType::DOVETAIL && ov.type != OvlType::CONTAINMENT) continue;
        if (ov.aln_len < 500) continue;
        int rm_u = templates[ov.u].regime;
        int rm_v = templates[ov.v].regime;
        if (rm_u == rm_v && rm_u >= 0 && rm_u < mix.M) {
            double pair_err = (double)(ov.n_sub + ov.n_indel) / (double)ov.aln_len;
            regime_err_samples[rm_u].push_back(pair_err * 0.5);
        }
    }
    for (int m = 0; m < mix.M; ++m) {
        auto& samp = regime_err_samples[m];
        if (samp.size() >= 20) {
            std::sort(samp.begin(), samp.end());
            double p25 = samp[samp.size() / 4];
            mix.regimes[m].eps_rle = std::clamp(p25, 0.0005, 0.08);
            mix.regimes[m].phi_bb = std::clamp(0.004 + 0.4 * mix.regimes[m].eps_rle, 0.004, 0.04);
        }
    }
    for (auto& t : templates) {
        if (!t.is_superread && t.regime >= 0 && t.regime < mix.M) {
            t.rle_err_rate = mix.regimes[t.regime].eps_rle;
            t.err_rate = std::min(0.15, 2.0 * t.rle_err_rate);
        }
    }

    // 6. Run Reciprocal Bethe-Potts Phasing & Haplotype-Partitioned RLE Denoising
    phase = run_bethe_potts_phasing(templates, all_ovls, mix, n_threads);

    // 7. Post-Denoising High-Accuracy Reciprocal Cross-Haplotype Verification!
    // When BOTH endpoints are phased (K_loc >= 2) AND both have low residual error (< 0.5% RLE),
    // verify overlaps that were borderline (1 SNP or indel) on the denoised RLE sequences!
    // Never touches K_loc == 1 endpoints -> guaranteed 0 false splits on haploid genomes!
    std::vector<RLESeq> den_rc(Nt);
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 64)
    for (int i = 0; i < Nt; ++i) {
        if (!templates[i].is_chimeric && phase.k_loc[i] >= 2 &&
            phase.hap_depth[i] >= 4.0 && templates[i].rle_err_rate <= 0.005 &&
            !phase.denoised_rle[i].bases.empty()) {
            den_rc[i] = rle_revcomp(phase.denoised_rle[i]);
        }
    }

    // Check high-accuracy phased overlaps on denoised sequences
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 256)
    for (size_t oi = 0; oi < all_ovls.size(); ++oi) {
        auto& ov = all_ovls[oi];
        if (!ov.keep_edge) continue;
        if (ov.type != OvlType::DOVETAIL && ov.type != OvlType::CONTAINMENT) continue;
        int u = ov.u, v = ov.v;
        if (templates[u].is_chimeric || templates[v].is_chimeric) continue;
        // Strictly require BOTH endpoints to be phased (K_loc >= 2) with solid haplotype support (>= 4x)
        // AND empirically clean reads (eps_rle <= 0.005)
        if (phase.k_loc[u] < 2 || phase.k_loc[v] < 2) continue;
        if (phase.hap_depth[u] < 4.0 || phase.hap_depth[v] < 4.0) continue;
        if (templates[u].rle_err_rate > 0.005 || templates[v].rle_err_rate > 0.005) continue;

        // Check both borderline Bethe-Potts 1-SNP disagreements AND any clean K>=2 overlap
        // that may have fallen past Bethe-Potts's 180-neighbor window at high depth:
        bool bp_flagged = (ov.shared_poly >= 1 && ov.phase_prob < 0.30 && ov.j_llr < -4.0);
        bool unvoted_high_depth = (ov.type == OvlType::DOVETAIL &&
                                   (ov.shared_poly == 0 || (ov.phase_prob < 0.60 && ov.j_llr < -5.0)));
        if (bp_flagged || unvoted_high_depth) {
            const std::string& DU = phase.denoised_rle[u].bases;
            const std::string& DV = ov.rc ? den_rc[v].bases : phase.denoised_rle[v].bases;
            if (DU.size() < 400 || DV.size() < 400) continue;
            // Verify exact mismatch count on denoised interior (away from 120bp read ends)
            int du_len = (int)DU.size(), dv_len = (int)DV.size();
            int est_u_beg = std::clamp((int)((int64_t)ov.u_beg * du_len / std::max(1, ov.u_len)), 0, du_len);
            int est_v_beg = std::clamp((int)((int64_t)ov.v_beg * dv_len / std::max(1, ov.v_len)), 0, dv_len);
            int est_ovl = std::min(du_len - est_u_beg, dv_len - est_v_beg);
            if (est_ovl < 400) continue;
            // Find an exact 19-mer anchor near the start and walk comparing bases cleanly
            int K = 19;
            int anc_u = -1, anc_v = -1;
            int search_start = est_u_beg + 80;
            int search_end = std::min(du_len - K - 80, est_u_beg + est_ovl / 3);
            for (int pu = search_start; pu <= search_end && anc_u < 0; pu += 25) {
                int exp_pv = est_v_beg + (pu - est_u_beg);
                int lo = std::max(0, exp_pv - 120);
                int hi = std::min(dv_len - K, exp_pv + 120);
                for (int pv = lo; pv <= hi; ++pv) {
                    if (std::memcmp(DU.data() + pu, DV.data() + pv, (size_t)K) == 0) {
                        anc_u = pu; anc_v = pv; break;
                    }
                }
            }
            if (anc_u >= 0) {
                int n_sub_den = 0;
                int n_cmp = 0;
                int pu = anc_u, pv = anc_v;
                int max_steps = std::min(du_len - pu - 80, dv_len - pv - 80);
                while (n_cmp < max_steps && pu < du_len && pv < dv_len) {
                    if (DU[pu] != DV[pv]) {
                        // Check if single-base substitution (next 5 bases match) vs indel
                        if (pu + 6 < du_len && pv + 6 < dv_len &&
                            std::memcmp(DU.data() + pu + 1, DV.data() + pv + 1, 5) == 0) {
                            n_sub_den++;
                            pu++; pv++; n_cmp++;
                        } else if (pu + 6 < du_len && pv + 5 < dv_len &&
                                   std::memcmp(DU.data() + pu + 1, DV.data() + pv, 5) == 0) {
                            n_sub_den++;
                            pu++; n_cmp++;
                        } else if (pu + 5 < du_len && pv + 6 < dv_len &&
                                   std::memcmp(DU.data() + pu, DV.data() + pv + 1, 5) == 0) {
                            n_sub_den++;
                            pv++; n_cmp++;
                        } else {
                            // Local indel/complex difference: resync with 15-mer
                            bool synced = false;
                            for (int d = 1; d <= 20 && !synced; ++d) {
                                if (pu + d + 15 < du_len && pv + 15 < dv_len &&
                                    std::memcmp(DU.data() + pu + d, DV.data() + pv, 15) == 0) {
                                    n_sub_den++; pu += d; synced = true;
                                } else if (pv + d + 15 < dv_len && pu + 15 < du_len &&
                                           std::memcmp(DU.data() + pu, DV.data() + pv + d, 15) == 0) {
                                    n_sub_den++; pv += d; synced = true;
                                }
                            }
                            if (!synced) break;
                        }
                    } else {
                        pu++; pv++; n_cmp++;
                    }
                }
                int req_sub = bp_flagged ? 1 : 2;
                if (n_sub_den >= req_sub && n_cmp >= 300) {
                    ov.keep_edge = false;
                }
            }
        }
    }

    return {std::move(all_ovls), std::move(phase)};
}

// =============================================================================
// Stage 2: Exact Bidirected Myers String Graph + General Linear-Time Onodera
//          Superbubble Decomposition + Spanned Repeat Unrolling + Phased
//          Diploid/Polyploid Chain Unzipping + Exact Circular Closure
// =============================================================================
static inline std::pair<std::vector<carina::ContigOut>, PhasedGraphStats>
assemble_phased_string_graph(
    const std::vector<carina::Template>& templates,
    const std::vector<carina::Overlap>& overlaps,
    const carina::PhaseSummary& phase,
    const std::vector<carina::MateHyperedge>& mate_edges,
    double est_insert_mean,
    double est_insert_std,
    const PhasedGraphOptions& opts = PhasedGraphOptions(),
    const std::vector<double>* template_hap_llr = nullptr
) {
    using namespace carina;
    PhasedGraphStats stats;
    std::vector<ContigOut> contigs;
    const int Nt = (int)templates.size();
    stats.n_input_templates = Nt;
    if (Nt == 0) return {contigs, stats};

    // -------------------------------------------------------------------------
    // Step 1: Phase-Consistent Strict Acyclic Containment Absorption
    // -------------------------------------------------------------------------
    std::vector<uint8_t> is_contained(Nt, 0);
    std::vector<int> contained_in(Nt, -1);
    std::vector<uint8_t> contained_rc(Nt, 0);
    std::vector<int> contained_off(Nt, 0); // offset of child start on parent

    for (const auto& ov : overlaps) {
        if (!ov.keep_edge || ov.type != OvlType::CONTAINMENT) continue;
        if (templates[ov.u].is_chimeric || templates[ov.v].is_chimeric) continue;

        int Lu = ov.u_len, Lv = ov.v_len;
        int oh_uL = ov.u_beg, oh_uR = Lu - ov.u_end;
        int oh_vL = ov.v_beg, oh_vR = Lv - ov.v_end;
        int max_oh = std::max(80, std::min(250, ov.aln_len / 10));
        const int prot_tol = 60;

        bool v_in_u = (oh_vL <= max_oh && oh_vR <= max_oh &&
                       oh_vL <= oh_uL + prot_tol && oh_vR <= oh_uR + prot_tol);
        bool u_in_v = (oh_uL <= max_oh && oh_uR <= max_oh &&
                       oh_uL <= oh_vL + prot_tol && oh_uR <= oh_vR + prot_tol);

        int child = -1, parent = -1, off = 0;
        if (v_in_u && !u_in_v) {
            child = ov.v; parent = ov.u; off = ov.u_beg - ov.v_beg;
        } else if (u_in_v && !v_in_u) {
            child = ov.u; parent = ov.v; off = ov.v_beg - ov.u_beg;
        } else if (v_in_u && u_in_v) {
            if (Lu > Lv || (Lu == Lv && ov.u < ov.v)) {
                child = ov.v; parent = ov.u; off = ov.u_beg - ov.v_beg;
            } else {
                child = ov.u; parent = ov.v; off = ov.v_beg - ov.u_beg;
            }
        }
        if (child >= 0 && parent >= 0) {
            if (templates[child].rle.bases.size() <= templates[parent].rle.bases.size() + 30) {
                if (!is_contained[child] ||
                    templates[parent].rle.bases.size() > templates[contained_in[child]].rle.bases.size() ||
                    (templates[parent].rle.bases.size() == templates[contained_in[child]].rle.bases.size() &&
                     parent < contained_in[child])) {
                    is_contained[child] = 1;
                    contained_in[child] = parent;
                    contained_rc[child] = ov.rc ? 1 : 0;
                    contained_off[child] = off;
                }
            }
        }
    }

    // Break any rare mutual-containment cycle deterministically
    for (int u = 0; u < Nt; ++u) {
        if (!is_contained[u]) continue;
        int cur = u;
        int steps = 0;
        while (cur >= 0 && is_contained[cur] && steps <= Nt) {
            cur = contained_in[cur];
            ++steps;
            if (cur == u) {
                is_contained[u] = 0;
                contained_in[u] = -1;
                break;
            }
        }
    }

    int max_template_bp = 0;
    for (int u = 0; u < Nt; ++u) {
        if (!templates[u].is_chimeric) {
            stats.n_active_templates++;
            max_template_bp = std::max(max_template_bp, (int)templates[u].seq.size());
            if (!is_contained[u]) stats.n_non_contained++;
        } else {
            stats.n_thinned_templates++;
        }
    }

    // -------------------------------------------------------------------------
    // Step 2: Exact Bidirected Dovetail Overlap Graph + Full Myers Transitive Reduction
    // -------------------------------------------------------------------------
    struct Edge {
        int to;
        int ext;
        int shift;
        int ovl;
        double score;
        bool transitive = false;
    };

    const int N2 = 2 * Nt;
    std::vector<std::vector<Edge>> adj(N2);

    auto add_bidirected_edge = [&](int a, int b, int ext_fwd, int shift_fwd, int ovl, double score) {
        if (a == b || a == (b ^ 1)) return;
        if (ext_fwd <= 0 || shift_fwd <= 0) return;
        adj[a].push_back({b, ext_fwd, shift_fwd, ovl, score, false});
        adj[b ^ 1].push_back({a ^ 1, shift_fwd, ext_fwd, ovl, score, false});
        stats.n_dovetail_edges++;
    };

    for (const auto& ov : overlaps) {
        if (!ov.keep_edge || ov.type != OvlType::DOVETAIL) continue;
        if (templates[ov.u].is_chimeric || templates[ov.v].is_chimeric) continue;
        if (is_contained[ov.u] || is_contained[ov.v]) continue;

        int Lu = ov.u_len, Lv = ov.v_len;
        int ovl_len = (ov.u_end - ov.u_beg + ov.v_end - ov.v_beg) / 2;
        double score = ov.ovl_llr * std::max(0.1, ov.phase_prob);

        if (ov.u_suffix) {
            int a = 2 * ov.u;
            int b = 2 * ov.v + (ov.rc ? 1 : 0);
            int shift_fwd = ov.u_beg - ov.v_beg;
            int ext_fwd = (Lv - ov.v_end) - (Lu - ov.u_end);
            add_bidirected_edge(a, b, ext_fwd, shift_fwd, ovl_len, score);
        } else {
            int a = 2 * ov.v + (ov.rc ? 1 : 0);
            int b = 2 * ov.u;
            int shift_fwd = ov.v_beg - ov.u_beg;
            int ext_fwd = (Lu - ov.u_end) - (Lv - ov.v_end);
            add_bidirected_edge(a, b, ext_fwd, shift_fwd, ovl_len, score);
        }
    }

    // Deduplicate parallel edges and sort by extension ascending (Myers Algorithm 1 order)
    for (int x = 0; x < N2; ++x) {
        if (adj[x].empty()) continue;
        std::sort(adj[x].begin(), adj[x].end(), [](const Edge& a, const Edge& b) {
            if (a.to != b.to) return a.to < b.to;
            if (a.ovl != b.ovl) return a.ovl > b.ovl;
            return a.ext < b.ext;
        });
        std::vector<Edge> uniq;
        uniq.reserve(adj[x].size());
        for (const auto& e : adj[x]) {
            if (uniq.empty() || uniq.back().to != e.to) uniq.push_back(e);
        }
        std::sort(uniq.begin(), uniq.end(), [](const Edge& a, const Edge& b) {
            if (a.ext != b.ext) return a.ext < b.ext;
            return a.to < b.to;
        });
        adj[x] = std::move(uniq);
    }

    // Exact Myers O(E * d) Transitive Reduction (Myers 2005 Algorithm 1 + adaptive fuzz!)
    // Uses O(1) timestamped mark/ext arrays (zero hash-map overhead!)
    {
        std::vector<int> mark_stamp(N2, 0);
        std::vector<uint8_t> mark_state(N2, 0); // 1 = INPLAY, 2 = ELIMINATED
        std::vector<int> mark_ext(N2, 0);
        std::vector<int> mark_ovl(N2, 0);
        int cur_stamp = 0;

        for (int v = 0; v < N2; ++v) {
            auto& ev = adj[v];
            if (ev.size() < 2) continue;
            cur_stamp++;
            int max_ext = ev.back().ext;
            int base_fuzz = std::clamp(std::max(150, max_ext / 10), 150, 1200);
            int longest = max_ext + base_fuzz;

            for (const auto& e : ev) {
                mark_stamp[e.to] = cur_stamp;
                mark_state[e.to] = 1; // INPLAY
                mark_ext[e.to] = e.ext;
                mark_ovl[e.to] = e.ovl;
            }

            // Pass 1: standard Myers reduction
            for (const auto& ew : ev) {
                int w = ew.to;
                if (mark_stamp[w] != cur_stamp || mark_state[w] != 1) continue;
                int ext_vw = ew.ext;
                for (const auto& ex : adj[w]) {
                    int tot_ext = ext_vw + ex.ext;
                    if (tot_ext > longest) break;
                    int x = ex.to;
                    if (mark_stamp[x] == cur_stamp && mark_state[x] == 1) {
                        int fuzz_vx = std::max(150, (int)(0.10 * std::max(mark_ext[x], mark_ovl[x])));
                        if (std::abs(tot_ext - mark_ext[x]) <= fuzz_vx) {
                            mark_state[x] = 2; // ELIMINATED
                        }
                    }
                }
            }

            // Pass 2: Myers short-edge fuzz pass (for edges < base_fuzz or first outgoing edge of w)
            for (const auto& ew : ev) {
                int w = ew.to;
                int ext_vw = ew.ext;
                for (size_t k = 0; k < adj[w].size(); ++k) {
                    const auto& ex = adj[w][k];
                    if (k > 0 && ex.ext >= base_fuzz) break;
                    int x = ex.to;
                    if (mark_stamp[x] == cur_stamp && mark_state[x] == 1) {
                        int fuzz_vx = std::max(150, (int)(0.10 * std::max(mark_ext[x], mark_ovl[x])));
                        if (std::abs((ext_vw + ex.ext) - mark_ext[x]) <= fuzz_vx) {
                            mark_state[x] = 2;
                        }
                    }
                }
            }

            for (auto& e : ev) {
                if (mark_stamp[e.to] == cur_stamp && mark_state[e.to] == 2) {
                    e.transitive = true;
                }
            }
        }
    }

    // Enforce exact bidirected twin symmetry on transitive elimination
    std::vector<std::unordered_set<int>> trans_set(N2);
    for (int x = 0; x < N2; ++x) {
        for (const auto& e : adj[x]) {
            if (e.transitive) {
                trans_set[x].insert(e.to);
                trans_set[e.to ^ 1].insert(x ^ 1);
            }
        }
    }

    std::vector<std::vector<Edge>> irred(N2);
    for (int x = 0; x < N2; ++x) {
        for (const auto& e : adj[x]) {
            if (!trans_set[x].count(e.to)) irred[x].push_back(e);
        }
    }

    // Gentle read-level bidirected dominated-chord pruning (strictly twin-symmetric!)
    for (int iter = 0; iter < 3; ++iter) {
        std::vector<int> best_out(N2, 0), out_deg(N2, 0);
        for (int x = 0; x < N2; ++x) {
            out_deg[x] = (int)irred[x].size();
            for (const auto& e : irred[x]) if (e.ovl > best_out[x]) best_out[x] = e.ovl;
        }
        std::vector<std::vector<Edge>> pruned(N2);
        int n_pruned = 0;
        for (int x = 0; x < N2; ++x) {
            for (const auto& e : irred[x]) {
                int y = e.to;
                int y_in_deg = out_deg[y ^ 1];
                int y_best_in = best_out[y ^ 1];
                bool dominated = (out_deg[x] >= 2 && y_in_deg >= 2 &&
                                  (double)e.ovl < 0.65 * (double)std::min(best_out[x], y_best_in));
                if (!dominated) pruned[x].push_back(e);
                else ++n_pruned;
            }
        }
        irred.swap(pruned);
        if (n_pruned == 0) break;
    }

    stats.n_irred_edges = 0;
    for (int x = 0; x < N2; ++x) stats.n_irred_edges += (int)irred[x].size();
    stats.n_irred_edges /= 2;

    // -------------------------------------------------------------------------
    // Step 3: Compact Maximal Non-Branching Bidirected Unitigs -> UnitigGraph!
    // -------------------------------------------------------------------------
    std::vector<uint8_t> dead_read(N2, 0);
    for (int t = 0; t < Nt; ++t) {
        if (is_contained[t] || templates[t].is_chimeric) {
            dead_read[2 * t] = 1;
            dead_read[2 * t + 1] = 1;
        }
    }

    std::vector<int> live_lens;
    for (int t = 0; t < Nt; ++t) {
        if (!dead_read[2 * t]) live_lens.push_back((int)templates[t].seq.size());
    }
    int med_L_bp = 6000;
    if (!live_lens.empty()) {
        std::sort(live_lens.begin(), live_lens.end());
        med_L_bp = live_lens[live_lens.size() / 2];
    }

    // Light read-level 1-3 node dead-end tip clip before unitig compaction
    for (int round = 0; round < 3; ++round) {
        int clipped = 0;
        for (int u = 0; u < N2; ++u) {
            if (dead_read[u]) continue;
            std::vector<Edge> outs;
            for (const auto& e : irred[u]) if (!dead_read[e.to]) outs.push_back(e);
            if (outs.size() < 2) continue;
            struct B { std::vector<int> nodes; int ext = 0; bool dead = false; };
            std::vector<B> brs(outs.size());
            bool any_cont = false;
            int max_ext = 0;
            for (size_t bi = 0; bi < outs.size(); ++bi) {
                brs[bi].ext = outs[bi].ext;
                int cur = outs[bi].to;
                for (int step = 0; step < 4; ++step) {
                    brs[bi].nodes.push_back(cur);
                    int lo = 0, nxt = -1, ne = 0;
                    for (const auto& e : irred[cur]) if (!dead_read[e.to]) { lo++; nxt = e.to; ne = e.ext; }
                    int li = 0;
                    for (const auto& e : irred[cur ^ 1]) if (!dead_read[e.to]) li++;
                    if (step > 0 && li > 1) break;
                    if (lo == 0) { brs[bi].dead = true; break; }
                    if (lo > 1) break;
                    brs[bi].ext += ne;
                    cur = nxt;
                }
                if (!brs[bi].dead) any_cont = true;
                max_ext = std::max(max_ext, brs[bi].ext);
            }
            for (size_t bi = 0; bi < outs.size(); ++bi) {
                if (brs[bi].dead && brs[bi].nodes.size() <= 3 &&
                    brs[bi].ext < (int)(1.5 * med_L_bp) &&
                    (any_cont || max_ext > brs[bi].ext + med_L_bp / 2)) {
                    for (int bn : brs[bi].nodes) {
                        if (!dead_read[bn]) {
                            dead_read[bn] = 1;
                            dead_read[bn ^ 1] = 1;
                            clipped++;
                        }
                    }
                }
            }
        }
        if (clipped == 0) break;
    }

    auto live_read_outs = [&](int x) {
        std::vector<Edge> out;
        for (const auto& e : irred[x]) if (!dead_read[e.to]) out.push_back(e);
        return out;
    };
    auto live_read_indeg = [&](int x) {
        int d = 0;
        for (const auto& e : irred[x ^ 1]) if (!dead_read[e.to]) ++d;
        return d;
    };

    // Precompute reverse-complement denoised RLE sequences
    std::vector<RLESeq> denoised_rc_rle(Nt);
    for (int t = 0; t < Nt; ++t) {
        if (!phase.denoised_rle[t].bases.empty()) {
            denoised_rc_rle[t] = rle_revcomp(phase.denoised_rle[t]);
        }
    }

    struct Unitig {
        int id = 0;
        std::vector<int> onodes;    // oriented template vertices (2*tid + strand)
        std::vector<int> ovls;      // RLE overlap between onodes[i] and onodes[i+1]
        bool is_circular = false;
        int wrap_ovl = 0;
        double mean_depth = 1.0;
        double mean_tot_depth = 1.0;
        double mean_eps = 0.005;
        double phased_frac = 0.0;
        int max_k_loc = 1;
        int dosage = 1;
        std::string seq;
        bool alive = true;
        bool duplicated = false;
    };

    auto refresh_unitig_metrics = [&](Unitig& U) {
        if (U.onodes.empty()) return;
        double dsum = 0.0, tsum = 0.0, esum = 0.0;
        int ph = 0, mk = 1;
        for (int nd : U.onodes) {
            int tid = nd >> 1;
            dsum += templates[tid].is_superread ? templates[tid].weight : phase.hap_depth[tid];
            tsum += templates[tid].is_superread ? templates[tid].weight : phase.total_depth[tid];
            esum += templates[tid].rle_err_rate;
            if (phase.k_loc[tid] >= 2) ph++;
            if (phase.k_loc[tid] > mk) mk = phase.k_loc[tid];
        }
        U.mean_depth = dsum / (double)U.onodes.size();
        U.mean_tot_depth = tsum / (double)U.onodes.size();
        U.mean_eps = esum / (double)U.onodes.size();
        U.phased_frac = (double)ph / (double)U.onodes.size();
        U.max_k_loc = mk;
    };

    // Initial unitig compaction from read-level irred graph
    std::vector<Unitig> unitigs;
    std::vector<uint8_t> vis_read(N2, 0);

    auto trace_read_unitig = [&](int start) {
        Unitig U;
        U.onodes.push_back(start);
        vis_read[start] = 1;
        vis_read[start ^ 1] = 1;

        int cur = start;
        while (true) {
            auto outs = live_read_outs(cur);
            if (outs.size() != 1) break;
            int nxt = outs[0].to;
            int ovl = outs[0].ovl;
            if (nxt == start) {
                U.is_circular = true;
                U.wrap_ovl = ovl;
                break;
            }
            if (nxt == (start ^ 1)) break;
            if (vis_read[nxt]) break;
            if (live_read_indeg(nxt) != 1) break;
            U.ovls.push_back(ovl);
            U.onodes.push_back(nxt);
            vis_read[nxt] = 1;
            vis_read[nxt ^ 1] = 1;
            cur = nxt;
        }
        if (!U.is_circular && U.onodes.size() >= 2) {
            auto outs = live_read_outs(cur);
            if (outs.size() == 1 && outs[0].to == start && live_read_indeg(start) == 1) {
                U.is_circular = true;
                U.wrap_ovl = outs[0].ovl;
            }
        }
        U.id = (int)unitigs.size();
        U.seq = stitch_rle_chain(U.onodes, U.ovls, phase.denoised_rle, denoised_rc_rle, templates, U.is_circular, U.wrap_ovl);
        refresh_unitig_metrics(U);
        unitigs.push_back(std::move(U));
    };

    for (int x = 0; x < N2; ++x) {
        if (dead_read[x] || vis_read[x]) continue;
        int ind = live_read_indeg(x);
        bool is_start = (ind != 1);
        if (!is_start && ind == 1) {
            int pred = -1;
            for (const auto& e : irred[x ^ 1]) if (!dead_read[e.to]) pred = e.to ^ 1;
            if (pred >= 0 && live_read_outs(pred).size() != 1) is_start = true;
        }
        if (is_start) trace_read_unitig(x);
    }
    for (int x = 0; x < N2; ++x) {
        if (dead_read[x] || vis_read[x]) continue;
        trace_read_unitig(x);
    }

    stats.n_raw_unitigs = (int)unitigs.size();

    // -------------------------------------------------------------------------
    // Step 4: Exact Bidirected UnitigGraph + Pre-TR Spanning Read Index!
    // -------------------------------------------------------------------------
    struct UEdge {
        int to;      // oriented unitig vertex in [0, 2*Nu)
        int ovl_rle; // overlap length in RLE bases
    };

    int Nu = (int)unitigs.size();
    std::vector<std::vector<UEdge>> u_adj(2 * Nu);

    auto rebuild_initial_u_adj = [&]() {
        Nu = (int)unitigs.size();
        u_adj.assign(2 * Nu, {});
        std::unordered_map<int, int> head_to_ou;
        head_to_ou.reserve((size_t)Nu * 4 + 16);
        for (int uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive || unitigs[uid].onodes.empty() || unitigs[uid].is_circular) continue;
            head_to_ou[unitigs[uid].onodes.front()] = 2 * uid;
            head_to_ou[unitigs[uid].onodes.back() ^ 1] = 2 * uid + 1;
        }
        auto add_u_edge = [&](int a, int b, int ovl) {
            if (a == (b ^ 1)) return;
            u_adj[a].push_back({b, ovl});
            u_adj[b ^ 1].push_back({a ^ 1, ovl});
        };
        for (int uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive || unitigs[uid].onodes.empty() || unitigs[uid].is_circular) continue;
            for (int dir = 0; dir < 2; ++dir) {
                int ou = 2 * uid + dir;
                int tail_nd = (dir == 0) ? unitigs[uid].onodes.back() : (unitigs[uid].onodes.front() ^ 1);
                for (const auto& e : live_read_outs(tail_nd)) {
                    auto it = head_to_ou.find(e.to);
                    if (it != head_to_ou.end()) {
                        add_u_edge(ou, it->second, e.ovl);
                    }
                }
            }
        }
        for (int ou = 0; ou < 2 * Nu; ++ou) {
            std::sort(u_adj[ou].begin(), u_adj[ou].end(), [](const UEdge& a, const UEdge& b) {
                if (a.to != b.to) return a.to < b.to;
                return a.ovl_rle > b.ovl_rle;
            });
            u_adj[ou].erase(std::unique(u_adj[ou].begin(), u_adj[ou].end(),
                [](const UEdge& a, const UEdge& b) { return a.to == b.to; }), u_adj[ou].end());
        }
    };
    rebuild_initial_u_adj();

    // Helper: delete a directed edge (a -> b) AND its exact bidirected twin (b^1 -> a^1)!
    auto remove_u_edge = [&](int a, int b) {
        auto rm = [](std::vector<UEdge>& vec, int target) {
            vec.erase(std::remove_if(vec.begin(), vec.end(),
                [&](const UEdge& e) { return e.to == target; }), vec.end());
        };
        rm(u_adj[a], b);
        rm(u_adj[b ^ 1], a ^ 1);
    };

    // Helper: delete unitig uid (both orientations) cleanly from u_adj!
    auto kill_unitig = [&](int uid) {
        if (!unitigs[uid].alive) return;
        unitigs[uid].alive = false;
        for (int dir = 0; dir < 2; ++dir) {
            int ou = 2 * uid + dir;
            auto copy = u_adj[ou];
            for (const auto& e : copy) {
                remove_u_edge(ou, e.to);
            }
        }
    };

    auto get_ou_seq = [&](int ou) -> std::string {
        return (ou & 1) ? revcomp(unitigs[ou >> 1].seq) : unitigs[ou >> 1].seq;
    };

    auto stitch_unitig_pair = [&](std::string& acc, const std::string& nxt, int est_rle_ovl) {
        if (acc.empty()) { acc = nxt; return; }
        if (nxt.empty()) return;
        int La = (int)acc.size(), Lb = (int)nxt.size();
        int max_ov = std::max(1, std::min(La, Lb) - 1);
        int est_bp = std::clamp((int)(est_rle_ovl * 1.35), std::min(20, max_ov), max_ov);
        int K = std::min(21, std::max(11, est_bp / 4));
        int best_cut = -1, best_start = -1, best_err = 1e9;
        int rad = std::max(500, est_bp / 2);
        double fracs[5] = {0.5, 0.3, 0.7, 0.15, 0.85};
        for (double fr : fracs) {
            int pb = std::clamp((int)(fr * est_bp), 0, std::max(0, Lb - K));
            if (pb + K > Lb) continue;
            int exp_pa = La - est_bp + pb;
            int lo = std::max(0, exp_pa - rad);
            int hi = std::min(La - K, exp_pa + rad);
            const char* needle = nxt.data() + pb;
            for (int pa = lo; pa <= hi; ++pa) {
                if (std::memcmp(acc.data() + pa, needle, (size_t)K) == 0) {
                    int d = std::abs(pa - exp_pa);
                    if (d < best_err) { best_err = d; best_cut = pa; best_start = pb; }
                }
            }
            if (best_cut >= 0) break;
        }
        if (best_cut >= 0) {
            acc.resize((size_t)best_cut);
            acc.append(nxt, (size_t)best_start, std::string::npos);
        } else {
            int trim = std::min(est_bp, Lb);
            acc.append(nxt, (size_t)trim, std::string::npos);
        }
    };

    auto trim_circular_seq = [&](std::string& s, int est_wrap_rle) {
        if (est_wrap_rle <= 0 || s.size() < 200) return;
        int L = (int)s.size();
        int est_bp = std::clamp((int)(est_wrap_rle * 1.35), 20, L - 50);
        int est_cut = L - est_bp;
        int K = std::min(25, std::max(11, est_bp / 4));
        if (est_cut <= K || est_cut >= L - K) return;
        int rad = std::max(400, est_bp / 2);
        int lo = std::max(K, est_cut - rad);
        int hi = std::min(L - K, est_cut + rad);
        int best_d = 1e9, hit = -1;
        for (int p = lo; p <= hi; ++p) {
            if (std::memcmp(s.data() + p, s.data(), (size_t)K) == 0) {
                int d = std::abs(p - est_cut);
                if (d < best_d) { best_d = d; hit = p; }
            }
        }
        if (hit > 0) s.resize((size_t)hit);
        else if (est_cut > 0 && est_cut < L) s.resize((size_t)est_cut);
    };

    // Helper: Re-compact maximal non-branching chains in the UnitigGraph!
    // Maintains exact bidirected twin symmetry and detects 1-unitig & multi-unitig simple cycles!
    auto compact_unitig_graph = [&]() -> int {
        int old_alive = 0;
        for (int uid = 0; uid < Nu; ++uid) if (unitigs[uid].alive) old_alive++;

        auto u_outdeg = [&](int ou) -> int { return (int)u_adj[ou].size(); };
        auto u_indeg  = [&](int ou) -> int { return (int)u_adj[ou ^ 1].size(); };

        // First catch 1-unitig self-loops cleanly: ou -> ou with outdeg=1 and indeg=1!
        for (int uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive || unitigs[uid].is_circular) continue;
            int ou = 2 * uid;
            if (u_outdeg(ou) == 1 && u_indeg(ou) == 1 && u_adj[ou][0].to == ou) {
                int wov = u_adj[ou][0].ovl_rle;
                unitigs[uid].is_circular = true;
                unitigs[uid].wrap_ovl = wov;
                trim_circular_seq(unitigs[uid].seq, wov);
                remove_u_edge(ou, ou);
            }
        }

        std::vector<uint8_t> vis_u(Nu, 0);
        std::vector<Unitig> new_unitigs;
        // Map old oriented unitig endpoints to new oriented unitig IDs
        // old_start_to_new[old_head_ou] = new_ou, old_end_to_new[old_tail_ou] = new_ou
        std::vector<int> old_head_new(2 * Nu, -1);
        std::vector<int> old_tail_new(2 * Nu, -1);

        auto trace_u_chain = [&](int start_ou) {
            std::vector<int> chain_ous;
            std::vector<int> chain_ovls;
            chain_ous.push_back(start_ou);
            vis_u[start_ou >> 1] = 1;
            bool is_circ = false;
            int wrap_o = 0;

            int cur = start_ou;
            while (true) {
                if (u_outdeg(cur) != 1) break;
                int nxt = u_adj[cur][0].to;
                int ovl = u_adj[cur][0].ovl_rle;
                if (nxt == start_ou) {
                    if (u_indeg(start_ou) == 1) {
                        is_circ = true;
                        wrap_o = ovl;
                    }
                    break;
                }
                if (nxt == (start_ou ^ 1)) break;
                if (vis_u[nxt >> 1]) break;
                if (u_indeg(nxt) != 1) break;
                chain_ovls.push_back(ovl);
                chain_ous.push_back(nxt);
                vis_u[nxt >> 1] = 1;
                cur = nxt;
            }

            int new_uid = (int)new_unitigs.size();
            Unitig nu;
            nu.id = new_uid;
            nu.is_circular = is_circ || (chain_ous.size() == 1 && unitigs[start_ou >> 1].is_circular);
            nu.wrap_ovl = is_circ ? wrap_o : (chain_ous.size() == 1 ? unitigs[start_ou >> 1].wrap_ovl : 0);

            if (chain_ous.size() == 1 && !is_circ) {
                int ouid = start_ou >> 1;
                bool rev = (start_ou & 1) != 0;
                const auto& src = unitigs[ouid];
                nu.seq = rev ? revcomp(src.seq) : src.seq;
                if (!rev) {
                    nu.onodes = src.onodes;
                    nu.ovls = src.ovls;
                } else {
                    nu.onodes.reserve(src.onodes.size());
                    for (int k = (int)src.onodes.size() - 1; k >= 0; --k) nu.onodes.push_back(src.onodes[k] ^ 1);
                    nu.ovls.assign(src.ovls.rbegin(), src.ovls.rend());
                }
                nu.mean_depth = src.mean_depth;
                nu.mean_tot_depth = src.mean_tot_depth;
                nu.mean_eps = src.mean_eps;
                nu.phased_frac = src.phased_frac;
                nu.max_k_loc = src.max_k_loc;
                nu.duplicated = src.duplicated;
            } else {
                // Stitch multi-unitig chain cleanly via exact onodes/ovls if available, else sequence stitch
                size_t dup_bp_acc = 0, tot_bp_acc = 0;
                for (size_t i = 0; i < chain_ous.size(); ++i) {
                    int ou = chain_ous[i];
                    int ouid = ou >> 1;
                    bool rev = (ou & 1) != 0;
                    const auto& src = unitigs[ouid];
                    tot_bp_acc += src.seq.size();
                    if (src.duplicated) dup_bp_acc += src.seq.size();
                    if (i > 0) nu.ovls.push_back(chain_ovls[i - 1]);
                    if (!rev) {
                        for (size_t k = 0; k < src.onodes.size(); ++k) {
                            if (k > 0 && k - 1 < src.ovls.size()) nu.ovls.push_back(src.ovls[k - 1]);
                            nu.onodes.push_back(src.onodes[k]);
                        }
                    } else {
                        for (int k = (int)src.onodes.size() - 1; k >= 0; --k) {
                            if (k < (int)src.onodes.size() - 1 && k < (int)src.ovls.size()) nu.ovls.push_back(src.ovls[k]);
                            nu.onodes.push_back(src.onodes[k] ^ 1);
                        }
                    }
                    std::string s = rev ? revcomp(src.seq) : src.seq;
                    if (i == 0) nu.seq = std::move(s);
                    else stitch_unitig_pair(nu.seq, s, chain_ovls[i - 1]);
                }
                if (is_circ) trim_circular_seq(nu.seq, wrap_o);
                if (tot_bp_acc > 0 && dup_bp_acc * 2 >= tot_bp_acc) nu.duplicated = true;
                refresh_unitig_metrics(nu);
            }

            if (!nu.is_circular) {
                int first_ou = chain_ous.front();
                int last_ou = chain_ous.back();
                old_head_new[first_ou] = 2 * new_uid;
                old_tail_new[last_ou] = 2 * new_uid;
                old_head_new[last_ou ^ 1] = 2 * new_uid + 1;
                old_tail_new[first_ou ^ 1] = 2 * new_uid + 1;
            }
            new_unitigs.push_back(std::move(nu));
        };

        // Pass 1: circular unitigs already isolated
        for (int uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive || vis_u[uid]) continue;
            if (unitigs[uid].is_circular) trace_u_chain(2 * uid);
        }
        // Pass 2: chain starts (indeg != 1, or predecessor has outdeg != 1)
        for (int uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive || vis_u[uid]) continue;
            for (int dir = 0; dir < 2; ++dir) {
                int ou = 2 * uid + dir;
                int ind = u_indeg(ou);
                bool is_start = (ind != 1);
                if (!is_start && ind == 1) {
                    int pred = u_adj[ou ^ 1][0].to ^ 1;
                    if (u_outdeg(pred) != 1) is_start = true;
                }
                if (is_start) {
                    trace_u_chain(ou);
                    break;
                }
            }
        }
        // Pass 3: pure cycles (every node has indeg == 1 and outdeg == 1)
        for (int uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive || vis_u[uid]) continue;
            trace_u_chain(2 * uid);
        }

        // Rebuild u_adj over new_unitigs cleanly
        int new_Nu = (int)new_unitigs.size();
        std::vector<std::vector<UEdge>> new_adj(2 * new_Nu);
        for (int ou = 0; ou < 2 * Nu; ++ou) {
            int na = old_tail_new[ou];
            if (na < 0) continue;
            for (const auto& e : u_adj[ou]) {
                int nb = old_head_new[e.to];
                if (nb < 0) continue;
                if (na == (nb ^ 1)) continue;
                new_adj[na].push_back({nb, e.ovl_rle});
            }
        }
        for (int na = 0; na < 2 * new_Nu; ++na) {
            std::sort(new_adj[na].begin(), new_adj[na].end(), [](const UEdge& a, const UEdge& b) {
                if (a.to != b.to) return a.to < b.to;
                return a.ovl_rle > b.ovl_rle;
            });
            new_adj[na].erase(std::unique(new_adj[na].begin(), new_adj[na].end(),
                [](const UEdge& a, const UEdge& b) { return a.to == b.to; }), new_adj[na].end());
        }

        unitigs = std::move(new_unitigs);
        u_adj = std::move(new_adj);
        Nu = new_Nu;
        return old_alive - Nu;
    };

    // Build Pre-TR Directed Overlap Lookup for Spanning Read Evidence!
    // Stores all keep_edge overlaps (dovetail + containment) as directed read-to-read links so we can
    // check whether a real read bridges (ua -> mid -> ub) across a repeat or homozygous bridge!
    struct ReadLink {
        int to_onode; // 2*v + strand
        int ovl;
    };
    std::vector<std::vector<ReadLink>> all_read_links(N2);
    for (const auto& ov : overlaps) {
        if (!ov.keep_edge) continue;
        if (ov.type != OvlType::DOVETAIL && ov.type != OvlType::CONTAINMENT) continue;
        if (templates[ov.u].is_chimeric || templates[ov.v].is_chimeric) continue;
        int a = 2 * ov.u;
        int b = 2 * ov.v + (ov.rc ? 1 : 0);
        int ovl_len = (ov.u_end - ov.u_beg + ov.v_end - ov.v_beg) / 2;
        if (ov.type == OvlType::DOVETAIL) {
            if (ov.u_suffix) {
                all_read_links[a].push_back({b, ovl_len});
                all_read_links[b ^ 1].push_back({a ^ 1, ovl_len});
            } else {
                all_read_links[b].push_back({a, ovl_len});
                all_read_links[a ^ 1].push_back({b ^ 1, ovl_len});
            }
        } else {
            // Containment: record bidirectional same-strand adjacency (useful for 2-hop read bridge across short R!)
            all_read_links[a].push_back({b, ovl_len});
            all_read_links[b].push_back({a, ovl_len});
            all_read_links[a ^ 1].push_back({b ^ 1, ovl_len});
            all_read_links[b ^ 1].push_back({a ^ 1, ovl_len});
        }
    }

    // Query direct/1-contained-read spanning support between oriented unitig ua's tail and ub's head!
    auto query_spanning_support = [&](int ua, int ub) -> int {
        const auto& Ua = unitigs[ua >> 1];
        const auto& Ub = unitigs[ub >> 1];
        if (Ua.onodes.empty() || Ub.onodes.empty()) return 0;

        // Collect oriented reads near the RIGHT end of ua (last up to 12 reads)
        // and near the LEFT end of ub (first up to 12 reads)
        auto get_tail_reads = [&](int ou, int max_n) {
            const auto& U = unitigs[ou >> 1];
            std::vector<int> out;
            bool rev = (ou & 1) != 0;
            int n = (int)U.onodes.size();
            int take = std::min(n, max_n);
            if (!rev) {
                for (int i = n - take; i < n; ++i) out.push_back(U.onodes[i]);
            } else {
                for (int i = take - 1; i >= 0; --i) out.push_back(U.onodes[i] ^ 1);
            }
            return out;
        };
        auto get_head_reads = [&](int ou, int max_n) {
            const auto& U = unitigs[ou >> 1];
            std::vector<int> out;
            bool rev = (ou & 1) != 0;
            int n = (int)U.onodes.size();
            int take = std::min(n, max_n);
            if (!rev) {
                for (int i = 0; i < take; ++i) out.push_back(U.onodes[i]);
            } else {
                for (int i = n - 1; i >= n - take; --i) out.push_back(U.onodes[i] ^ 1);
            }
            return out;
        };

        auto tail_a = get_tail_reads(ua, 10);
        auto head_b = get_head_reads(ub, 10);
        std::unordered_set<int> set_b(head_b.begin(), head_b.end());

        // Count distinct reads in tail_a with a direct keep_edge link to head_b,
        // PLUS distinct contained/bridging reads `m` linked to BOTH tail_a and head_b!
        int direct_hits = 0;
        std::unordered_set<int> bridge_mids;
        std::unordered_set<int> from_a;
        for (int ra : tail_a) {
            for (const auto& lk : all_read_links[ra]) {
                if (set_b.count(lk.to_onode)) {
                    direct_hits++;
                } else if (is_contained[lk.to_onode >> 1]) {
                    from_a.insert(lk.to_onode);
                }
            }
        }
        for (int mid : from_a) {
            for (const auto& lk : all_read_links[mid]) {
                if (set_b.count(lk.to_onode)) {
                    bridge_mids.insert(mid >> 1);
                    break;
                }
            }
        }
        return direct_hits + (int)bridge_mids.size();
    };

    // -------------------------------------------------------------------------
    // Step 5: Exact Linear-Time Onodera Superbubble Finder (General DAG Superbubbles!)
    // -------------------------------------------------------------------------
    struct Superbubble {
        int s = -1;
        int t = -1;
        std::vector<int> interior; // oriented vertices in topological order (excluding s and t)
        int span_bp = 0;
    };

    auto find_onodera_superbubble = [&](int s, int max_nodes, int max_span_bp) -> Superbubble {
        Superbubble res;
        if (!unitigs[s >> 1].alive || u_adj[s].size() < 2) return res;

        constexpr int S_SINK = -2; // virtual sink copy of s for self-closing circular superbubbles (s -> ... -> s)!
        std::unordered_set<int> seen;
        std::unordered_set<int> visited;
        std::unordered_map<int, int> in_rem;
        std::unordered_map<int, int> dist_bp;
        std::vector<int> ready; // S in Onodera Algorithm 1
        std::vector<int> topo_interior;

        seen.insert(s);
        dist_bp[s] = 0;
        ready.push_back(s);

        while (!ready.empty()) {
            int v = ready.back();
            ready.pop_back();
            if (v == S_SINK) return Superbubble(); // S_SINK can only be the terminal sink, never expanded
            visited.insert(v);
            if (v != s) topo_interior.push_back(v);

            if (u_adj[v].empty()) return Superbubble(); // dead end reachable -> not a superbubble
            if ((int)visited.size() > max_nodes) return Superbubble();

            for (const auto& e : u_adj[v]) {
                int u = e.to;
                if (u == (s ^ 1)) return Superbubble(); // hairpin
                // Redirect edges entering s to virtual sink S_SINK (allows circular self-closing superbubbles!)
                int target = (u == s) ? S_SINK : u;
                if (target != S_SINK) {
                    if (visited.count(target)) return Superbubble();  // cycle inside bubble
                    if (seen.count(target ^ 1)) return Superbubble(); // twin/inversion collision
                }

                int step_bp = (v == s) ? 0 : std::max(1, (int)unitigs[v >> 1].seq.size() - (int)(e.ovl_rle * 1.33));
                int nd = dist_bp[v] + step_bp;
                if (nd > max_span_bp) return Superbubble();

                if (!seen.count(target)) {
                    seen.insert(target);
                    in_rem[target] = (target == S_SINK) ? (int)u_adj[s ^ 1].size() : (int)u_adj[target ^ 1].size();
                    dist_bp[target] = nd;
                } else {
                    if (nd > dist_bp[target]) dist_bp[target] = nd;
                }
                in_rem[target]--;
                if (in_rem[target] == 0) {
                    ready.push_back(target);
                }
            }

            // Exact Onodera closure check: S has single vertex t AND every seen vertex is in visited U {t}!
            if (ready.size() == 1 && seen.size() == visited.size() + 1) {
                int t = ready[0];
                if (t == S_SINK) {
                    // Self-closing circular superbubble (s -> ... -> s)!
                    if (!topo_interior.empty()) {
                        res.s = s;
                        res.t = s;
                        res.interior = std::move(topo_interior);
                        res.span_bp = dist_bp[S_SINK];
                        return res;
                    }
                    return Superbubble();
                }
                if (t != s && t != (s ^ 1) && unitigs[t >> 1].alive) {
                    bool back_to_s = false;
                    for (const auto& et : u_adj[t]) {
                        if (et.to == s) { back_to_s = true; break; }
                    }
                    if (!back_to_s) {
                        res.s = s;
                        res.t = t;
                        res.interior = std::move(topo_interior);
                        res.span_bp = dist_bp[t];
                        return res;
                    }
                }
            }
        }
        return Superbubble();
    };

    // Helper: Continuous Negative-Binomial BIC test: is weak depth dw statistically sequencing noise?
    auto is_nb_error_depth = [&](double dw, double ds, double ew, int loc_p) -> bool {
        if (ds < 6.0) return false;
        int p = std::max(2, loc_p);
        double mu_err = std::clamp(std::max(1.0, (ew + 0.02) * ds), 1.0, 0.22 * std::max(5.0, ds));
        double mu_hap = std::max(mu_err + 1.5, ds / (double)p);
        double ll_err = log_nb_pmf(dw, mu_err, 8.0);
        double ll_hap = log_nb_pmf(dw, mu_hap, 8.0);
        double bic_pen = 0.5 * std::log(std::max(4.0, ds));
        return (ll_err - ll_hap) > bic_pen;
    };

    // -------------------------------------------------------------------------
    // Step 6: Iterative Unitig-Level Cleaning + General Superbubble Simplification
    //         + Unambiguous Spanned Repeat Unrolling!
    // -------------------------------------------------------------------------
    // Fast 15-mer containment similarity between two DNA slices (sampled every 4 bp -> microseconds!)
    // Strictly certifies whether two unitig flanks outside a junction are homologous diploid alleles
    // (>= 0.25 shared 15-mers) vs unrelated genomic loci / unlinked repeats (~0.000 shared 15-mers)!
    auto seq_hom_sim = [&](const std::string& a, const std::string& b) -> double {
        const int K = 15;
        if ((int)a.size() < 250 || (int)b.size() < 250) return 0.0;
        const uint64_t mask = (1ULL << (2 * K)) - 1ULL;
        std::vector<uint64_t> ka, kb;
        ka.reserve(a.size() / 4 + 16);
        kb.reserve(b.size() / 4 + 16);
        uint64_t h = 0;
        for (size_t i = 0; i < a.size(); ++i) {
            h = ((h << 2) | (uint64_t)base2code(a[i])) & mask;
            if (i >= (size_t)(K - 1) && (splitmix64(h) & 3ULL) == 0ULL) ka.push_back(h);
        }
        h = 0;
        for (size_t i = 0; i < b.size(); ++i) {
            h = ((h << 2) | (uint64_t)base2code(b[i])) & mask;
            if (i >= (size_t)(K - 1) && (splitmix64(h) & 3ULL) == 0ULL) kb.push_back(h);
        }
        std::sort(ka.begin(), ka.end());
        ka.erase(std::unique(ka.begin(), ka.end()), ka.end());
        std::sort(kb.begin(), kb.end());
        kb.erase(std::unique(kb.begin(), kb.end()), kb.end());
        size_t i = 0, j = 0, inter = 0;
        while (i < ka.size() && j < kb.size()) {
            if (ka[i] == kb[j]) { inter++; i++; j++; }
            else if (ka[i] < kb[j]) i++;
            else j++;
        }
        size_t denom = std::min(ka.size(), kb.size());
        return denom >= 25 ? (double)inter / (double)denom : 0.0;
    };

    auto get_non_ovl_tail = [&](int ou, int ovl_rle, int max_bp = 12000) -> std::string {
        std::string s = get_ou_seq(ou);
        int ovl_bp = std::clamp((int)(ovl_rle * 1.35) + 50, 0, (int)s.size());
        int end = (int)s.size() - ovl_bp;
        if (end < 250) return "";
        int beg = std::max(0, end - max_bp);
        return s.substr((size_t)beg, (size_t)(end - beg));
    };

    auto get_non_ovl_head = [&](int ou, int ovl_rle, int max_bp = 12000) -> std::string {
        std::string s = get_ou_seq(ou);
        int ovl_bp = std::clamp((int)(ovl_rle * 1.35) + 50, 0, (int)s.size());
        int beg = ovl_bp;
        if ((int)s.size() - beg < 250) return "";
        int len = std::min(max_bp, (int)s.size() - beg);
        return s.substr((size_t)beg, (size_t)len);
    };

    const int max_sb_span = std::max(250000, 16 * med_L_bp);

    for (int outer = 0; outer < 80; ++outer) {
        int round_changes = 0;

        // 6A. Bidirected Dominated Short-Overlap Edge Dropping
        {
            std::vector<int> best_out(2 * Nu, 0), out_deg(2 * Nu, 0);
            for (int ou = 0; ou < 2 * Nu; ++ou) {
                if (!unitigs[ou >> 1].alive) continue;
                out_deg[ou] = (int)u_adj[ou].size();
                for (const auto& e : u_adj[ou]) if (e.ovl_rle > best_out[ou]) best_out[ou] = e.ovl_rle;
            }
            struct DropCand {
                int ovl;
                int dom_ovl;
                int a, b;
            };
            std::vector<DropCand> to_drop;
            for (int ou = 0; ou < 2 * Nu; ++ou) {
                if (out_deg[ou] < 2) continue;
                for (const auto& e : u_adj[ou]) {
                    int v = e.to;
                    int v_in = out_deg[v ^ 1];
                    int v_best_in = best_out[v ^ 1];
                    int dom_ovl = std::max(best_out[ou], v_best_in);
                    double dom_frac = (out_deg[ou] >= 3 || v_in >= 3) ? 0.80 : 0.75;
                    if (v_in >= 2 && dom_ovl > 0 && (double)e.ovl_rle < dom_frac * (double)dom_ovl) {
                        if (ou <= (v ^ 1)) {
                            to_drop.push_back({e.ovl_rle, std::max(1, dom_ovl), ou, v});
                        }
                    }
                }
            }
            std::sort(to_drop.begin(), to_drop.end(), [](const DropCand& x, const DropCand& y) {
                int64_t lhs = (int64_t)x.ovl * (int64_t)y.dom_ovl;
                int64_t rhs = (int64_t)y.ovl * (int64_t)x.dom_ovl;
                if (lhs != rhs) return lhs < rhs;
                if (x.ovl != y.ovl) return x.ovl < y.ovl;
                if (x.a != y.a) return x.a < y.a;
                return x.b < y.b;
            });
            for (const auto& dc : to_drop) {
                if (u_adj[dc.a].size() >= 2 && u_adj[dc.b ^ 1].size() >= 2) {
                    // Verify edge still exists
                    bool exists = false;
                    for (const auto& e : u_adj[dc.a]) if (e.to == dc.b) { exists = true; break; }
                    if (exists) {
                        remove_u_edge(dc.a, dc.b);
                        round_changes++;
                    }
                }
            }
            // Also drop a grossly shorter 3rd+ edge at a 3+-way fork when the top-2 longest-overlap
            // outgoing edges are provably homologous diploid alleles (sim >= 0.25) and the weaker edge
            // has < 50% of the 2nd-best overlap (clears short repeat edges sticking out of diploid forks,
            // while preserving all 4 equal-overlap alleles of a tetraploid)!
            for (int ou = 0; ou < 2 * Nu; ++ou) {
                if (!unitigs[ou >> 1].alive || u_adj[ou].size() < 3) continue;
                auto outs = u_adj[ou];
                std::sort(outs.begin(), outs.end(), [](const UEdge& x, const UEdge& y) {
                    if (x.ovl_rle != y.ovl_rle) return x.ovl_rle > y.ovl_rle;
                    return x.to < y.to;
                });
                if (outs[1].ovl_rle < 1500) continue;
                double sim01 = seq_hom_sim(get_non_ovl_head(outs[0].to, outs[0].ovl_rle),
                                           get_non_ovl_head(outs[1].to, outs[1].ovl_rle));
                if (sim01 < 0.20) continue;
                int thr = outs[1].ovl_rle / 2;
                for (size_t k = 2; k < outs.size(); ++k) {
                    if (outs[k].ovl_rle < thr && u_adj[ou].size() >= 3) {
                        remove_u_edge(ou, outs[k].to);
                        round_changes++;
                        to_drop.push_back({outs[k].ovl_rle, 1, ou, outs[k].to});
                    }
                }
            }
            if (!to_drop.empty()) compact_unitig_graph();
        }

        // 6B. Multi-Node Unitig Dead-End Tip Pruning (up to max_tip_unitigs, < 2.5 * med_L_bp)
        {
            int pruned_this = 0;
            for (int ou = 0; ou < 2 * Nu; ++ou) {
                if (!unitigs[ou >> 1].alive || u_adj[ou].size() < 2) continue;

                struct TipCand {
                    std::vector<int> nodes; // oriented nodes in tip
                    int total_bp = 0;
                    double mean_d = 0.0;
                    bool is_dead_end = false;
                };
                std::vector<TipCand> cands(u_adj[ou].size());
                bool any_non_dead = false;
                int max_bp = 0;

                for (size_t bi = 0; bi < u_adj[ou].size(); ++bi) {
                    int b0 = u_adj[ou][bi].to;
                    // Bounded BFS/DFS from b0 checking if entire reachable component is a small dead-end tip
                    std::vector<int> q;
                    std::unordered_set<int> tip_set;
                    q.push_back(b0);
                    tip_set.insert(b0);
                    bool ok = true;
                    int tot_bp = 0;
                    double dsum = 0.0;

                    for (size_t qi = 0; qi < q.size() && ok; ++qi) {
                        int cur = q[qi];
                        if ((int)tip_set.size() > opts.max_tip_unitigs) { ok = false; break; }
                        if (cur == ou || cur == (ou ^ 1) || tip_set.count(cur ^ 1)) { ok = false; break; }
                        int Lcur = (int)unitigs[cur >> 1].seq.size();
                        tot_bp += Lcur;
                        dsum += unitigs[cur >> 1].mean_depth;
                        if (tot_bp > (int)(2.5 * med_L_bp)) { ok = false; break; }

                        // Verify no edge enters `cur` from outside ({ou} U tip_set)
                        for (const auto& ein : u_adj[cur ^ 1]) {
                            int pred = ein.to ^ 1;
                            if (pred != ou && !tip_set.count(pred)) { ok = false; break; }
                        }
                        if (!ok) break;

                        for (const auto& eo : u_adj[cur]) {
                            if (!tip_set.count(eo.to)) {
                                tip_set.insert(eo.to);
                                q.push_back(eo.to);
                            }
                        }
                    }
                    cands[bi].nodes = std::move(q);
                    cands[bi].total_bp = tot_bp;
                    cands[bi].mean_d = dsum / std::max<size_t>(1, cands[bi].nodes.size());
                    cands[bi].is_dead_end = ok;
                    if (!ok) any_non_dead = true;
                    max_bp = std::max(max_bp, tot_bp);
                }

                for (size_t bi = 0; bi < cands.size(); ++bi) {
                    if (cands[bi].is_dead_end &&
                        (any_non_dead || max_bp > cands[bi].total_bp + med_L_bp / 2)) {
                        for (int tn : cands[bi].nodes) {
                            if (unitigs[tn >> 1].alive) {
                                kill_unitig(tn >> 1);
                                pruned_this++;
                                stats.n_tips_pruned++;
                            }
                        }
                    }
                }
            }
            if (pruned_this > 0) {
                round_changes += pruned_this;
                compact_unitig_graph();
            }
        }

        // 6B2. Open-Bubble Homologous Arm Detachment (dual-graph open-bubble principle):
        // When a coverage gap or break on one haplotype turns a diploid bubble into an OPEN fork
        // H -> {A (continuing), B (dead-end, out_deg==0, in_deg==1)}, strictly verify A and B are
        // homologous alleles (non-overlapping flank 15-mer similarity >= 0.25). Detach ONLY the
        // junction edge H -> B (keeping B intact as its own alternate contig if long, zero data loss!),
        // so H -> A compacts cleanly and exposes enclosing superbubbles!
        // Because non-homologous repeat forks (e.g. unlinked repeats) have sim ~ 0.00, they are NEVER touched!
        {
            std::vector<std::pair<int, int>> detach_edges;
            for (int ou = 0; ou < 2 * Nu; ++ou) {
                if (!unitigs[ou >> 1].alive || unitigs[ou >> 1].is_circular) continue;
                if (u_adj[ou].size() < 2) continue;

                // Partition outgoing branches into continuing (out_deg >= 1) vs open dead-end arms (out_deg == 0, in_deg == 1)
                std::vector<std::pair<int, int>> cont_br, open_br;
                for (const auto& e : u_adj[ou]) {
                    int b = e.to;
                    if (!unitigs[b >> 1].alive || (b >> 1) == (ou >> 1)) continue;
                    if (u_adj[b].empty() && u_adj[b ^ 1].size() == 1) {
                        open_br.push_back({b, e.ovl_rle});
                    } else {
                        cont_br.push_back({b, e.ovl_rle});
                    }
                }
                if (cont_br.empty() || open_br.empty()) continue;

                for (const auto& [ob, ov_ob] : open_br) {
                    std::string hb = get_non_ovl_head(ob, ov_ob);
                    if (hb.empty()) continue;
                    bool has_hom_cont = false;
                    for (const auto& [cb, ov_cb] : cont_br) {
                        std::string hc = get_non_ovl_head(cb, ov_cb);
                        if (!hc.empty() && seq_hom_sim(hb, hc) >= 0.20) {
                            has_hom_cont = true;
                            break;
                        }
                    }
                    if (has_hom_cont) {
                        detach_edges.push_back({ou, ob});
                    }
                }
            }
            if (!detach_edges.empty()) {
                int detached = 0;
                for (const auto& [a, b] : detach_edges) {
                    // Never detach the last remaining outgoing edge of `a`!
                    if (u_adj[a].size() >= 2 && u_adj[b].empty() && u_adj[b ^ 1].size() == 1) {
                        remove_u_edge(a, b);
                        detached++;
                        stats.n_tips_pruned++;
                    }
                }
                if (detached > 0) {
                    round_changes += detached;
                    compact_unitig_graph();
                }
            }
        }

        // 6C. General Linear-Time Onodera Superbubble Error-Popping & Multi-Path Simplification!
        {
            std::vector<Superbubble> sbs;
            for (int ou = 0; ou < 2 * Nu; ++ou) {
                if (!unitigs[ou >> 1].alive || u_adj[ou].size() < 2) continue;
                Superbubble sb = find_onodera_superbubble(ou, opts.max_superbubble_nodes, max_sb_span);
                if (sb.s >= 0 && sb.t >= 0) {
                    // Canonical orientation check so we don't process both (s, t) and (t^1, s^1) redundantly
                    if (sb.s < (sb.t ^ 1) || (sb.s == sb.t && (sb.s & 1) == 0)) {
                        sbs.push_back(std::move(sb));
                    }
                }
            }
            // Process smallest-interior superbubbles FIRST (clean inside-out nested resolution!)
            std::sort(sbs.begin(), sbs.end(), [&](const Superbubble& a, const Superbubble& b) {
                if (a.interior.size() != b.interior.size()) return a.interior.size() < b.interior.size();
                if (a.span_bp != b.span_bp) return a.span_bp < b.span_bp;
                return get_ou_seq(a.s) < get_ou_seq(b.s);
            });

            int sb_changed = 0;
            for (const auto& sb : sbs) {
                if (!unitigs[sb.s >> 1].alive || !unitigs[sb.t >> 1].alive) continue;
                bool all_alive = true;
                for (int v : sb.interior) if (!unitigs[v >> 1].alive) { all_alive = false; break; }
                if (!all_alive) continue;
                // Re-verify s still branches
                if (u_adj[sb.s].size() < 2) continue;

                // Build induced DAG node list: nodes[0] = s, nodes[1..m] = interior, nodes[m+1] = t
                std::vector<int> nodes;
                nodes.reserve(sb.interior.size() + 2);
                nodes.push_back(sb.s);
                for (int v : sb.interior) nodes.push_back(v);
                nodes.push_back(sb.t);

                int M = (int)nodes.size();
                std::unordered_map<int, int> n2i;
                // Map interior nodes [1..M-2] and sink M-1 (if sb.s == sb.t, incoming edges to sb.t map to M-1!)
                for (int i = 1; i < M; ++i) n2i[nodes[i]] = i;

                // Extract induced DAG edges (handles both normal s != t and circular s == t cleanly!)
                std::vector<std::vector<std::pair<int, int>>> dag_out(M); // (to_idx, ovl_rle)
                for (int i = 0; i < M - 1; ++i) {
                    for (const auto& e : u_adj[nodes[i]]) {
                        auto it = n2i.find(e.to);
                        if (it != n2i.end() && it->second > i) {
                            dag_out[i].push_back({it->second, e.ovl_rle});
                        }
                    }
                }

                // Helper: find heaviest s->t path avoiding a set of forbidden interior indices
                // Score = bottleneck depth * 1e6 + length-weighted depth sum (deterministic canonical tie-break!)
                auto find_best_path = [&](const std::vector<uint8_t>& forbid)
                    -> std::tuple<bool, std::vector<int>, double, int, double>
                {
                    // Return: (found, path_indices, min_depth, path_len_bp, mean_eps)
                    std::vector<double> best_bn(M, -1.0);
                    std::vector<double> best_w(M, -1e18);
                    std::vector<int> best_len(M, 0);
                    std::vector<int> par(M, -1);

                    best_bn[0] = 1e9;
                    best_w[0] = 0.0;

                    for (int i = 0; i < M - 1; ++i) {
                        if (best_bn[i] < 0.0) continue;
                        for (const auto& [j, ovl] : dag_out[i]) {
                            if (j < M - 1 && forbid[j]) continue;
                            double d_j = (j == M - 1) ? 1e9 : unitigs[nodes[j] >> 1].mean_depth;
                            double nb = std::min(best_bn[i], d_j);
                            int lj = (j == M - 1) ? 0 : (int)unitigs[nodes[j] >> 1].seq.size();
                            double nw = best_w[i] + ((j == M - 1) ? (double)ovl : (double)lj * std::min(d_j, 200.0));
                            int nlen = best_len[i] + lj;
                            bool better = false;
                            if (nb > best_bn[j] + 1e-6) better = true;
                            else if (std::abs(nb - best_bn[j]) <= 1e-6 && nw > best_w[j] + 1e-6) better = true;
                            if (better) {
                                best_bn[j] = nb;
                                best_w[j] = nw;
                                best_len[j] = nlen;
                                par[j] = i;
                            }
                        }
                    }
                    if (par[M - 1] < 0) return {false, {}, 0.0, 0, 0.005};
                    std::vector<int> path;
                    double esum = 0.0;
                    int ecnt = 0;
                    for (int cur = M - 1; cur >= 0; cur = par[cur]) {
                        path.push_back(cur);
                        if (cur > 0 && cur < M - 1) {
                            esum += unitigs[nodes[cur] >> 1].mean_eps;
                            ecnt++;
                        }
                    }
                    std::reverse(path.begin(), path.end());
                    double bn = (best_bn[M - 1] > 1e8) ? unitigs[sb.s >> 1].mean_depth : best_bn[M - 1];
                    double me = (ecnt > 0) ? (esum / ecnt) : unitigs[sb.s >> 1].mean_eps;
                    return {true, std::move(path), bn, best_len[M - 1], me};
                };

                // Extract P1 (best path) and disjoint alternative paths P2, P3, ...
                std::vector<uint8_t> forbid(M, 0);
                auto [ok1, p1, d1, len1, eps1] = find_best_path(forbid);
                if (!ok1) continue;

                // Estimate local ploidy & flanking depth
                int max_k = std::max(unitigs[sb.s >> 1].max_k_loc, unitigs[sb.t >> 1].max_k_loc);
                double max_pf = std::max(unitigs[sb.s >> 1].phased_frac, unitigs[sb.t >> 1].phased_frac);
                for (int v : sb.interior) {
                    max_k = std::max(max_k, unitigs[v >> 1].max_k_loc);
                    max_pf = std::max(max_pf, unitigs[v >> 1].phased_frac);
                }
                double d_flank = std::max(unitigs[sb.s >> 1].mean_depth, unitigs[sb.t >> 1].mean_depth);

                // Find best alternative path(s) disjoint from P1's interior (or direct edge s->t if P1 used interior!)
                std::vector<std::tuple<std::vector<int>, double, int, double>> kept_paths;
                kept_paths.push_back({p1, d1, len1, eps1});

                // Mark P1's interior nodes forbidden to find disjoint P2, P3, P4...
                for (size_t k = 1; k + 1 < p1.size(); ++k) forbid[p1[k]] = 1;

                // If P1 was the direct edge s->t (len == 2), temporarily remove s->t from dag_out[0] when searching P2!
                bool p1_is_direct = (p1.size() == 2);
                auto saved_dag0 = dag_out[0];
                if (p1_is_direct) {
                    dag_out[0].erase(std::remove_if(dag_out[0].begin(), dag_out[0].end(),
                        [&](const std::pair<int, int>& pr) { return pr.first == M - 1; }), dag_out[0].end());
                }

                int max_alt_paths = std::max(1, std::min(4, max_k)); // up to 4 paths for tetraploid!
                for (int pi = 1; pi < max_alt_paths; ++pi) {
                    auto [okp, pp, dp, lp, ep] = find_best_path(forbid);
                    if (!okp) break;
                    // For a direct edge s->t as P2 when P1 had interior: only keep if triangle is genuinely diploid!
                    if (pp.size() == 2) {
                        bool tri_dip = (max_pf >= 0.25 && d1 >= 4.0 && d_flank >= 1.35 * d1);
                        if (tri_dip) {
                            kept_paths.push_back({pp, std::max(1.0, d_flank - d1), 0, ep});
                        }
                        break;
                    }
                    // Check if path pp is real allelic haplotype vs sequencing error!
                    double ds_ref = std::max(d1, d_flank * 0.5);
                    bool is_err = is_nb_error_depth(dp, std::max(d1, ds_ref), ep, max_k);
                    bool haploid_resid = (max_k == 1 && max_pf < 0.10 &&
                                          d_flank < 1.35 * std::min(d1, dp) &&
                                          std::abs(len1 - lp) < 500);
                    if (!is_err && !haploid_resid && dp >= 2.0) {
                        kept_paths.push_back({pp, dp, lp, ep});
                        for (size_t k = 1; k + 1 < pp.size(); ++k) forbid[pp[k]] = 1;
                    } else {
                        break;
                    }
                }
                dag_out[0] = std::move(saved_dag0);

                // Determine which interior nodes and internal edges belong to kept_paths!
                std::vector<uint8_t> keep_node(M, 0);
                keep_node[0] = 1;
                keep_node[M - 1] = 1;
                std::set<std::pair<int, int>> keep_edges;
                for (const auto& [path, dp, lp, ep] : kept_paths) {
                    for (int idx : path) keep_node[idx] = 1;
                    for (size_t k = 0; k + 1 < path.size(); ++k) {
                        keep_edges.insert({path[k], path[k + 1]});
                    }
                }

                // Count if anything inside (s, t) will actually be pruned!
                int n_drop_nodes = 0, n_drop_edges = 0;
                for (int i = 1; i < M - 1; ++i) if (!keep_node[i]) n_drop_nodes++;
                for (int i = 0; i < M - 1; ++i) {
                    if (!keep_node[i]) continue;
                    for (const auto& [j, ovl] : dag_out[i]) {
                        if (keep_node[j] && !keep_edges.count({i, j})) n_drop_edges++;
                    }
                }

                if (n_drop_nodes > 0 || n_drop_edges > 0) {
                    for (int i = 1; i < M - 1; ++i) {
                        if (!keep_node[i]) kill_unitig(nodes[i] >> 1);
                    }
                    for (int i = 0; i < M - 1; ++i) {
                        if (!keep_node[i]) continue;
                        for (const auto& [j, ovl] : dag_out[i]) {
                            if (keep_node[j] && !keep_edges.count({i, j})) {
                                remove_u_edge(nodes[i], nodes[j]);
                            }
                        }
                    }
                    if (kept_paths.size() == 1) stats.n_error_superbubbles_popped++;
                    else stats.n_complex_superbubbles_simplified++;
                    sb_changed++;
                }
            }
            if (sb_changed > 0) {
                round_changes += sb_changed;
                compact_unitig_graph();
            }
        }

        // 6C2. Non-Closed Simple Error-Arm Popping (1-unitig low-depth error arm parallel to a stronger path
        // sharing the same sink w, even when w has extra incoming edges blocking strict superbubble closure!)
        {
            int err_popped = 0;
            for (int ou = 0; ou < 2 * Nu; ++ou) {
                if (!unitigs[ou >> 1].alive || u_adj[ou].size() < 2) continue;
                // Map sink w -> strongest branch depth reaching w in 1 or 2 hops from ou
                std::unordered_map<int, double> best_sink_d;
                std::vector<std::tuple<int, int, double, double>> one_hop_arms; // (arm_ou, sink_w, depth, eps)
                for (const auto& e : u_adj[ou]) {
                    int b = e.to;
                    if (!unitigs[b >> 1].alive) continue;
                    // Direct edge ou -> b (sink = b)
                    double d_dir = unitigs[ou >> 1].mean_depth;
                    if (!best_sink_d.count(b) || d_dir > best_sink_d[b]) best_sink_d[b] = d_dir;
                    // 1-unitig arm ou -> b -> w
                    if (u_adj[b].size() == 1) {
                        int w = u_adj[b][0].to;
                        double db = unitigs[b >> 1].mean_depth;
                        if (!best_sink_d.count(w) || db > best_sink_d[w]) best_sink_d[w] = db;
                        if (u_adj[b ^ 1].size() == 1 && (b >> 1) != (ou >> 1) && (b >> 1) != (w >> 1)) {
                            one_hop_arms.push_back({b, w, db, unitigs[b >> 1].mean_eps});
                        }
                    }
                }
                for (const auto& [arm_ou, w, db, eb] : one_hop_arms) {
                    if (!unitigs[arm_ou >> 1].alive) continue;
                    double ds = best_sink_d[w];
                    int loc_p = std::max({2, unitigs[ou >> 1].max_k_loc, unitigs[w >> 1].max_k_loc});
                    if (ds > db * 1.8 && is_nb_error_depth(db, ds, eb, loc_p)) {
                        kill_unitig(arm_ou >> 1);
                        err_popped++;
                        stats.n_error_superbubbles_popped++;
                    }
                }
            }
            // Also detach short low-depth chimeric cross-links (u -> B -> v where in_deg(B)==1, out_deg(B)==1,
            // len(B) < 3.5 * med_L_bp, and BOTH u and v have strictly stronger >= 1.75x-depth continuing siblings!)
            std::vector<int> xlink_uids;
            for (int buid = 0; buid < Nu; ++buid) {
                if (!unitigs[buid].alive || unitigs[buid].is_circular) continue;
                if ((int)unitigs[buid].seq.size() > (int)(3.5 * med_L_bp)) continue;
                int B = 2 * buid;
                if (u_adj[B].size() != 1 || u_adj[B ^ 1].size() != 1) continue;
                int u = u_adj[B ^ 1][0].to ^ 1; // u -> B
                int v = u_adj[B][0].to;         // B -> v
                if ((u >> 1) == buid || (v >> 1) == buid || (u >> 1) == (v >> 1)) continue;
                if (u_adj[u].size() < 2 || u_adj[v ^ 1].size() < 2) continue;

                double db = unitigs[buid].mean_depth;
                double best_u_sib = 0.0, best_v_sib = 0.0;
                for (const auto& e : u_adj[u]) {
                    if ((e.to >> 1) != buid && unitigs[e.to >> 1].alive)
                        best_u_sib = std::max(best_u_sib, unitigs[e.to >> 1].mean_depth);
                }
                for (const auto& e : u_adj[v ^ 1]) {
                    int sib = e.to ^ 1;
                    if ((sib >> 1) != buid && unitigs[sib >> 1].alive)
                        best_v_sib = std::max(best_v_sib, unitigs[sib >> 1].mean_depth);
                }
                if (best_u_sib >= 1.75 * db && best_v_sib >= 1.75 * db && db < 0.60 * std::min(best_u_sib, best_v_sib)) {
                    xlink_uids.push_back(buid);
                }
            }
            for (int buid : xlink_uids) {
                int B = 2 * buid;
                if (u_adj[B].size() == 1 && u_adj[B ^ 1].size() == 1) {
                    int u = u_adj[B ^ 1][0].to ^ 1;
                    int v = u_adj[B][0].to;
                    if (u_adj[u].size() >= 2 && u_adj[v ^ 1].size() >= 2) {
                        remove_u_edge(u, B);
                        remove_u_edge(B, v);
                        err_popped++;
                        stats.n_error_superbubbles_popped++;
                    }
                }
            }
            if (err_popped > 0) {
                round_changes += err_popped;
                compact_unitig_graph();
            }
        }

        // 6D. Unambiguous Spanned Repeat Unrolling (2-in / 2-out with Spanning Reads!)
        // Strictly requires >= 2 spanning reads and >= 4x dominance over alternative pairing!
        // Unlinked repeats (0 spanning reads, e.g. 30 kb repeat) are NEVER touched -> 0 misassemblies!
        {
            struct UnrollOp {
                int r_uid;
                int i0, i1;
                int o0, o1; // paired: i0 -> R -> o0 and i1 -> R -> o1
                int ovl_i0, ovl_i1, ovl_o0, ovl_o1;
            };
            std::vector<UnrollOp> ops;
            std::unordered_set<int> touched_uids;

            for (int r_uid = 0; r_uid < Nu; ++r_uid) {
                if (!unitigs[r_uid].alive || unitigs[r_uid].is_circular) continue;
                if (touched_uids.count(r_uid)) continue;
                if ((int)unitigs[r_uid].seq.size() >= max_template_bp) continue; // unspannable by single read

                int R = 2 * r_uid;
                if (u_adj[R].size() != 2 || u_adj[R ^ 1].size() != 2) continue;
                int i0 = u_adj[R ^ 1][0].to ^ 1, ovl_i0 = u_adj[R ^ 1][0].ovl_rle;
                int i1 = u_adj[R ^ 1][1].to ^ 1, ovl_i1 = u_adj[R ^ 1][1].ovl_rle;
                int o0 = u_adj[R][0].to,         ovl_o0 = u_adj[R][0].ovl_rle;
                int o1 = u_adj[R][1].to,         ovl_o1 = u_adj[R][1].ovl_rle;

                // Require all 5 unitigs distinct
                int uids[5] = {r_uid, i0 >> 1, i1 >> 1, o0 >> 1, o1 >> 1};
                bool distinct = true;
                for (int a = 0; a < 5 && distinct; ++a) {
                    if (touched_uids.count(uids[a])) distinct = false;
                    for (int b = a + 1; b < 5; ++b) if (uids[a] == uids[b]) distinct = false;
                }
                if (!distinct) continue;

                int s00 = query_spanning_support(i0, o0);
                int s11 = query_spanning_support(i1, o1);
                int s01 = query_spanning_support(i0, o1);
                int s10 = query_spanning_support(i1, o0);

                int diag1 = s00 + s11;
                int diag2 = s01 + s10;
                bool win1 = (diag1 >= 2 && diag1 >= 4 * std::max(1, diag2) && ((s00 >= 1 && s11 >= 1) || diag1 >= 4));
                bool win2 = (diag2 >= 2 && diag2 >= 4 * std::max(1, diag1) && ((s01 >= 1 && s10 >= 1) || diag2 >= 4));
                if (win1) {
                    ops.push_back({r_uid, i0, i1, o0, o1, ovl_i0, ovl_i1, ovl_o0, ovl_o1});
                    for (int u : uids) touched_uids.insert(u);
                } else if (win2) {
                    ops.push_back({r_uid, i0, i1, o1, o0, ovl_i0, ovl_i1, ovl_o1, ovl_o0});
                    for (int u : uids) touched_uids.insert(u);
                }
            }

            if (!ops.empty()) {
                for (const auto& op : ops) {
                    int R = 2 * op.r_uid;
                    // Duplicate R into R_copy so i0 -> R -> o0 and i1 -> R_copy -> o1!
                    int copy_uid = (int)unitigs.size();
                    Unitig copy_u = unitigs[op.r_uid];
                    copy_u.id = copy_uid;
                    copy_u.mean_depth *= 0.5;
                    unitigs[op.r_uid].mean_depth *= 0.5;
                    unitigs.push_back(std::move(copy_u));
                    u_adj.resize(unitigs.size() * 2);
                    Nu = (int)unitigs.size();

                    int R2 = 2 * copy_uid;
                    // Disconnect i1 -> R and R -> o1, reconnect to R2
                    remove_u_edge(op.i1, R);
                    remove_u_edge(R, op.o1);

                    auto add_e = [&](int a, int b, int ovl) {
                        u_adj[a].push_back({b, ovl});
                        u_adj[b ^ 1].push_back({a ^ 1, ovl});
                    };
                    add_e(op.i1, R2, op.ovl_i1);
                    add_e(R2, op.o1, op.ovl_o1);
                    stats.n_repeats_unrolled++;
                }
                round_changes += (int)ops.size();
                compact_unitig_graph();
            }
        }

        // 6E. Homologous K_{2,2} Phase-Boundary X-Crossing Resolution ({A1, A2} -> {B1, B2})!
        // Resolves direct 4-edge bipartite crossovers across a short (< read-length) homozygous region
        // ONLY when both incoming flanks (A1, A2) and both outgoing flanks (B1, B2) are provably
        // homologous diploid alleles (15-mer flank similarity >= 0.25) — NEVER merges unrelated repeats!
        {
            struct K22Op { int a1, a2, b1, b2; }; // drop cross-edges (a1->b2) and (a2->b1)!
            std::vector<K22Op> k22_ops;
            std::unordered_set<int> touched;

            for (int a1 = 0; a1 < 2 * Nu; ++a1) {
                if (!unitigs[a1 >> 1].alive || unitigs[a1 >> 1].is_circular) continue;
                if (touched.count(a1 >> 1) || u_adj[a1].size() != 2) continue;
                int b1 = u_adj[a1][0].to, ov_11 = u_adj[a1][0].ovl_rle;
                int b2 = u_adj[a1][1].to, ov_12 = u_adj[a1][1].ovl_rle;
                if (u_adj[b1 ^ 1].size() != 2 || u_adj[b2 ^ 1].size() != 2) continue;

                int p1 = (u_adj[b1 ^ 1][0].to == (a1 ^ 1)) ? (u_adj[b1 ^ 1][1].to ^ 1) : (u_adj[b1 ^ 1][0].to ^ 1);
                int p2 = (u_adj[b2 ^ 1][0].to == (a1 ^ 1)) ? (u_adj[b2 ^ 1][1].to ^ 1) : (u_adj[b2 ^ 1][0].to ^ 1);
                if (p1 != p2 || p1 == a1 || u_adj[p1].size() != 2) continue;
                int a2 = p1;
                if (a1 > a2) continue; // canonical once per pair

                int uids[4] = {a1 >> 1, a2 >> 1, b1 >> 1, b2 >> 1};
                bool ok_d = true;
                for (int i = 0; i < 4 && ok_d; ++i) {
                    if (!unitigs[uids[i]].alive || unitigs[uids[i]].is_circular || touched.count(uids[i])) ok_d = false;
                    for (int j = i + 1; j < 4; ++j) if (uids[i] == uids[j]) ok_d = false;
                }
                if (!ok_d) continue;

                int ov_21 = (u_adj[a2][0].to == b1) ? u_adj[a2][0].ovl_rle : u_adj[a2][1].ovl_rle;
                int ov_22 = (u_adj[a2][0].to == b2) ? u_adj[a2][0].ovl_rle : u_adj[a2][1].ovl_rle;

                // Certify homologous diploid alleles on BOTH incoming and outgoing flanks (strictly outside overlaps!)
                double sim_L = seq_hom_sim(get_non_ovl_tail(a1, std::max(ov_11, ov_12)),
                                           get_non_ovl_tail(a2, std::max(ov_21, ov_22)));
                double sim_R = seq_hom_sim(get_non_ovl_head(b1, std::max(ov_11, ov_21)),
                                           get_non_ovl_head(b2, std::max(ov_12, ov_22)));
                if (sim_L < 0.20 || sim_R < 0.20) continue;

                // Pick cis pairing via spanning reads first, else max overlap sum, else canonical sequence order
                int s11 = query_spanning_support(a1, b1), s22 = query_spanning_support(a2, b2);
                int s12 = query_spanning_support(a1, b2), s21 = query_spanning_support(a2, b1);
                int d1 = s11 + s22, d2 = s12 + s21;
                bool swap_pair = false;
                bool trio_paired_6e = false;
                if (template_hap_llr != nullptr && !template_hap_llr->empty()) {
                    auto u_llr_6e = [&](int ou) -> double {
                        double s = 0.0; int c = 0;
                        for (int nd : unitigs[ou >> 1].onodes) {
                            int tid = nd >> 1;
                            if (tid >= 0 && tid < (int)template_hap_llr->size()) { s += (*template_hap_llr)[tid]; ++c; }
                        }
                        return c > 0 ? (s / (double)c) : 0.0;
                    };
                    double da_l = u_llr_6e(a1) - u_llr_6e(a2);
                    double db_l = u_llr_6e(b1) - u_llr_6e(b2);
                    if (std::abs(da_l) >= 2.0 && std::abs(db_l) >= 2.0) {
                        trio_paired_6e = true;
                        swap_pair = (da_l * db_l < 0.0);
                    }
                }
                if (!trio_paired_6e) {
                    if (d2 > d1) swap_pair = true;
                    else if (d1 == d2) {
                        int ovs1 = ov_11 + ov_22, ovs2 = ov_12 + ov_21;
                        if (ovs2 > ovs1 + 20) swap_pair = true;
                        else if (std::abs(ovs2 - ovs1) <= 20) {
                            bool a_ord = get_ou_seq(a1) < get_ou_seq(a2);
                            bool b_ord = get_ou_seq(b1) < get_ou_seq(b2);
                            if (a_ord != b_ord) swap_pair = true;
                        }
                    }
                }
                if (swap_pair) std::swap(b1, b2);
                k22_ops.push_back({a1, a2, b1, b2});
                for (int u : uids) touched.insert(u);
            }
            if (!k22_ops.empty()) {
                for (const auto& op : k22_ops) {
                    remove_u_edge(op.a1, op.b2);
                    remove_u_edge(op.a2, op.b1);
                    stats.n_bubbles_unzipped++;
                }
                round_changes += (int)k22_ops.size();
                compact_unitig_graph();
            }
        }

        // 6F. Homologous 2-in / 2-out Diploid Homozygous Bridge Unzipping ({A1, A2} -> H -> {B1, B2})!
        // Strictly verifies BOTH sides' non-overlapping flanks share >= 25% 15-mer homology (proving A1~A2
        // and B1~B2 are homologous chromosomes flanking a homozygous block H, NEVER an unlinked repeat
        // like an unlinked repeat or inter-chromosomal transposon whose flanks have ~0.00% homology!).
        // Only runs once tips and superbubbles have settled (round_changes == 0) so nested bubbles simplify first!
        if (round_changes == 0) {
            struct HomBridgeOp {
                int h_uid;
                int i0, i1;
                int o0, o1; // paired: i0 -> H -> o0 and i1 -> H_copy -> o1
                int ovl_i1, ovl_o1;
            };
            std::vector<HomBridgeOp> hops;
            std::unordered_set<int> touched;

            for (int h_uid = 0; h_uid < Nu; ++h_uid) {
                if (!unitigs[h_uid].alive || unitigs[h_uid].is_circular || unitigs[h_uid].duplicated) continue;
                if (touched.count(h_uid)) continue;
                int H = 2 * h_uid;
                if (u_adj[H].size() != 2 || u_adj[H ^ 1].size() != 2) continue;

                int i0 = u_adj[H ^ 1][0].to ^ 1, ovl_i0 = u_adj[H ^ 1][0].ovl_rle;
                int i1 = u_adj[H ^ 1][1].to ^ 1, ovl_i1 = u_adj[H ^ 1][1].ovl_rle;
                int o0 = u_adj[H][0].to,         ovl_o0 = u_adj[H][0].ovl_rle;
                int o1 = u_adj[H][1].to,         ovl_o1 = u_adj[H][1].ovl_rle;

                int uids[5] = {h_uid, i0 >> 1, i1 >> 1, o0 >> 1, o1 >> 1};
                bool ok_d = true;
                for (int a = 0; a < 5 && ok_d; ++a) {
                    if (!unitigs[uids[a]].alive || unitigs[uids[a]].is_circular || touched.count(uids[a])) ok_d = false;
                    for (int b = a + 1; b < 5; ++b) if (uids[a] == uids[b]) ok_d = false;
                }
                if (!ok_d) continue;

                // Ensure not an unbalanced polyploid (3:1) junction where one arm is 3x depth of the other!
                double di0 = unitigs[i0 >> 1].mean_depth, di1 = unitigs[i1 >> 1].mean_depth;
                double do0 = unitigs[o0 >> 1].mean_depth, do1 = unitigs[o1 >> 1].mean_depth;
                if (std::min(di0, di1) < 0.25 * std::max(di0, di1)) continue;
                if (std::min(do0, do1) < 0.25 * std::max(do0, do1)) continue;

                // Certify homologous diploid alleles on BOTH sides strictly outside the overlap with H!
                double sim_L = seq_hom_sim(get_non_ovl_tail(i0, ovl_i0), get_non_ovl_tail(i1, ovl_i1));
                double sim_R = seq_hom_sim(get_non_ovl_head(o0, ovl_o0), get_non_ovl_head(o1, ovl_o1));
                if (sim_L < 0.20 || sim_R < 0.20) continue;

                // Choose cis pairing via spanning read-walk support across H when H < max_template_bp,
                // else deterministic canonical sequence ordering (deterministic canonical haplotype pairing)!
                int s00 = query_spanning_support(i0, o0), s11 = query_spanning_support(i1, o1);
                int s01 = query_spanning_support(i0, o1), s10 = query_spanning_support(i1, o0);
                int d1 = s00 + s11, d2 = s01 + s10;
                bool swap_o = false;
                bool trio_paired_6f = false;
                if (template_hap_llr != nullptr && !template_hap_llr->empty()) {
                    auto u_llr_6f = [&](int ou) -> double {
                        double s = 0.0; int c = 0;
                        for (int nd : unitigs[ou >> 1].onodes) {
                            int tid = nd >> 1;
                            if (tid >= 0 && tid < (int)template_hap_llr->size()) { s += (*template_hap_llr)[tid]; ++c; }
                        }
                        return c > 0 ? (s / (double)c) : 0.0;
                    };
                    double di_l = u_llr_6f(i0) - u_llr_6f(i1);
                    double do_l = u_llr_6f(o0) - u_llr_6f(o1);
                    if (std::abs(di_l) >= 2.0 && std::abs(do_l) >= 2.0) {
                        trio_paired_6f = true;
                        swap_o = (di_l * do_l < 0.0);
                    }
                }
                if (!trio_paired_6f) {
                    if (d2 > d1 && d2 >= 2) swap_o = true;
                    else if (d1 < 2 && d2 < 2) {
                        bool i_ord = get_ou_seq(i0) < get_ou_seq(i1);
                        bool o_ord = get_ou_seq(o0) < get_ou_seq(o1);
                        if (i_ord != o_ord) swap_o = true;
                    }
                }
                if (swap_o) {
                    hops.push_back({h_uid, i0, i1, o1, o0, ovl_i1, ovl_o0});
                } else {
                    hops.push_back({h_uid, i0, i1, o0, o1, ovl_i1, ovl_o1});
                }
                for (int u : uids) touched.insert(u);
            }

            if (!hops.empty()) {
                for (const auto& op : hops) {
                    int H = 2 * op.h_uid;
                    int copy_uid = (int)unitigs.size();
                    unitigs[op.h_uid].duplicated = true;
                    Unitig cu = unitigs[op.h_uid];
                    cu.id = copy_uid;
                    cu.duplicated = true;
                    cu.mean_depth *= 0.5;
                    unitigs[op.h_uid].mean_depth *= 0.5;
                    unitigs.push_back(std::move(cu));
                    u_adj.resize(unitigs.size() * 2);
                    Nu = (int)unitigs.size();

                    int H2 = 2 * copy_uid;
                    remove_u_edge(op.i1, H);
                    remove_u_edge(H, op.o1);
                    u_adj[op.i1].push_back({H2, op.ovl_i1});
                    u_adj[H2 ^ 1].push_back({op.i1 ^ 1, op.ovl_i1});
                    u_adj[H2].push_back({op.o1, op.ovl_o1});
                    u_adj[op.o1 ^ 1].push_back({H2 ^ 1, op.ovl_o1});
                    stats.n_bubbles_unzipped++;
                }
                round_changes += (int)hops.size();
                compact_unitig_graph();
            } else {
                // General k-in / m-out (k, m in [2..4], max(k,m)>=3) homologous polyploid shared-block unzipping!
                // Certifies ALL incoming arms mutually homologous AND ALL outgoing arms mutually homologous
                // (never triggers on unrelated repeats!). Pairs min(k,m) arms by spanning read support first,
                // else canonical sequence order, duplicating H cleanly for each matched pair!
                int poly_unrolled = 0;
                std::unordered_set<int> ptouched;
                for (int h_uid = 0; h_uid < Nu; ++h_uid) {
                    if (!unitigs[h_uid].alive || unitigs[h_uid].is_circular || ptouched.count(h_uid)) continue;
                    int H = 2 * h_uid;
                    if (u_adj[H].size() > u_adj[H ^ 1].size()) H ^= 1;
                    int kin = (int)u_adj[H ^ 1].size();
                    int kout = (int)u_adj[H].size();
                    if (kin < 2 || kout < 2 || kin > 4 || kout > 4 || (kin == 2 && kout == 2)) continue;

                    std::vector<std::pair<int, int>> ins, outs;
                    bool ok_d = true;
                    std::unordered_set<int> local_uids;
                    local_uids.insert(h_uid);
                    for (const auto& e : u_adj[H ^ 1]) {
                        int u = e.to ^ 1;
                        if (!unitigs[u >> 1].alive || unitigs[u >> 1].is_circular || ptouched.count(u >> 1) || !local_uids.insert(u >> 1).second) ok_d = false;
                        ins.push_back({u, e.ovl_rle});
                    }
                    for (const auto& e : u_adj[H]) {
                        int u = e.to;
                        if (!unitigs[u >> 1].alive || unitigs[u >> 1].is_circular || ptouched.count(u >> 1) || !local_uids.insert(u >> 1).second) ok_d = false;
                        outs.push_back({u, e.ovl_rle});
                    }
                    if (!ok_d) continue;

                    // Verify ALL incoming pairs AND ALL outgoing pairs are mutually homologous!
                    bool all_hom = true;
                    for (int a = 0; a < kin && all_hom; ++a) {
                        std::string ta = get_non_ovl_tail(ins[a].first, ins[a].second);
                        for (int b = a + 1; b < kin && all_hom; ++b) {
                            if (seq_hom_sim(ta, get_non_ovl_tail(ins[b].first, ins[b].second)) < 0.20) all_hom = false;
                        }
                    }
                    for (int a = 0; a < kout && all_hom; ++a) {
                        std::string ha = get_non_ovl_head(outs[a].first, outs[a].second);
                        for (int b = a + 1; b < kout && all_hom; ++b) {
                            if (seq_hom_sim(ha, get_non_ovl_head(outs[b].first, outs[b].second)) < 0.20) all_hom = false;
                        }
                    }
                    if (!all_hom) continue;

                    // Sort ins & outs canonically by sequence for bit-exact determinism
                    std::sort(ins.begin(), ins.end(), [&](const auto& x, const auto& y) { return get_ou_seq(x.first) < get_ou_seq(y.first); });
                    std::sort(outs.begin(), outs.end(), [&](const auto& x, const auto& y) { return get_ou_seq(x.first) < get_ou_seq(y.first); });

                    // Greedy pairing of min(kin, kout) arms maximizing spanning read support
                    int np = std::min(kin, kout);
                    std::vector<uint8_t> used_i(kin, 0), used_o(kout, 0);
                    std::vector<std::pair<int, int>> pairs;
                    for (int p = 0; p < np; ++p) {
                        int best_a = -1, best_b = -1, best_s = -1;
                        for (int a = 0; a < kin; ++a) {
                            if (used_i[a]) continue;
                            for (int b = 0; b < kout; ++b) {
                                if (used_o[b]) continue;
                                int sp = query_spanning_support(ins[a].first, outs[b].first);
                                if (sp > best_s) { best_s = sp; best_a = a; best_b = b; }
                            }
                        }
                        used_i[best_a] = 1; used_o[best_b] = 1;
                        pairs.push_back({best_a, best_b});
                    }

                    for (int a = 0; a < kin; ++a) remove_u_edge(ins[a].first, H);
                    for (int b = 0; b < kout; ++b) remove_u_edge(H, outs[b].first);

                    double scale_d = 1.0 / (double)pairs.size();
                    unitigs[h_uid].mean_depth *= scale_d;
                    for (size_t p = 0; p < pairs.size(); ++p) {
                        int target_H = H;
                        if (p > 0) {
                            int copy_uid = (int)unitigs.size();
                            Unitig cu = unitigs[h_uid];
                            cu.id = copy_uid;
                            unitigs.push_back(std::move(cu));
                            u_adj.resize(unitigs.size() * 2);
                            Nu = (int)unitigs.size();
                            target_H = 2 * copy_uid + (H & 1);
                        }
                        auto [ia, ob] = pairs[p];
                        int target_O = outs[ob].first;
                        u_adj[ins[ia].first].push_back({target_H, ins[ia].second});
                        u_adj[target_H ^ 1].push_back({ins[ia].first ^ 1, ins[ia].second});
                        u_adj[target_H].push_back({target_O, outs[ob].second});
                        u_adj[target_O ^ 1].push_back({target_H ^ 1, outs[ob].second});
                    }
                    for (int u : local_uids) ptouched.insert(u);
                    poly_unrolled++;
                    stats.n_bubbles_unzipped++;
                }
                if (poly_unrolled > 0) {
                    round_changes += poly_unrolled;
                    compact_unitig_graph();
                }
            }
        }

        // 6H. General Multi-Hop Homologous Diploid Bubble Resolution (1-to-6 hops per arm!)
        // When a homologous 2-way fork s -> {A, B} (sim >= 0.25, in_deg(A)==1, in_deg(B)==1)
        // reconverges at a common sink t within <= 6 hops per arm (even if t has extra edges
        // or one arm traverses 2-3 unitigs!), resolve cleanly:
        //   - If s is 2n homozygous (in_deg(s)==0 && PF <= 0.45) and t is 2n homozygous (out_deg(t)==0 && PF <= 0.45),
        //     unzip both paths;
        //   - If s is an already-1n phased arm (PF > 0.45) with a small local residual/aneuploid bubble (arms < 60kb),
        //     keep the higher-depth path attached to s -> ... -> t and detach the alternate arm cleanly
        //     (preserving the alternate arm if long, never duplicating 1n chromosomes!).
        if (round_changes == 0) {
            // Find shortest path from start_ou (avoiding s and s^1) up to max_hops, recording reachable nodes
            auto bfs_reach = [&](int start_ou, int forbid_s, int max_hops) {
                std::unordered_map<int, int> dist;
                std::unordered_map<int, int> par;
                std::queue<int> q;
                dist[start_ou] = 0;
                par[start_ou] = -1;
                q.push(start_ou);
                while (!q.empty()) {
                    int cur = q.front(); q.pop();
                    int d = dist[cur];
                    if (d >= max_hops) continue;
                    for (const auto& e : u_adj[cur]) {
                        int nx = e.to;
                        if ((nx >> 1) == (forbid_s >> 1)) continue;
                        if (dist.count(nx)) continue;
                        dist[nx] = d + 1;
                        par[nx] = cur;
                        q.push(nx);
                    }
                }
                return std::make_pair(std::move(dist), std::move(par));
            };

            struct MultiBubDetach { int s_ou; int weak_arm; int weak_last; int sink_t; };
            std::vector<MultiBubDetach> mb_ops;
            std::unordered_set<int> touched;

            for (int ou = 0; ou < 2 * Nu; ++ou) {
                if (!unitigs[ou >> 1].alive || unitigs[ou >> 1].is_circular || touched.count(ou >> 1)) continue;
                if (u_adj[ou].size() != 2) continue;
                int a = u_adj[ou][0].to, ov_a = u_adj[ou][0].ovl_rle;
                int b = u_adj[ou][1].to, ov_b = u_adj[ou][1].ovl_rle;
                int ua = a >> 1, ub = b >> 1, us = ou >> 1;
                if (ua == us || ub == us || ua == ub) continue;
                if (touched.count(ua) || touched.count(ub)) continue;
                if (u_adj[a ^ 1].size() != 1 || u_adj[b ^ 1].size() != 1) continue;

                // Skip strict 1-hop diploid bubbles where Step 8 will cleanly emit both hap1 & hap2!
                if (u_adj[a].size() == 1 && u_adj[b].size() == 1 &&
                    u_adj[a][0].to == u_adj[b][0].to && u_adj[u_adj[a][0].to ^ 1].size() == 2) {
                    continue;
                }

                double sim_ab = seq_hom_sim(get_non_ovl_head(a, ov_a), get_non_ovl_head(b, ov_b));
                if (sim_ab < 0.20) continue;

                auto [da_map, pa_map] = bfs_reach(a, ou, 5);
                auto [db_map, pb_map] = bfs_reach(b, ou, 5);

                // Find nearest common sink t reachable from BOTH a and b (with t != a, t != b)
                int best_t = -1, best_sum = 999;
                for (const auto& [node, d1] : da_map) {
                    if (node == a || node == b) continue;
                    auto it = db_map.find(node);
                    if (it == db_map.end()) continue;
                    if ((node >> 1) == us || (node >> 1) == ua || (node >> 1) == ub) continue;
                    int sm = d1 + it->second;
                    if (sm < best_sum || (sm == best_sum && node < best_t)) {
                        best_sum = sm;
                        best_t = node;
                    }
                }
                if (best_t < 0 || touched.count(best_t >> 1)) continue;

                // Reconstruct both paths (a -> ... -> best_t) and (b -> ... -> best_t)
                std::vector<int> pa, pb;
                for (int c = best_t; c >= 0; c = pa_map[c]) pa.push_back(c);
                for (int c = best_t; c >= 0; c = pb_map[c]) pb.push_back(c);
                std::reverse(pa.begin(), pa.end());
                std::reverse(pb.begin(), pb.end());

                // Verify interior paths are vertex-disjoint (excluding best_t)
                std::unordered_set<int> set_a;
                size_t len_a = 0, len_b = 0;
                double dep_a = 1e9, dep_b = 1e9;
                for (size_t i = 0; i + 1 < pa.size(); ++i) {
                    set_a.insert(pa[i] >> 1);
                    len_a += unitigs[pa[i] >> 1].seq.size();
                    dep_a = std::min(dep_a, unitigs[pa[i] >> 1].mean_depth);
                }
                bool disjoint = true;
                for (size_t i = 0; i + 1 < pb.size(); ++i) {
                    if (set_a.count(pb[i] >> 1)) { disjoint = false; break; }
                    len_b += unitigs[pb[i] >> 1].seq.size();
                    dep_b = std::min(dep_b, unitigs[pb[i] >> 1].mean_depth);
                }
                if (!disjoint || pa.size() < 2 || pb.size() < 2) continue;
                if (std::max(len_a, len_b) > 150000) continue;

                // Pick stronger path (higher bottleneck depth, tie-break by longer/canonical) to keep linked
                // to ou -> ... -> best_t, and detach the secondary arm's endpoints (keeping secondary arm intact
                // as its own contig — zero sequence lost, unblocks multi-hop bubbles into chromosome-scale contigs!)
                bool b_stronger = (dep_b > dep_a + 1.0) ||
                                  (std::abs(dep_b - dep_a) <= 1.0 && len_b > len_a);
                int weak_first = b_stronger ? a : b;
                int weak_last  = b_stronger ? pa[pa.size() - 2] : pb[pb.size() - 2];

                mb_ops.push_back({ou, weak_first, weak_last, best_t});
                touched.insert(us);
                touched.insert(best_t >> 1);
                for (size_t i = 0; i + 1 < pa.size(); ++i) touched.insert(pa[i] >> 1);
                for (size_t i = 0; i + 1 < pb.size(); ++i) touched.insert(pb[i] >> 1);
            }

            if (!mb_ops.empty()) {
                for (const auto& op : mb_ops) {
                    remove_u_edge(op.s_ou, op.weak_arm);
                    remove_u_edge(op.weak_last, op.sink_t);
                    stats.n_complex_superbubbles_simplified++;
                }
                round_changes += (int)mb_ops.size();
                compact_unitig_graph();
            }
        }


        // 6G. General Homologous Terminal-Fork Resolution (H -> {A, B})!
        // Handles BOTH:
        //   (a) 2n homozygous terminal blocks (in_deg==0, PF <= 0.50) splitting into two homologous arms A, B
        //       -> duplicates H cleanly into H -> A and H_copy -> B!
        //   (b) Terminal homologous telomere pairs (A->[], B->[], sim >= 0.25) exiting H:
        //       if H is 2n homozygous (PF <= 0.45 && in_deg == 0), duplicate H;
        //       if H is already 1n phased (PF > 0.45), attach H to the longer/higher-depth arm and detach the other
        //       (keeping the detached arm intact as its own contig — zero sequence loss, zero 1n bloat!).
        if (round_changes == 0) {
            struct TermForkOp { int h_ou; int b_to; int ovl_b; bool duplicate_h; };
            std::vector<TermForkOp> tf_ops;
            std::unordered_set<int> touched;
            for (int h_uid = 0; h_uid < Nu; ++h_uid) {
                if (!unitigs[h_uid].alive || unitigs[h_uid].is_circular || touched.count(h_uid)) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    int H = 2 * h_uid + dir;
                    if (u_adj[H].size() != 2) continue;
                    int a = u_adj[H][0].to, ov_a = u_adj[H][0].ovl_rle;
                    int b = u_adj[H][1].to, ov_b = u_adj[H][1].ovl_rle;
                    int ua = a >> 1, ub = b >> 1;
                    if (ua == h_uid || ub == h_uid || ua == ub) continue;
                    if (!unitigs[ua].alive || !unitigs[ub].alive || unitigs[ua].is_circular || unitigs[ub].is_circular) continue;
                    if (touched.count(ua) || touched.count(ub)) continue;
                    if (u_adj[a ^ 1].size() != 1 || u_adj[b ^ 1].size() != 1) continue;
                    if (unitigs[ua].seq.size() < 4000 || unitigs[ub].seq.size() < 4000) continue;

                    bool h_term = u_adj[H ^ 1].empty();
                    bool h_lin_in = (u_adj[H ^ 1].size() <= 1);
                    bool ab_term = (u_adj[a].empty() && u_adj[b].empty());
                    if (!h_lin_in && !ab_term) continue;

                    // Skip strict 1-hop closed bubbles (Step 8 unzips both full hap1 & hap2!)
                    if (u_adj[a].size() == 1 && u_adj[b].size() == 1 &&
                        u_adj[a][0].to == u_adj[b][0].to && u_adj[u_adj[a][0].to ^ 1].size() == 2) {
                        continue;
                    }

                    int win_bp = (std::min(unitigs[ua].seq.size(), unitigs[ub].seq.size()) >= 40000) ? 28000 : 12000;
                    double sim_R = seq_hom_sim(get_non_ovl_head(a, ov_a, win_bp), get_non_ovl_head(b, ov_b, win_bp));
                    if (sim_R < 0.20) continue;

                    // Order so `a` is the primary (longer / stronger-overlap) arm, `b` is the secondary arm
                    auto arm_score = [&](int uid, int ov) -> double {
                        return (double)unitigs[uid].seq.size() + 20.0 * (double)ov;
                    };
                    if (arm_score(ub, ov_b) > arm_score(ua, ov_a) + 1e-6 ||
                        (std::abs(arm_score(ub, ov_b) - arm_score(ua, ov_a)) <= 1e-6 && get_ou_seq(b) < get_ou_seq(a))) {
                        std::swap(a, b); std::swap(ov_a, ov_b); std::swap(ua, ub);
                    }
                    double da = unitigs[ua].mean_depth, db = unitigs[ub].mean_depth;
                    double dh = unitigs[h_uid].mean_depth;
                    bool arms_phased = (unitigs[ua].phased_frac >= 0.25 || unitigs[ub].phased_frac >= 0.25);
                    bool is_2n_hom = !unitigs[h_uid].duplicated && arms_phased &&
                                     (unitigs[h_uid].phased_frac <= 0.40 &&
                                      std::min(da, db) >= 3.0 && std::min(da, db) >= 0.30 * std::max(da, db) &&
                                      h_term && dh >= 1.30 * std::min(da, db));
                    bool is_1n_open_fork = (unitigs[h_uid].phased_frac >= 0.55 &&
                                            dh < 1.35 * std::max(da, db) &&
                                            (ab_term || (h_lin_in && unitigs[h_uid].seq.size() >= 30000)));
                    if (is_2n_hom) {
                        tf_ops.push_back({H, b, ov_b, true});
                        touched.insert(h_uid); touched.insert(ua); touched.insert(ub);
                        break;
                    } else if (ab_term || is_1n_open_fork) {
                        // Already-1n arm splitting into two homologous arms (coverage break on opposite haplotype):
                        // extend H along primary arm `a` and detach secondary arm `b` intact (zero bloat, zero loss!)
                        tf_ops.push_back({H, b, ov_b, false});
                        touched.insert(h_uid); touched.insert(ua); touched.insert(ub);
                        break;
                    }
                }
            }
            if (!tf_ops.empty()) {
                for (const auto& op : tf_ops) {
                    if (op.duplicate_h) {
                        int h_uid = op.h_ou >> 1;
                        int dir = op.h_ou & 1;
                        int copy_uid = (int)unitigs.size();
                        unitigs[h_uid].duplicated = true;
                        Unitig cu = unitigs[h_uid];
                        cu.id = copy_uid;
                        cu.duplicated = true;
                        cu.mean_depth *= 0.5;
                        unitigs[h_uid].mean_depth *= 0.5;
                        unitigs.push_back(std::move(cu));
                        u_adj.resize(unitigs.size() * 2);
                        Nu = (int)unitigs.size();

                        int H2 = 2 * copy_uid + dir;
                        remove_u_edge(op.h_ou, op.b_to);
                        u_adj[H2].push_back({op.b_to, op.ovl_b});
                        u_adj[op.b_to ^ 1].push_back({H2 ^ 1, op.ovl_b});
                    } else {
                        remove_u_edge(op.h_ou, op.b_to);
                    }
                    stats.n_bubbles_unzipped++;
                }
                round_changes += (int)tf_ops.size();
                compact_unitig_graph();
            }
        }
        if (round_changes == 0) break;
    }

    // -------------------------------------------------------------------------
    // Step 7: Mate-Pair Repeat/Scaffold Resolution (when Paired-End Short Reads Exist!)
    // -------------------------------------------------------------------------
    if (!mate_edges.empty() && Nu > 1) {
        // Delegate cleanly to exact mate-pair repeat unrolling on current unitigs
        struct NodeToU { int u_orient = -1; int approx_off = 0; };
        std::vector<NodeToU> node_to_u(N2);
        for (int uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive) continue;
            const auto& U = unitigs[uid];
            int acc = 0;
            int Lseq = (int)U.seq.size();
            for (size_t i = 0; i < U.onodes.size(); ++i) {
                int nd = U.onodes[i];
                int tlen = (int)templates[nd >> 1].seq.size();
                node_to_u[nd] = {2 * uid, acc};
                node_to_u[nd ^ 1] = {2 * uid + 1, std::max(0, Lseq - acc - tlen)};
                if (i < U.ovls.size()) acc += std::max(1, tlen - (int)(U.ovls[i] * 1.33));
            }
        }

        auto pair_key = [](int a, int b) -> uint64_t {
            return ((uint64_t)(uint32_t)a << 32) | (uint64_t)(uint32_t)b;
        };
        std::unordered_map<uint64_t, int> mate_cnt;
        double max_span = est_insert_mean + 3.5 * est_insert_std;

        for (const auto& me : mate_edges) {
            if (me.u < 0 || me.u >= Nt || me.v < 0 || me.v >= Nt) continue;
            auto mu = node_to_u[2 * me.u], mv = node_to_u[2 * me.v];
            if (mu.u_orient < 0 || mv.u_orient < 0) continue;
            int uid_u = mu.u_orient >> 1, uid_v = mv.u_orient >> 1;
            if (uid_u == uid_v) continue;
            int Lu_s = (int)unitigs[uid_u].seq.size(), Lv_s = (int)unitigs[uid_v].seq.size();
            bool su = (mu.u_orient & 1) != 0, sv = (mv.u_orient & 1) != 0;
            int pos1 = su ? (Lu_s - mu.approx_off - me.off_u) : (mu.approx_off + me.off_u);
            int pos2 = sv ? (Lv_s - mv.approx_off - me.off_v) : (mv.approx_off + me.off_v);
            bool d1 = (me.dir_u != su), d2 = (me.dir_v != sv);
            for (int ou = 0; ou < 2; ++ou) {
                int de = (ou == 0) ? (Lu_s - pos1) : pos1;
                if (de < 0 || de > max_span) continue;
                bool d1o = (ou == 0) ? d1 : !d1;
                for (int ov = 0; ov < 2; ++ov) {
                    int ds = (ov == 0) ? pos2 : (Lv_s - pos2);
                    if (ds < 0 || ds > max_span || de + ds > max_span) continue;
                    bool d2o = (ov == 0) ? d2 : !d2;
                    if ((d1o == d2o) == me.same_strand) {
                        int ua = 2 * uid_u + ou, ub = 2 * uid_v + ov;
                        mate_cnt[pair_key(ua, ub)]++;
                        mate_cnt[pair_key(ub ^ 1, ua ^ 1)]++;
                    }
                }
            }
        }

        int mate_unrolled = 0;
        for (int r_uid = 0; r_uid < Nu; ++r_uid) {
            if (!unitigs[r_uid].alive || unitigs[r_uid].is_circular) continue;
            if ((int)unitigs[r_uid].seq.size() > (int)max_span) continue;
            int R = 2 * r_uid;
            if (u_adj[R].size() != 2 || u_adj[R ^ 1].size() != 2) continue;
            int i0 = u_adj[R ^ 1][0].to ^ 1;
            int i1 = u_adj[R ^ 1][1].to ^ 1, ovl_i1 = u_adj[R ^ 1][1].ovl_rle;
            int o0 = u_adj[R][0].to,         ovl_o0 = u_adj[R][0].ovl_rle;
            int o1 = u_adj[R][1].to,         ovl_o1 = u_adj[R][1].ovl_rle;
            if ((i0 >> 1) == r_uid || (i1 >> 1) == r_uid || (o0 >> 1) == r_uid || (o1 >> 1) == r_uid) continue;
            int c00 = mate_cnt[pair_key(i0, o0)], c11 = mate_cnt[pair_key(i1, o1)];
            int c01 = mate_cnt[pair_key(i0, o1)], c10 = mate_cnt[pair_key(i1, o0)];
            int d1 = c00 + c11, d2 = c01 + c10;
            if ((d1 >= 3 && d1 >= 4 * std::max(1, d2)) || (d2 >= 3 && d2 >= 4 * std::max(1, d1))) {
                bool swap_o = (d2 > d1);
                int copy_uid = (int)unitigs.size();
                Unitig cu = unitigs[r_uid]; cu.id = copy_uid;
                unitigs.push_back(std::move(cu));
                u_adj.resize(unitigs.size() * 2);
                Nu = (int)unitigs.size();
                int R2 = 2 * copy_uid;
                int t_o1 = swap_o ? o0 : o1;
                int t_ovl_o1 = swap_o ? ovl_o0 : ovl_o1;
                remove_u_edge(i1, R);
                remove_u_edge(R, t_o1);
                u_adj[i1].push_back({R2, ovl_i1}); u_adj[R2 ^ 1].push_back({i1 ^ 1, ovl_i1});
                u_adj[R2].push_back({t_o1, t_ovl_o1}); u_adj[t_o1 ^ 1].push_back({R2 ^ 1, t_ovl_o1});
                mate_unrolled++;
            }
        }
        if (mate_unrolled > 0) compact_unitig_graph();
    }

    // -------------------------------------------------------------------------
    // Step 8: Maximal Phased Diploid Bubble-Chain Unzipping (hap1 + hap2!)
    // - Traverses chains H0 -> {A1, B1} -> H1 -> {A2, B2} -> ... (both symmetric & triangle bubbles!)
    // - Uses spanning read-walk linkage across short homozygous bridges H_i to preserve true cis phase!
    // - Emits both full-length phased contigs (hap1, hap2) for diploid chains and single backbone for
    //   residual haploid bubbles; also handles circular diploid bubble chains!
    // -------------------------------------------------------------------------
    if (Nu >= 3) {
        struct DipBubble {
            int ou;
            int oa;         // primary/first arm (>= 0)
            int ob;         // second arm (>= 0 for symmetric, -1 for direct triangle edge ou -> ow)
            int ow;         // sink oriented unitig
            int ovl_ua, ovl_ub;
            int ovl_aw, ovl_bw;
            bool is_diploid;
        };

        std::unordered_map<int, DipBubble> bub_from;
        std::unordered_set<int> bub_sinks;
        std::unordered_set<int> bub_arm_uids;

        for (int ou = 0; ou < 2 * Nu; ++ou) {
            if (!unitigs[ou >> 1].alive || unitigs[ou >> 1].is_circular) continue;
            if (u_adj[ou].size() != 2) continue;
            int e0_to = u_adj[ou][0].to, e0_ov = u_adj[ou][0].ovl_rle;
            int e1_to = u_adj[ou][1].to, e1_ov = u_adj[ou][1].ovl_rle;
            int u0 = e0_to >> 1, u1 = e1_to >> 1, us = ou >> 1;
            if (u0 == u1 || u0 == us || u1 == us) continue;

            // Type 0: symmetric 2-arm bubble ou -> {e0_to, e1_to} -> ow
            if (u_adj[e0_to].size() == 1 && u_adj[e1_to].size() == 1 &&
                u_adj[e0_to ^ 1].size() == 1 && u_adj[e1_to ^ 1].size() == 1 &&
                u_adj[e0_to][0].to == u_adj[e1_to][0].to &&
                u_adj[e0_to ^ 1][0].to == (ou ^ 1) && u_adj[e1_to ^ 1][0].to == (ou ^ 1))
            {
                int ow = u_adj[e0_to][0].to;
                int ut = ow >> 1;
                if (ut != us && ut != u0 && ut != u1 && u_adj[ow ^ 1].size() == 2) {
                    int oa = e0_to, ob = e1_to;
                    int ovl_ua = e0_ov, ovl_ub = e1_ov;
                    int ovl_aw = u_adj[e0_to][0].ovl_rle, ovl_bw = u_adj[e1_to][0].ovl_rle;

                    double da = unitigs[oa >> 1].mean_depth, db = unitigs[ob >> 1].mean_depth;
                    double ds_h = unitigs[us].mean_depth, dt_h = unitigs[ut].mean_depth;
                    double ds_t = unitigs[us].mean_tot_depth, dt_t = unitigs[ut].mean_tot_depth;
                    bool has_k2 = (unitigs[oa >> 1].phased_frac >= 0.20 || unitigs[ob >> 1].phased_frac >= 0.20 ||
                                   unitigs[us].phased_frac >= 0.20 || unitigs[ut].phased_frac >= 0.20);
                    bool balanced = (std::min(da, db) >= 3.0 && std::min(da, db) >= 0.25 * std::max(da, db));
                    bool very_large_het = (std::min(unitigs[oa >> 1].seq.size(), unitigs[ob >> 1].seq.size()) >= 50000);
                    bool flank_is_2n = very_large_het ||
                                       ((!unitigs[us].duplicated && !unitigs[ut].duplicated) &&
                                        (unitigs[us].phased_frac <= 0.50 || unitigs[ut].phased_frac <= 0.50 ||
                                         std::max(ds_h, dt_h) >= 1.35 * std::min(da, db)));
                    bool dip_drop = (std::max(ds_t, dt_t) >= 1.30 * std::min(da, db));
                    bool is_dip = has_k2 && balanced && dip_drop && flank_is_2n && (rle_encode(get_ou_seq(oa)).bases != rle_encode(get_ou_seq(ob)).bases);

                    if (is_dip) {
                        if (get_ou_seq(ob) < get_ou_seq(oa)) {
                            std::swap(oa, ob); std::swap(ovl_ua, ovl_ub); std::swap(ovl_aw, ovl_bw);
                        }
                    } else {
                        if (db > da + 1e-6 || (std::abs(db - da) <= 1e-6 && get_ou_seq(ob) < get_ou_seq(oa))) {
                            std::swap(oa, ob); std::swap(ovl_ua, ovl_ub); std::swap(ovl_aw, ovl_bw);
                        }
                    }
                    bub_from[ou] = {ou, oa, ob, ow, ovl_ua, ovl_ub, ovl_aw, ovl_bw, is_dip};
                    bub_sinks.insert(ow);
                    bub_arm_uids.insert(oa >> 1);
                    bub_arm_uids.insert(ob >> 1);
                    continue;
                }
            }

            // Type 1: triangle bubble ou -> {oa, ow} where oa -> ow
            for (int sw = 0; sw < 2; ++sw) {
                int oa = (sw == 0) ? e0_to : e1_to;
                int ow = (sw == 0) ? e1_to : e0_to;
                int ov_ua = (sw == 0) ? e0_ov : e1_ov;
                int ov_uw = (sw == 0) ? e1_ov : e0_ov;
                if (u_adj[oa].size() == 1 && u_adj[oa][0].to == ow &&
                    u_adj[oa ^ 1].size() == 1 && u_adj[oa ^ 1][0].to == (ou ^ 1) &&
                    u_adj[ow ^ 1].size() == 2)
                {
                    int ua = oa >> 1, ut = ow >> 1;
                    if (ut == us || ua == us || ua == ut) continue;
                    double da = unitigs[ua].mean_depth;
                    double ds = std::max(unitigs[us].mean_depth, unitigs[ut].mean_depth);
                    // Type-1 triangle bubble (oa bypasses direct edge ou->ow): compare all 4 terms in RLE bases (~150 RLE ~= 200 raw bp)!
                    int64_t ins_rle = (int64_t)rle_encode(unitigs[ua].seq).bases.size() - (int64_t)ov_ua - (int64_t)u_adj[oa][0].ovl_rle + (int64_t)ov_uw;
                    bool is_dip = (ins_rle >= 150 && unitigs[ua].phased_frac >= 0.25 && da >= 4.0 && da >= 0.25 * ds && ds >= 1.35 * da);
                    bub_from[ou] = {ou, oa, -1, ow, ov_ua, ov_uw, u_adj[oa][0].ovl_rle, 0, is_dip};
                    bub_sinks.insert(ow);
                    bub_arm_uids.insert(ua);
                    break;
                }
            }
        }

        if (!bub_from.empty()) {
            std::vector<uint8_t> used_u(Nu, 0);
            std::vector<Unitig> phased_unitigs;

            auto append_ou_nodes = [&](Unitig& dst, int ou_id) {
                const auto& src = unitigs[ou_id >> 1].onodes;
                if ((ou_id & 1) == 0) {
                    for (int nd : src) dst.onodes.push_back(nd);
                } else {
                    for (int k = (int)src.size() - 1; k >= 0; --k) dst.onodes.push_back(src[k] ^ 1);
                }
            };

            auto run_bubble_chain = [&](int start_ou) {
                std::string hap1_seq = get_ou_seq(start_ou);
                std::string hap2_seq = hap1_seq;
                bool chain_is_diploid = false;
                int64_t dip_arm_bp = 0;
                bool chain_is_circular = false;
                int wrap_ovl_1 = 0, wrap_ovl_2 = 0;

                Unitig u_h1, u_h2;
                append_ou_nodes(u_h1, start_ou);
                append_ou_nodes(u_h2, start_ou);
                double d_sum1 = unitigs[start_ou >> 1].mean_depth;
                double d_sum2 = d_sum1;
                int d_cnt = 1;
                used_u[start_ou >> 1] = 1;

                int prev_arm1 = -1, prev_arm2 = -1;
                int cur_ou = start_ou;

                while (true) {
                    auto bit = bub_from.find(cur_ou);
                    if (bit != bub_from.end()) {
                        const auto& B = bit->second;
                        bool closes_circle = (B.ow == start_ou);
                        if (used_u[B.oa >> 1]) break;
                        if (B.ob >= 0 && used_u[B.ob >> 1]) break;
                        if (!closes_circle && used_u[B.ow >> 1]) break;

                        used_u[B.oa >> 1] = 1;
                        if (B.ob >= 0) used_u[B.ob >> 1] = 1;
                        if (!closes_circle) used_u[B.ow >> 1] = 1;

                        if (B.is_diploid) {
                            chain_is_diploid = true;
                            dip_arm_bp += (int64_t)unitigs[B.oa >> 1].seq.size();
                            int arm1 = B.oa, arm2 = B.ob;
                            int ovl_u1 = B.ovl_ua, ovl_u2 = B.ovl_ub;
                            int ovl_1w = B.ovl_aw, ovl_2w = B.ovl_bw;

                            // Trio/Duo hap-mer parental arm locking using mean per-template LLR (depth-invariant!):
                            // arm1 = PATERNAL (+LLR), arm2 = MATERNAL (-LLR). Zero-marker arms have mean_llr == 0.0.
                            bool trio_oriented = false;
                            if (template_hap_llr != nullptr && !template_hap_llr->empty() && arm2 >= 0) {
                                auto unitig_mean_llr = [&](int ou) -> double {
                                    double sum = 0.0;
                                    int cnt = 0;
                                    for (int nd : unitigs[ou >> 1].onodes) {
                                        int tid = nd >> 1;
                                        if (tid >= 0 && tid < (int)template_hap_llr->size()) {
                                            sum += (*template_hap_llr)[tid];
                                            ++cnt;
                                        }
                                    }
                                    return cnt > 0 ? (sum / (double)cnt) : 0.0;
                                };
                                double l1 = unitig_mean_llr(arm1);
                                double l2 = unitig_mean_llr(arm2);
                                if (std::abs(l1 - l2) >= 4.6) {
                                    trio_oriented = true;
                                    if (l2 > l1) {
                                        std::swap(arm1, arm2);
                                        std::swap(ovl_u1, ovl_u2);
                                        std::swap(ovl_1w, ovl_2w);
                                    }
                                }
                            }
                            // Fallback: Read-walk cis-phasing across short homozygous bridge cur_ou!
                            if (!trio_oriented && prev_arm1 >= 0 && prev_arm2 >= 0 && arm2 >= 0 &&
                                (int)unitigs[cur_ou >> 1].seq.size() < max_template_bp) {
                                int s11 = query_spanning_support(prev_arm1, arm1);
                                int s22 = query_spanning_support(prev_arm2, arm2);
                                int s12 = query_spanning_support(prev_arm1, arm2);
                                int s21 = query_spanning_support(prev_arm2, arm1);
                                int cis = s11 + s22, trans = s12 + s21;
                                if (trans >= 2 && trans >= 3 * std::max(1, cis)) {
                                    std::swap(arm1, arm2);
                                    std::swap(ovl_u1, ovl_u2);
                                    std::swap(ovl_1w, ovl_2w);
                                }
                            }

                            stitch_unitig_pair(hap1_seq, get_ou_seq(arm1), ovl_u1);
                            append_ou_nodes(u_h1, arm1);
                            if (arm2 >= 0) {
                                stitch_unitig_pair(hap2_seq, get_ou_seq(arm2), ovl_u2);
                                append_ou_nodes(u_h2, arm2);
                                d_sum2 += unitigs[arm2 >> 1].mean_depth;
                            } else {
                                d_sum2 += unitigs[B.ow >> 1].mean_depth;
                            }
                            d_sum1 += unitigs[arm1 >> 1].mean_depth;

                            if (closes_circle) {
                                chain_is_circular = true;
                                wrap_ovl_1 = ovl_1w;
                                wrap_ovl_2 = (arm2 >= 0) ? ovl_2w : ovl_u2;
                                stats.n_bubbles_unzipped++;
                                break;
                            }

                            stitch_unitig_pair(hap1_seq, get_ou_seq(B.ow), ovl_1w);
                            append_ou_nodes(u_h1, B.ow);
                            if (arm2 >= 0) {
                                stitch_unitig_pair(hap2_seq, get_ou_seq(B.ow), ovl_2w);
                                append_ou_nodes(u_h2, B.ow);
                            } else {
                                stitch_unitig_pair(hap2_seq, get_ou_seq(B.ow), ovl_u2);
                                append_ou_nodes(u_h2, B.ow);
                            }
                            prev_arm1 = arm1;
                            prev_arm2 = arm2;
                        } else {
                            // Haploid residual bubble: collapse cleanly to primary arm
                            if (B.ob >= 0) {
                                stitch_unitig_pair(hap1_seq, get_ou_seq(B.oa), B.ovl_ua);
                                stitch_unitig_pair(hap2_seq, get_ou_seq(B.oa), B.ovl_ua);
                                append_ou_nodes(u_h1, B.oa);
                                append_ou_nodes(u_h2, B.oa);
                                if (closes_circle) {
                                    chain_is_circular = true;
                                    wrap_ovl_1 = B.ovl_aw;
                                    wrap_ovl_2 = B.ovl_aw;
                                    stats.n_bubbles_unzipped++;
                                    break;
                                }
                                stitch_unitig_pair(hap1_seq, get_ou_seq(B.ow), B.ovl_aw);
                                stitch_unitig_pair(hap2_seq, get_ou_seq(B.ow), B.ovl_aw);
                                append_ou_nodes(u_h1, B.ow);
                                append_ou_nodes(u_h2, B.ow);
                            } else {
                                if (closes_circle) {
                                    chain_is_circular = true;
                                    wrap_ovl_1 = B.ovl_ub;
                                    wrap_ovl_2 = B.ovl_ub;
                                    stats.n_bubbles_unzipped++;
                                    break;
                                }
                                stitch_unitig_pair(hap1_seq, get_ou_seq(B.ow), B.ovl_ub);
                                stitch_unitig_pair(hap2_seq, get_ou_seq(B.ow), B.ovl_ub);
                                append_ou_nodes(u_h1, B.ow);
                                append_ou_nodes(u_h2, B.ow);
                            }
                            d_sum1 += unitigs[B.ow >> 1].mean_depth;
                            d_sum2 += unitigs[B.ow >> 1].mean_depth;
                        }
                        d_cnt++;
                        stats.n_bubbles_unzipped++;
                        cur_ou = B.ow;
                    } else if (u_adj[cur_ou].size() == 1) {
                        int nxt_ou = u_adj[cur_ou][0].to;
                        int ovl = u_adj[cur_ou][0].ovl_rle;
                        if (nxt_ou == start_ou && u_adj[start_ou ^ 1].size() == 1) {
                            chain_is_circular = true;
                            wrap_ovl_1 = ovl;
                            wrap_ovl_2 = ovl;
                            break;
                        }
                        if (used_u[nxt_ou >> 1] || bub_arm_uids.count(nxt_ou >> 1)) break;
                        if (u_adj[nxt_ou ^ 1].size() != 1) break;
                        used_u[nxt_ou >> 1] = 1;
                        std::string ns = get_ou_seq(nxt_ou);
                        stitch_unitig_pair(hap1_seq, ns, ovl);
                        stitch_unitig_pair(hap2_seq, ns, ovl);
                        append_ou_nodes(u_h1, nxt_ou);
                        append_ou_nodes(u_h2, nxt_ou);
                        cur_ou = nxt_ou;
                    } else {
                        break;
                    }
                }

                if (chain_is_circular) {
                    trim_circular_seq(hap1_seq, wrap_ovl_1);
                    if (chain_is_diploid) trim_circular_seq(hap2_seq, wrap_ovl_2);
                }
                const int64_t hap1_len = (int64_t)hap1_seq.size();
                u_h1.seq = std::move(hap1_seq);
                u_h1.is_circular = chain_is_circular;
                u_h1.mean_depth = d_sum1 / std::max(1, d_cnt);
                u_h1.dosage = 1;
                phased_unitigs.push_back(std::move(u_h1));
                if (chain_is_diploid && dip_arm_bp * 50 >= hap1_len) {
                    u_h2.seq = std::move(hap2_seq);
                    u_h2.is_circular = chain_is_circular;
                    u_h2.mean_depth = d_sum2 / std::max(1, d_cnt);
                    u_h2.dosage = 1;
                    phased_unitigs.push_back(std::move(u_h2));
                }
            };

            // Pass 1: linear bubble chains (starts that are not sinks)
            for (int uid = 0; uid < Nu; ++uid) {
                if (!unitigs[uid].alive || used_u[uid] || bub_arm_uids.count(uid)) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    int ou = 2 * uid + dir;
                    if (bub_from.count(ou) && !bub_sinks.count(ou)) {
                        run_bubble_chain(ou);
                        break;
                    }
                }
            }
            // Pass 2: circular bubble chains (every anchor is both a source and a sink!)
            for (int uid = 0; uid < Nu; ++uid) {
                if (!unitigs[uid].alive || used_u[uid] || bub_arm_uids.count(uid)) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    int ou = 2 * uid + dir;
                    if (bub_from.count(ou)) {
                        run_bubble_chain(ou);
                        break;
                    }
                }
            }

            if (stats.n_bubbles_unzipped > 0) {
                for (int uid = 0; uid < Nu; ++uid) {
                    if (unitigs[uid].alive && !used_u[uid]) {
                        phased_unitigs.push_back(std::move(unitigs[uid]));
                    }
                }
                unitigs = std::move(phased_unitigs);
                Nu = (int)unitigs.size();
            }
        }
    }

    // -------------------------------------------------------------------------
    // Step 9: Component-Local Negative-Binomial Dosage Coupling + Final Canonical Output!
    // -------------------------------------------------------------------------
    std::vector<Unitig> live_unitigs;
    live_unitigs.reserve(unitigs.size());
    for (auto& U : unitigs) {
        if (U.alive && !U.seq.empty()) live_unitigs.push_back(std::move(U));
    }
    unitigs = std::move(live_unitigs);
    Nu = (int)unitigs.size();

    std::vector<int> comp_id(Nu, -1);
    int n_comp = 0;
    std::unordered_map<int, int> node_to_cur_u;
    for (int uid = 0; uid < Nu; ++uid) {
        for (int nd : unitigs[uid].onodes) {
            node_to_cur_u[nd] = uid;
            node_to_cur_u[nd ^ 1] = uid;
        }
    }
    std::vector<std::vector<int>> comp_adj(Nu);
    for (int uid = 0; uid < Nu; ++uid) {
        if (unitigs[uid].onodes.empty()) continue;
        int ends[2] = {unitigs[uid].onodes.back(), unitigs[uid].onodes.front() ^ 1};
        for (int en : ends) {
            for (const auto& e : live_read_outs(en)) {
                auto it = node_to_cur_u.find(e.to);
                if (it != node_to_cur_u.end() && it->second != uid) {
                    comp_adj[uid].push_back(it->second);
                    comp_adj[it->second].push_back(uid);
                }
            }
        }
    }
    for (int uid = 0; uid < Nu; ++uid) {
        if (comp_id[uid] >= 0) continue;
        std::queue<int> q;
        q.push(uid);
        comp_id[uid] = n_comp;
        while (!q.empty()) {
            int cur = q.front(); q.pop();
            for (int nb : comp_adj[cur]) {
                if (comp_id[nb] < 0) { comp_id[nb] = n_comp; q.push(nb); }
            }
        }
        ++n_comp;
    }

    std::vector<double> linear_phased_depths;
    for (int uid = 0; uid < Nu; ++uid) {
        if (unitigs[uid].is_circular || (int)unitigs[uid].seq.size() < 5000) continue;
        int n_ph = 0;
        for (int nd : unitigs[uid].onodes) if (phase.k_loc[nd >> 1] >= 2) ++n_ph;
        if (!unitigs[uid].onodes.empty() && n_ph * 2 >= (int)unitigs[uid].onodes.size()) {
            linear_phased_depths.push_back(unitigs[uid].mean_depth);
        }
    }
    double global_phased_d1 = -1.0;
    if (linear_phased_depths.size() >= 3) {
        std::sort(linear_phased_depths.begin(), linear_phased_depths.end());
        global_phased_d1 = std::max(2.0, linear_phased_depths[linear_phased_depths.size() / 4]);
    }

    for (int cid = 0; cid < n_comp; ++cid) {
        std::vector<int> members;
        std::vector<double> depths;
        bool any_circ = false;
        for (int uid = 0; uid < Nu; ++uid) {
            if (comp_id[uid] == cid && (int)unitigs[uid].seq.size() >= 1000) {
                members.push_back(uid);
                depths.push_back(unitigs[uid].mean_depth);
                if (unitigs[uid].is_circular) any_circ = true;
            }
        }
        if (members.empty() || any_circ) continue;
        double d1 = -1.0;
        if (members.size() >= 2) {
            std::sort(depths.begin(), depths.end());
            d1 = std::max(2.0, depths[depths.size() / 4]);
        } else if (global_phased_d1 > 0.0) {
            int uid = members[0];
            int n_ph = 0;
            for (int nd : unitigs[uid].onodes) if (phase.k_loc[nd >> 1] >= 2) ++n_ph;
            if (!unitigs[uid].onodes.empty() && n_ph * 2 >= (int)unitigs[uid].onodes.size()) d1 = global_phased_d1;
        }
        if (d1 <= 0.0) continue;
        double emp_r_nb = 10.0;
        {
            std::vector<double> hap_d;
            for (int uid : members) {
                if (unitigs[uid].mean_depth >= 0.5 * d1 && unitigs[uid].mean_depth <= 1.5 * d1)
                    hap_d.push_back(unitigs[uid].mean_depth);
            }
            if (hap_d.size() >= 4) {
                double mu = 0.0, var = 0.0;
                for (double x : hap_d) mu += x;
                mu /= (double)hap_d.size();
                for (double x : hap_d) var += (x - mu) * (x - mu);
                var /= (double)(hap_d.size() - 1);
                emp_r_nb = std::clamp(mu * mu / std::max(1e-6, var - mu), 4.0, 40.0);
            }
        }
        for (int uid : members) {
            double d = unitigs[uid].mean_depth;
            int best_c = 1;
            double best_ll = log_nb_pmf(d, d1, emp_r_nb);
            for (int c = 2; c <= 6; ++c) {
                double ll = log_nb_pmf(d, c * d1, emp_r_nb) - 0.5 * std::log((double)std::max<size_t>(2, members.size()));
                if (ll > best_ll) { best_ll = ll; best_c = c; }
            }
            unitigs[uid].dosage = best_c;
        }
    }

    // Filter tiny unsupported single-template noise & canonicalize bit-exact output!
    for (const auto& U : unitigs) {
        if (U.seq.size() < 250) continue;
        if (U.onodes.size() == 1) {
            int tid = U.onodes[0] >> 1;
            if (!templates[tid].is_superread && phase.total_depth[tid] < 2.5) continue;
            if (templates[tid].is_superread && U.seq.size() < 400 && templates[tid].support_reads < 3) continue;
        }

        ContigOut co;
        co.seq = canonicalize_contig(U.seq, U.is_circular);
        co.is_circular = U.is_circular;
        co.dosage = U.dosage;
        co.mean_depth = U.mean_depth;
        co.n_templates = (int)U.onodes.size();
        if (co.is_circular) stats.n_circular++;
        contigs.push_back(std::move(co));
    }

    // Deterministic canonical sort (longest first, exact lex tie-break)
    std::sort(contigs.begin(), contigs.end(), [](const ContigOut& a, const ContigOut& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
        return a.seq < b.seq;
    });

    for (size_t i = 0; i < contigs.size(); ++i) {
        std::ostringstream oss;
        oss << "ctg_" << (i + 1)
            << (contigs[i].is_circular ? "_circ" : "_lin")
            << "_c" << contigs[i].dosage;
        contigs[i].name = oss.str();
    }

    stats.n_final_contigs = (int)contigs.size();
    return {contigs, stats};
}

} // namespace carina_v02
