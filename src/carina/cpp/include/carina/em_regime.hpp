#pragma once
#include "common.hpp"
#include <cmath>
#include <cstdint>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace carina {

struct RegimeParams {
    int id = 0;
    int count = 0;
    double pi = 1.0;
    double mean_log_len = 3.0;
    double std_log_len = 0.1;
    double mean_len = 1000.0;
    double mean_q = 20.0;       // sequence-derived Phred equivalent (-10*log10(eps_base)); ZERO FASTQ Q reads!
    double std_q = 1.0;
    double mean_fsolid = 0.90;  // regime mean debiased solid 21-mer fraction
    double std_fsolid = 0.05;   // regime std of debiased solid 21-mer fraction
    double eps_base = 0.01;     // derived from debiased solid 21-mer survival: 1 - f_solid^(1/21)
    double eps_rle = 0.005;     // RLE base error prior (refined empirically from overlaps in Stage B)
    double hp_sigma = 0.2;      // run-length error std
    double phi_bb = 0.01;       // Beta-Binomial overdispersion
    double eps_chim = 0.005;    // empirical chimera rate
    bool is_short = false;      // determined by geometric randstrobe span (605 bp)
};

struct RegimeMixture {
    int M = 1;
    std::vector<RegimeParams> regimes;
    double bic = 0.0;
};

namespace em_detail {

static constexpr uint32_t FMH_TABLE_BITS = 28;
static constexpr uint64_t FMH_TABLE_MASK = (1ULL << FMH_TABLE_BITS) - 1ULL;
static constexpr int FMH_KF = 21;
static constexpr uint64_t FMH_K_MASK = (1ULL << (2 * FMH_KF)) - 1ULL;

static inline uint64_t fmh_mix64a(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static inline uint64_t fmh_mix64b(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static inline uint32_t choose_fmh_shift(uint64_t tot_bp) {
    uint32_t shift = 3; // 1/8 minimum thinning (~16 probes per 150 bp Illumina read)
    // Adaptive power-of-2 thinning scaled to corpus bases; residual background collisions are debiased exactly via seen1a/b.
    while (((tot_bp / 4ULL) >> shift) > (1ULL << 26) && shift < 16) ++shift;
    return shift;
}

static inline void accumulate_seen_seq(
    const std::string& sq, uint32_t fmh_shift, uint64_t fmh_mask,
    std::vector<uint64_t>& seen1a, std::vector<uint64_t>& seen2a,
    std::vector<uint64_t>& seen1b, std::vector<uint64_t>& seen2b
) {
    const size_t L = sq.size();
    if (L < (size_t)FMH_KF) return;
    uint64_t kf = 0, kr = 0;
    int valid = 0;
    for (size_t p = 0; p < L; ++p) {
        uint64_t b = (uint64_t)base2code(sq[p]);
        kf = ((kf << 2) | b) & FMH_K_MASK;
        kr = (kr >> 2) | ((3ULL - b) << (2 * (FMH_KF - 1)));
        if (++valid >= FMH_KF) {
            uint64_t ck = (kf < kr) ? kf : kr;
            uint64_t ha = fmh_mix64a(ck);
            if ((ha & fmh_mask) == 0ULL) {
                uint64_t sa = (ha >> fmh_shift) & FMH_TABLE_MASK;
                size_t wa = (size_t)(sa >> 6);
                uint64_t ba = 1ULL << (sa & 63ULL);
                if (!(__atomic_load_n(&seen2a[wa], __ATOMIC_RELAXED) & ba)) {
                    uint64_t prev1 = __atomic_fetch_or(&seen1a[wa], ba, __ATOMIC_RELAXED);
                    if (prev1 & ba) __atomic_fetch_or(&seen2a[wa], ba, __ATOMIC_RELAXED);
                }
                uint64_t sb = fmh_mix64b(ck) & FMH_TABLE_MASK;
                size_t wb = (size_t)(sb >> 6);
                uint64_t bb = 1ULL << (sb & 63ULL);
                if (!(__atomic_load_n(&seen2b[wb], __ATOMIC_RELAXED) & bb)) {
                    uint64_t prev1 = __atomic_fetch_or(&seen1b[wb], bb, __ATOMIC_RELAXED);
                    if (prev1 & bb) __atomic_fetch_or(&seen2b[wb], bb, __ATOMIC_RELAXED);
                }
            }
        }
    }
}

static inline double compute_seen1_bg_rate(
    const std::vector<uint64_t>& seen2a, const std::vector<uint64_t>& seen2b
) {
    uint64_t pop_a = 0, pop_b = 0;
    const size_t nw = seen2a.size();
    for (size_t w = 0; w < nw; ++w) {
        pop_a += (uint64_t)__builtin_popcountll(seen2a[w]);
        pop_b += (uint64_t)__builtin_popcountll(seen2b[w]);
    }
    const double denom = (double)(1ULL << FMH_TABLE_BITS);
    double pa = (double)pop_a / denom;
    double pb = (double)pop_b / denom;
    return std::clamp(pa * pb, 0.0, 0.95);
}

static inline std::pair<int, int> score_solid_seq(
    const std::string& sq, uint32_t fmh_shift, uint64_t fmh_mask,
    const std::vector<uint64_t>& seen2a, const std::vector<uint64_t>& seen2b
) {
    const size_t L = sq.size();
    if (L < (size_t)FMH_KF) return {0, 0};
    int n_samp = 0, n_sol = 0;
    uint64_t kf = 0, kr = 0;
    int valid = 0;
    for (size_t p = 0; p < L; ++p) {
        uint64_t b = (uint64_t)base2code(sq[p]);
        kf = ((kf << 2) | b) & FMH_K_MASK;
        kr = (kr >> 2) | ((3ULL - b) << (2 * (FMH_KF - 1)));
        if (++valid >= FMH_KF) {
            uint64_t ck = (kf < kr) ? kf : kr;
            uint64_t ha = fmh_mix64a(ck);
            if ((ha & fmh_mask) == 0ULL) {
                ++n_samp;
                uint64_t sa = (ha >> fmh_shift) & FMH_TABLE_MASK;
                if (seen2a[(size_t)(sa >> 6)] & (1ULL << (sa & 63ULL))) {
                    uint64_t sb = fmh_mix64b(ck) & FMH_TABLE_MASK;
                    if (seen2b[(size_t)(sb >> 6)] & (1ULL << (sb & 63ULL))) ++n_sol;
                }
            }
        }
    }
    return {n_samp, n_sol};
}

static inline double debias_fsolid(int n_samp, int n_sol, double f_bg) {
    if (n_samp <= 0) return -1.0;
    double f_obs = (double)n_sol / (double)n_samp;
    return std::clamp((f_obs - f_bg) / std::max(0.05, 1.0 - f_bg), 0.0, 1.0);
}

// Reusable 2D missing-data-marginalized diagonal GMM+BIC on (x0 = log10(L), x1 = debiased f_solid).
static inline RegimeMixture fit_2d_gmm_bic_from_features(
    const std::vector<size_t>& lens,
    const std::vector<double>& x0,
    const std::vector<double>& x1,
    const std::vector<uint8_t>& has_x1,
    std::vector<int>& out_regime,
    const std::vector<double>* ext_w = nullptr,
    int n_threads = 0
) {
    int nt_fit = (n_threads > 0) ? n_threads : 1;
#ifdef _OPENMP
    if (n_threads <= 0) nt_fit = std::max(1, omp_get_max_threads());
#endif
    (void)nt_fit;
    RegimeMixture best;
    const int N = (int)lens.size();
    out_regime.assign(N, 0);
    if (N == 0) return best;

    std::vector<int> idx(N);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) {
        if (x0[a] != x0[b]) return x0[a] < x0[b];
        if (has_x1[a] != has_x1[b]) return has_x1[a] < has_x1[b];
        if (x1[a] != x1[b]) return x1[a] < x1[b];
        return a < b;
    });

    std::vector<double> ex0, ex1, ew;
    std::vector<uint8_t> eh1;
    const int MAX_EM_N = 32768;
    if (ext_w != nullptr && (int)ext_w->size() == N) {
        ex0.resize(N); ex1.resize(N); eh1.resize(N); ew.resize(N);
        for (int i = 0; i < N; ++i) {
            int j = idx[i];
            ex0[i] = x0[j]; ex1[i] = x1[j]; eh1[i] = has_x1[j]; ew[i] = (*ext_w)[j];
        }
    } else if (N <= MAX_EM_N) {
        ex0.resize(N); ex1.resize(N); eh1.resize(N); ew.assign(N, 1.0);
        for (int i = 0; i < N; ++i) {
            int j = idx[i];
            ex0[i] = x0[j]; ex1[i] = x1[j]; eh1[i] = has_x1[j];
        }
    } else {
        std::vector<int> sel;
        sel.reserve((size_t)MAX_EM_N + 4);
        const int HALF = MAX_EM_N / 2;
        sel.push_back(0);
        sel.push_back(N - 1);
        for (int s = 0; s < HALF; ++s) {
            sel.push_back((int)(((int64_t)s * (int64_t)N) / (int64_t)HALF));
        }
        std::vector<uint64_t> cbp(N + 1, 0ULL);
        for (int i = 0; i < N; ++i) cbp[i + 1] = cbp[i] + (uint64_t)std::max<size_t>(1, lens[idx[i]]);
        uint64_t tot_c = cbp[N];
        for (int s = 0; s < HALF; ++s) {
            uint64_t target = (uint64_t)(((unsigned __int128)s * (unsigned __int128)tot_c) / (unsigned __int128)HALF);
            auto it = std::upper_bound(cbp.begin() + 1, cbp.end(), target);
            int pos = std::clamp((int)(it - cbp.begin()) - 1, 0, N - 1);
            sel.push_back(pos);
        }
        std::sort(sel.begin(), sel.end());
        sel.erase(std::unique(sel.begin(), sel.end()), sel.end());
        const int Ns = (int)sel.size();
        ex0.resize(Ns); ex1.resize(Ns); eh1.resize(Ns); ew.resize(Ns);
        for (int s = 0; s < Ns; ++s) {
            double lo = (s == 0) ? 0.0 : 0.5 * (double)(sel[s - 1] + sel[s]);
            double hi = (s + 1 == Ns) ? (double)N : 0.5 * (double)(sel[s] + sel[s + 1]);
            ew[s] = std::max(1.0, hi - lo);
            int j = idx[sel[s]];
            ex0[s] = x0[j]; ex1[s] = x1[j]; eh1[s] = has_x1[j];
        }
    }
    const int Ne = (int)ex0.size();
    double W_tot = 0.0, W_x1 = 0.0;
    for (int i = 0; i < Ne; ++i) {
        W_tot += ew[i];
        if (eh1[i]) W_x1 += ew[i];
    }

    double m0 = 0.0, m1 = 0.0, s0 = 0.0, s1 = 0.0;
    for (int i = 0; i < Ne; ++i) {
        m0 += ew[i] * ex0[i];
        if (eh1[i]) m1 += ew[i] * ex1[i];
    }
    m0 /= W_tot;
    m1 = (W_x1 > 0.0) ? (m1 / W_x1) : 0.90;
    for (int i = 0; i < Ne; ++i) {
        s0 += ew[i] * (ex0[i] - m0) * (ex0[i] - m0);
        if (eh1[i]) s1 += ew[i] * (ex1[i] - m1) * (ex1[i] - m1);
    }
    s0 = std::sqrt(s0 / W_tot + 1e-6);
    s1 = (W_x1 > 0.0) ? std::sqrt(s1 / W_x1 + 1e-6) : 0.1;

    const double min_v0 = 0.01;
    const double min_v1 = 0.0025;
    double best_bic = 1e300;
    int best_M = 1;
    std::vector<double> b_mu0(1, m0), b_mu1(1, m1), b_v0(1, std::max(min_v0, s0 * s0)), b_v1(1, std::max(min_v1, s1 * s1)), b_pi(1, 1.0);
    int max_M = std::min(4, std::max(1, N / 20));

    for (int M = 1; M <= max_M; ++M) {
        std::vector<double> mu0(M), mu1(M), v0(M, 0.05), v1(M, 0.02), pi(M, 1.0 / M);
        std::vector<int> centers;
        int first_c = 0;
        for (int i = 0; i < Ne; ++i) { if (eh1[i]) { first_c = i; break; } }
        centers.push_back(first_c);
        for (int k = 1; k < M; ++k) {
            int far_i = first_c;
            double far_d = -1.0;
            for (int i = 0; i < Ne; ++i) {
                double dmin = 1e300;
                for (int c : centers) {
                    double d0 = (ex0[i] - ex0[c]) / std::max(0.05, s0);
                    double d1 = (eh1[i] && eh1[c]) ? ((ex1[i] - ex1[c]) / std::max(0.05, s1)) : 0.0;
                    double d = d0 * d0 + d1 * d1;
                    if (d < dmin) dmin = d;
                }
                if (dmin > far_d) { far_d = dmin; far_i = i; }
            }
            centers.push_back(far_i);
        }
        for (int k = 0; k < M; ++k) {
            mu0[k] = ex0[centers[k]];
            mu1[k] = eh1[centers[k]] ? ex1[centers[k]] : m1;
            v0[k] = std::max(0.02, 0.25 * s0 * s0);
            v1[k] = std::max(0.01, 0.25 * s1 * s1);
        }

        std::vector<std::array<double, 4>> resp(Ne);
        double prev_ll = -1e300, ll = -1e300;

        for (int iter = 0; iter < 50; ++iter) {
            ll = 0.0;
            for (int i = 0; i < Ne; ++i) {
                double max_lp = -1e300, lp[4];
                for (int k = 0; k < M; ++k) {
                    double d0 = ex0[i] - mu0[k];
                    double lp_k = std::log(std::max(1e-12, pi[k]))
                                  - 0.5 * (std::log(2.0 * M_PI * v0[k]) + d0 * d0 / v0[k]);
                    if (eh1[i]) {
                        double d1 = ex1[i] - mu1[k];
                        lp_k -= 0.5 * (std::log(2.0 * M_PI * v1[k]) + d1 * d1 / v1[k]);
                    }
                    lp[k] = lp_k;
                    if (lp_k > max_lp) max_lp = lp_k;
                }
                double sum_e = 0.0;
                for (int k = 0; k < M; ++k) {
                    resp[i][k] = std::exp(std::max(-60.0, lp[k] - max_lp));
                    sum_e += resp[i][k];
                }
                ll += ew[i] * (max_lp + std::log(sum_e));
                for (int k = 0; k < M; ++k) resp[i][k] /= sum_e;
            }
            if (std::abs(ll - prev_ll) < 1e-4 * std::max(1.0, W_tot)) break;
            prev_ll = ll;

            for (int k = 0; k < M; ++k) {
                double nk = 0.0, nk1 = 0.0, s_x0 = 0.0, s_x1 = 0.0;
                for (int i = 0; i < Ne; ++i) {
                    double wr = ew[i] * resp[i][k];
                    nk += wr;
                    s_x0 += wr * ex0[i];
                    if (eh1[i]) { nk1 += wr; s_x1 += wr * ex1[i]; }
                }
                if (nk < 1.0) { pi[k] = 1e-8; continue; }
                pi[k] = nk / W_tot;
                mu0[k] = s_x0 / nk;
                if (nk1 >= 1.0) mu1[k] = s_x1 / nk1;
                double sv0 = 0.0, sv1 = 0.0;
                for (int i = 0; i < Ne; ++i) {
                    double wr = ew[i] * resp[i][k];
                    double d0 = ex0[i] - mu0[k];
                    sv0 += wr * d0 * d0;
                    if (eh1[i]) {
                        double d1 = ex1[i] - mu1[k];
                        sv1 += wr * d1 * d1;
                    }
                }
                v0[k] = std::max(min_v0, sv0 / nk);
                if (nk1 >= 1.0) v1[k] = std::max(min_v1, sv1 / nk1);
            }
        }

        std::vector<double> hard_w(M, 0.0);
        for (int i = 0; i < Ne; ++i) {
            int bk = 0;
            for (int k = 1; k < M; ++k) if (resp[i][k] > resp[i][bk]) bk = k;
            hard_w[bk] += ew[i];
        }
        bool non_empty = true;
        for (int a = 0; a < M; ++a) {
            if ((pi[a] * W_tot < 10.0 || hard_w[a] < 10.0) && M > 1) non_empty = false;
        }
        if (!non_empty && M > 1) continue;

        int n_params = 5 * M - 1;
        double bic = -2.0 * ll + (double)n_params * std::log(W_tot);
        if (bic < best_bic) {
            best_bic = bic;
            best_M = M;
            b_mu0 = mu0; b_mu1 = mu1; b_v0 = v0; b_v1 = v1; b_pi = pi;
        }
    }

    std::vector<int> perm(best_M);
    std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(), [&](int a, int b) {
        if (b_mu0[a] != b_mu0[b]) return b_mu0[a] < b_mu0[b];
        if (b_mu1[a] != b_mu1[b]) return b_mu1[a] < b_mu1[b];
        if (b_v0[a] != b_v0[b]) return b_v0[a] < b_v0[b];
        return a < b;
    });

    best.M = best_M;
    best.bic = best_bic;
    best.regimes.resize(best_M);
    std::vector<double> o_mu0(best_M), o_mu1(best_M), o_v0(best_M), o_v1(best_M), o_pi(best_M);
    for (int k = 0; k < best_M; ++k) {
        int ok = perm[k];
        o_mu0[k] = b_mu0[ok]; o_mu1[k] = b_mu1[ok]; o_v0[k] = b_v0[ok]; o_v1[k] = b_v1[ok]; o_pi[k] = b_pi[ok];
        auto& rp = best.regimes[k];
        rp.id = k;
        rp.pi = o_pi[k];
        rp.mean_log_len = o_mu0[k];
        rp.std_log_len = std::sqrt(o_v0[k]);
        rp.mean_fsolid = o_mu1[k];
        rp.std_fsolid = std::sqrt(o_v1[k]);
        double f_sol = std::clamp(o_mu1[k], 0.02, 0.999);
        rp.eps_base = std::clamp(1.0 - std::pow(f_sol, 1.0 / (double)FMH_KF), 0.001, 0.20);
        rp.mean_q = -10.0 * std::log10(rp.eps_base);
        rp.std_q = std::max(0.5, 10.0 * std::sqrt(o_v1[k]));
        rp.count = 0;
        rp.mean_len = 0.0;
    }

    #pragma omp parallel for num_threads(nt_fit) schedule(static)
    for (int i = 0; i < N; ++i) {
        int bk = 0;
        double best_lp = -1e300;
        for (int k = 0; k < best_M; ++k) {
            double d0 = x0[i] - o_mu0[k];
            double lp = std::log(std::max(1e-12, o_pi[k]))
                        - 0.5 * (std::log(2.0 * M_PI * o_v0[k]) + d0 * d0 / o_v0[k]);
            if (has_x1[i]) {
                double d1 = x1[i] - o_mu1[k];
                lp -= 0.5 * (std::log(2.0 * M_PI * o_v1[k]) + d1 * d1 / o_v1[k]);
            }
            if (lp > best_lp) { best_lp = lp; bk = k; }
        }
        out_regime[i] = bk;
    }
    for (int i = 0; i < N; ++i) {
        int mk = out_regime[i];
        best.regimes[mk].count++;
        best.regimes[mk].mean_len += (double)lens[i];
    }
    for (int k = 0; k < best_M; ++k) {
        auto& rp = best.regimes[k];
        if (rp.count > 0) rp.mean_len /= rp.count;
        constexpr double STROBE_RAW_SPAN = 4.0 * (9.0 + 18.0 * 3.0) * (4.0 / 3.0);
        rp.is_short = (rp.mean_len < 1.8 * STROBE_RAW_SPAN);
        rp.eps_rle = std::clamp(0.45 * rp.eps_base, 0.0005, 0.08);
        rp.hp_sigma = std::clamp(0.15 + 6.0 * rp.eps_base, 0.15, 1.5);
        rp.phi_bb = std::clamp(0.005 + 0.5 * rp.eps_rle, 0.005, 0.05);
        rp.eps_chim = 0.005;
    }
    return best;
}

} // namespace em_detail

// Sequence-only 2D diagonal Gaussian Mixture Model + BIC on (log10(L_i), debiased f_solid_i).
static inline RegimeMixture fit_regime_mixture(std::vector<RawRead>& reads, int n_threads = 0) {
    int nt = (n_threads > 0) ? n_threads : 1;
#ifdef _OPENMP
    if (n_threads <= 0) nt = std::max(1, omp_get_max_threads());
#endif
    (void)nt;
    int N = (int)reads.size();
    if (N == 0) return RegimeMixture{};

    uint64_t tot_bp = 0;
    std::vector<size_t> lens(N);
    for (int i = 0; i < N; ++i) {
        lens[i] = reads[i].seq.size();
        tot_bp += (uint64_t)lens[i];
    }
    const uint32_t fmh_shift = em_detail::choose_fmh_shift(tot_bp);
    const uint64_t fmh_mask = (1ULL << fmh_shift) - 1ULL;

    const size_t nw = 1ULL << (em_detail::FMH_TABLE_BITS - 6);
    std::vector<uint64_t> seen1a(nw, 0ULL), seen2a(nw, 0ULL), seen1b(nw, 0ULL), seen2b(nw, 0ULL);
    #pragma omp parallel for num_threads(nt) schedule(dynamic, 256)
    for (int i = 0; i < N; ++i) {
        em_detail::accumulate_seen_seq(reads[i].seq, fmh_shift, fmh_mask, seen1a, seen2a, seen1b, seen2b);
    }
    // Exact false-solid collision probability for a singleton k-mer: P(slot_a in seen1a) * P(slot_b in seen1b)!
    const double f_bg = em_detail::compute_seen1_bg_rate(seen1a, seen1b);
    seen1a.clear(); seen1a.shrink_to_fit();
    seen1b.clear(); seen1b.shrink_to_fit();
    std::vector<double> x0(N), x1(N);
    std::vector<uint8_t> has_x1(N, 0);
    #pragma omp parallel for num_threads(nt) schedule(dynamic, 256)
    for (int i = 0; i < N; ++i) {
        x0[i] = std::log10(std::max(10.0, (double)lens[i]));
        auto [n_samp, n_sol] = em_detail::score_solid_seq(reads[i].seq, fmh_shift, fmh_mask, seen2a, seen2b);
        has_x1[i] = (n_samp > 0) ? 1 : 0;
        x1[i] = em_detail::debias_fsolid(n_samp, n_sol, f_bg);
    }
    seen2a.clear(); seen2a.shrink_to_fit();
    seen2b.clear(); seen2b.shrink_to_fit();

    std::vector<int> out_reg;
    RegimeMixture best = em_detail::fit_2d_gmm_bic_from_features(lens, x0, x1, has_x1, out_reg, nullptr, nt);
    for (int i = 0; i < N; ++i) reads[i].regime = out_reg[i];
    return best;
}

} // namespace carina
