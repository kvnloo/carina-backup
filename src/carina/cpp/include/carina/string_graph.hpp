#pragma once
#include "common.hpp"
#include "em_regime.hpp"
#include "rle_overlap.hpp"
#include "bethe_potts_phase.hpp"
#include <queue>
#include <set>
#include <unordered_set>

namespace carina {

struct ContigOut {
    std::string name;
    std::string seq;
    bool is_circular = false;
    int dosage = 1;
    double mean_depth = 1.0;
    int n_templates = 0;
};

static inline double log_nb_pmf(double k, double mu, double r) {
    k = std::max(0.0, k);
    mu = std::max(0.5, mu);
    r = std::max(1.0, r);
    double p = r / (r + mu);
    return std::lgamma(k + r) - std::lgamma(r) - std::lgamma(k + 1.0)
           + r * std::log(p) + k * std::log(1.0 - p);
}

// Reconstruct exact DNA sequence of a chain of denoised RLE templates,
// handling both linear chains and circular cycles cleanly!
static inline std::string stitch_rle_chain(
    const std::vector<int>& onodes,               // oriented template nodes: 2*t + strand
    const std::vector<int>& edge_ovl_rle,         // exact RLE overlap between onodes[i] and onodes[i+1]
    const std::vector<RLESeq>& denoised_rle,
    const std::vector<RLESeq>& denoised_rc_rle,
    const std::vector<Template>& templates,
    bool is_circular,
    int wrap_ovl_rle
) {
    if (onodes.empty()) return "";
    if (onodes.size() == 1) {
        int nd = onodes[0];
        const RLESeq& R = (nd & 1) ? denoised_rc_rle[nd >> 1] : denoised_rle[nd >> 1];
        std::string s = rle_decode(R);
        if (is_circular && wrap_ovl_rle > 0 && wrap_ovl_rle < (int)R.bases.size()) {
            RLESeq trimmed;
            int keep = (int)R.bases.size() - wrap_ovl_rle;
            trimmed.bases = R.bases.substr(0, (size_t)keep);
            trimmed.runs.assign(R.runs.begin(), R.runs.begin() + keep);
            s = rle_decode(trimmed);
        }
        return s;
    }

    auto get_rle = [&](int nd) -> const RLESeq& {
        return (nd & 1) ? denoised_rc_rle[nd >> 1] : denoised_rle[nd >> 1];
    };

    // Stitch denoised RLE sequences using exact local anchor alignment at each junction
    // (because denoising may have adjusted RLE length by a few bases relative to raw overlap!)
    RLESeq out = get_rle(onodes[0]);

    for (size_t i = 0; i + 1 < onodes.size(); ++i) {
        const RLESeq& nxt = get_rle(onodes[i + 1]);
        int est_ovl = edge_ovl_rle[i];
        int La = (int)out.bases.size();
        int Lb = (int)nxt.bases.size();
        if (est_ovl <= 0) est_ovl = 50;
        if (est_ovl >= Lb) continue;

        // Refine exact RLE overlap junction between suffix of `out` and prefix of `nxt`
        // Find an exact 15-mer anchor near the midpoint of the overlap to avoid any edge noise!
        int best_a_cut = La;
        int best_b_start = est_ovl;
        bool found_anchor = false;

        int K = std::min(19, std::max(9, est_ovl / 3));
        int mid_b = std::clamp(est_ovl / 2, 0, std::max(0, Lb - K));
        int expected_a = La - est_ovl + mid_b;
        int search_rad = std::max(80, est_ovl / 6);

        // Choose stitch cut bias toward the higher-accuracy template in multi-regime overlaps (e.g. HiFi+ONT in multi-technology hybrid data!)
        double err_a = templates[onodes[i] >> 1].rle_err_rate;
        double err_b = templates[onodes[i + 1] >> 1].rle_err_rate;
        double probes[5] = {0.5, 0.35, 0.65, 0.2, 0.8};
        if (err_b < 0.4 * err_a) {
            probes[0] = 0.12; probes[1] = 0.20; probes[2] = 0.30; probes[3] = 0.50; probes[4] = 0.70;
        } else if (err_a < 0.4 * err_b) {
            probes[0] = 0.88; probes[1] = 0.80; probes[2] = 0.70; probes[3] = 0.50; probes[4] = 0.30;
        }
        for (double frac : probes) {
            int pb = std::clamp((int)(frac * est_ovl), 0, std::max(0, Lb - K));
            if (pb + K > Lb) continue;
            int exp_pa = La - est_ovl + pb;
            int lo_a = std::max(0, exp_pa - search_rad);
            int hi_a = std::min(La - K, exp_pa + search_rad);
            int best_d = 1e9, hit_pa = -1;
            const char* needle = nxt.bases.data() + pb;
            for (int pa = lo_a; pa <= hi_a; ++pa) {
                if (std::memcmp(out.bases.data() + pa, needle, (size_t)K) == 0) {
                    int d = std::abs(pa - exp_pa);
                    if (d < best_d) { best_d = d; hit_pa = pa; }
                }
            }
            if (hit_pa >= 0) {
                best_a_cut = hit_pa;
                best_b_start = pb;
                found_anchor = true;
                break;
            }
        }
        (void)expected_a;

        if (!found_anchor) {
            // Fallback: shorter 9-mer anchor near end of overlap
            int K2 = std::min(11, std::max(7, est_ovl / 4));
            int pb = std::clamp(est_ovl / 2, 0, std::max(0, Lb - K2));
            int exp_pa = La - est_ovl + pb;
            int lo_a = std::max(0, exp_pa - search_rad * 2);
            int hi_a = std::min(La - K2, exp_pa + search_rad * 2);
            int best_d = 1e9, hit_pa = -1;
            if (pb + K2 <= Lb) for (int pa = lo_a; pa <= hi_a; ++pa) {
                if (std::memcmp(out.bases.data() + pa, nxt.bases.data() + pb, (size_t)K2) == 0) {
                    int d = std::abs(pa - exp_pa);
                    if (d < best_d) { best_d = d; hit_pa = pa; }
                }
            }
            if (hit_pa >= 0) {
                best_a_cut = hit_pa;
                best_b_start = pb;
            } else {
                best_a_cut = La;
                best_b_start = std::clamp(est_ovl, 0, Lb);
            }
        }

        // Trim `out` at best_a_cut and append `nxt` from best_b_start
        out.bases.resize((size_t)best_a_cut);
        out.runs.resize((size_t)best_a_cut);
        for (int p = best_b_start; p < Lb; ++p) {
            char cb = nxt.bases[p];
            uint16_t rl = nxt.runs[p];
            if (!out.bases.empty() && out.bases.back() == cb) {
                out.runs.back() = (uint16_t)std::min(65000, (int)out.runs.back() + (int)rl);
            } else {
                out.bases.push_back(cb);
                out.runs.push_back(rl);
            }
        }
    }

    // Exact circular overlap trim if this chain closes back onto onodes[0]!
    if (is_circular && wrap_ovl_rle > 0) {
        int Ltot = (int)out.bases.size();
        int K = std::min(25, std::max(11, wrap_ovl_rle / 4));
        int est_cut = Ltot - wrap_ovl_rle;
        if (est_cut > K && wrap_ovl_rle < Ltot - K) {
            int search_rad = std::max(150, wrap_ovl_rle / 4);
            int lo = std::max(K, est_cut - search_rad);
            int hi = std::min(Ltot - K, est_cut + search_rad);
            int best_d = 1e9, hit = -1;
            for (int p = lo; p <= hi; ++p) {
                if (std::memcmp(out.bases.data() + p, out.bases.data(), (size_t)K) == 0) {
                    int d = std::abs(p - est_cut);
                    if (d < best_d) { best_d = d; hit = p; }
                }
            }
            if (hit > 0) {
                out.bases.resize((size_t)hit);
                out.runs.resize((size_t)hit);
            } else if (est_cut > 0 && est_cut < Ltot) {
                out.bases.resize((size_t)est_cut);
                out.runs.resize((size_t)est_cut);
            }
        }
    }

    return rle_decode(out);
}

// Write GFA v1.0 contig segments (S) and circular self-links (L)
static inline bool write_gfa1(const std::string& path, const std::vector<ContigOut>& contigs) {
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    ofs << "H\tVN:Z:1.0\n";
    for (const auto& c : contigs) {
        ofs << "S\t" << c.name << "\t" << c.seq
            << "\tLN:i:" << c.seq.size()
            << "\tDP:f:" << std::fixed << std::setprecision(2) << c.mean_depth
            << "\tCN:i:" << c.dosage << "\n";
        if (c.is_circular) {
            ofs << "L\t" << c.name << "\t+\t" << c.name << "\t+\t0M\n";
        }
    }
    return true;
}

} // namespace carina
