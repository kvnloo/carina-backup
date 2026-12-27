#pragma once
// From which place on the contigs is a read, piece by piece?
//
// Every stretch of a read comes from one of the placements that cover it, with the errors that its alignment shows there. To go
// over from one placement to another the read has to be a chimera, or a contig wrong: that happens once in as many tokens as the
// contigs have, and can lead to any of them. So a stretch that one placement explains and another does not counts as much as that,
// however long it is and however many errors the read has there; and a read that fits two contigs half and half counts for each of
// them where it fits. The chance of every placement for every stretch follows from summing over all ways through the placements
// (forward and backward).

#include "carina/v10/alignment.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <tuple>
#include <utility>
#include <vector>

namespace carina::v10 {

// Positions are tokens of the read on its own strand.
struct ReadPlacement {
    struct Error { int32_t at; float cost; };
    // What it costs (nats) that the read has another base, a run of another length, or `n` runs more or less than what it is from.
    static constexpr float kOtherBase = 5.0f;
    static float other_length(int by) { return std::abs(by) >= 2 ? 1.0f : 0.0f; }
    static float gap(int32_t n) { return 5.5f + 0.25f * (float)(n - 1); }
    double prior = 0.0; // nats
    std::vector<std::pair<int32_t, int32_t>> aligned; // the rest is open: this placement claims it, but does not say what is there
    std::vector<Error> errors;
    int32_t length = 0; // of the read

    // Takes in an alignment of the read (`rc`: of its other strand) with the tokens of `T` from `offset` on.
    void add(const carina::RLESeq& T, int32_t offset, const carina::RLESeq& R, bool rc, const carina_ext::FastAln& a) {
        const auto L = length = (int32_t)R.bases.size();
        auto own = [&](int32_t v) { return rc ? L - 1 - v : v; };
        int32_t u = offset + a.u_beg, v = a.v_beg;
        if (aligned.empty()) ahead_ = {own(v - 1), std::min(u, v)};
        for (const uint32_t c : a.cigar) {
            const uint32_t op = c & 3u;
            const auto n = (int32_t)(c >> 2);
            if (op == 0u) {
                for (int32_t i = 0; i < n; ++i, ++u, ++v) {
                    if (T.bases[(size_t)u] != R.bases[(size_t)v]) errors.push_back({own(v), kOtherBase});
                    else if (const float cost = other_length((int)T.runs[(size_t)u] - (int)R.runs[(size_t)v]); cost > 0.0f) errors.push_back({own(v), cost});
                }
            } else {
                errors.push_back({own(std::min(v, L - 1)), gap(n)});
                (op == 1u ? v : u) += n;
            }
        }
        if (v > a.v_beg) aligned.push_back(rc ? std::pair{L - v, L - a.v_beg} : std::pair{a.v_beg, v});
        behind_ = {own(v), std::min((int32_t)T.bases.size() - u, L - v)};
    }
    // Where the alignments stop before the read and the contig do, the rest of these is a gap. If only the contig stops there, nobody
    // knows what follows it: that is open.
    void close() {
        for (auto* end : {&ahead_, &behind_}) if (end->second > 0) { errors.push_back({end->first, gap(end->second)}); end->second = 0; }
    }

    // Reads err here and there, but where a contig is wrong it is so in many ways at once, and all reads from there show it. If every
    // one of these errors counted, they would fit any other copy of the sequence better, and nobody would be left to correct it. So
    // errors that are closer to each other than one in ten errors of reads would be, or than a seed is long, count as one, the greatest.
    static constexpr float kFurther = 0.25f; // nats for every other one
    void group_errors(double errors_per_token) {
        std::sort(errors.begin(), errors.end(), [](const Error& a, const Error& b) { return std::tie(a.at, a.cost) < std::tie(b.at, b.cost); });
        const double close = std::min(51.0, 0.1 / std::max(1e-9, errors_per_token));
        Error* greatest = nullptr;
        int32_t last = 0;
        for (Error& e : errors) {
            if (e.cost <= other_length(2)) continue; // the lengths of runs vary by themselves
            if (!greatest || (double)(e.at - last) >= close) greatest = &e;
            else if (e.cost > greatest->cost) { greatest->cost = kFurther; greatest = &e; }
            else e.cost = kFurther;
            last = e.at;
        }
    }

private:
    std::pair<int32_t, int32_t> ahead_, behind_; // the first token that is not aligned at either end, and how many more both have there
};

class PlacementOdds {
public:
    // `tokens`: of all contigs. `errors`: of the reads, per token.
    void judge(std::vector<ReadPlacement>& placements, double tokens, double errors) {
        const size_t n = placements.size();
        n_ = n;
        edge_.clear();
        for (auto& p : placements) {
            std::sort(p.aligned.begin(), p.aligned.end());
            p.group_errors(errors);
            p.close();
            std::sort(p.errors.begin(), p.errors.end(), [](const auto& a, const auto& b) { return a.at < b.at; });
            for (const auto& [beg, end] : p.aligned) { edge_.push_back(beg); edge_.push_back(end); }
            if (!p.aligned.empty()) { edge_.push_back(0); edge_.push_back(p.length); }
        }
        std::sort(edge_.begin(), edge_.end());
        edge_.erase(std::unique(edge_.begin(), edge_.end()), edge_.end());
        const size_t blocks = edge_.empty() ? 0 : edge_.size() - 1;
        odds_.assign(blocks * n, HUGE_VAL);
        if (n < 2) return;

        // What every stretch costs with every placement: its errors, and as much as with the best one if it is open there.
        cost_.assign(blocks * n, 0.0);
        open_.assign(blocks * n, 0u);
        least_.assign(blocks, HUGE_VAL);
        for (size_t p = 0; p < n; ++p) {
            const auto& a = placements[p].aligned;
            size_t i = 0, e = 0;
            for (size_t b = 0; b < blocks; ++b) {
                while (i < a.size() && a[i].second <= edge_[b]) ++i;
                double& sum = cost_[b * n + p];
                for (; e < placements[p].errors.size() && placements[p].errors[e].at < edge_[b + 1]; ++e) sum += (double)placements[p].errors[e].cost;
                if (i == a.size() || a[i].first > edge_[b]) open_[b * n + p] = 1u;
                else least_[b] = std::min(least_[b], sum);
            }
        }
        for (size_t b = 0; b < blocks; ++b) {
            if (least_[b] == HUGE_VAL) least_[b] = 0.0;
            for (size_t p = 0; p < n; ++p) if (open_[b * n + p]) cost_[b * n + p] += least_[b];
        }

        const double price = 2.0 * std::log(std::max(2.0, tokens));
        auto others = [&](const double* x, size_t p) { // ln of the sum over all but p
            double most = -HUGE_VAL, sum = 0.0;
            for (size_t q = 0; q < n; ++q) if (q != p) most = std::max(most, x[q]);
            if (most == -HUGE_VAL) return most;
            for (size_t q = 0; q < n; ++q) if (q != p) sum += std::exp(x[q] - most);
            return most + std::log(sum);
        };
        auto either = [](double x, double y) { const double m = std::max(x, y); return m == -HUGE_VAL ? m : m + std::log(std::exp(x - m) + std::exp(y - m)); };
        // ln of the chance of all stretches up to b that ends in p, and of all behind b that starts from p.
        upto_.assign(blocks * n, 0.0);
        for (size_t b = 0; b < blocks; ++b) for (size_t p = 0; p < n; ++p) {
            const double* const last = b > 0 ? &upto_[(b - 1) * n] : nullptr;
            upto_[b * n + p] = (last ? either(last[p], others(last, p) - price + placements[p].prior) : placements[p].prior) - cost_[b * n + p];
        }
        behind_.assign(n, 0.0);
        all_.resize(n);
        stay_.resize(n);
        enter_.resize(n);
        for (size_t b = blocks; b-- > 0; ) {
            for (size_t p = 0; p < n; ++p) all_[p] = upto_[b * n + p] + behind_[p];
            for (size_t p = 0; p < n; ++p) odds_[b * n + p] = all_[p] == -HUGE_VAL ? -HUGE_VAL : all_[p] - others(all_.data(), p);
            for (size_t p = 0; p < n; ++p) { stay_[p] = behind_[p] - cost_[b * n + p]; enter_[p] = stay_[p] + placements[p].prior; }
            for (size_t p = 0; p < n; ++p) behind_[p] = either(stay_[p], others(enter_.data(), p) - price);
        }
    }
    // Stretches of the read, and ln of the odds that one of them is from placement p rather than from any other.
    size_t stretches() const { return edge_.empty() ? 0 : edge_.size() - 1; }
    std::pair<int32_t, int32_t> stretch(size_t b) const { return {edge_[b], edge_[b + 1]}; }
    double odds(size_t b, size_t p) const { return odds_[b * n_ + p]; }
    struct Stretch { int32_t beg = 0, end = 0; double odds = -HUGE_VAL; };
    Stretch around(int32_t token, size_t p) const {
        const auto it = std::upper_bound(edge_.begin(), edge_.end(), token);
        if (it == edge_.begin() || it == edge_.end()) return {token, token + 1, -HUGE_VAL};
        return {*(it - 1), *it, odds((size_t)(it - edge_.begin()) - 1, p)};
    }
    double odds_at(int32_t token, size_t p) const { return around(token, p).odds; }
    // The same for the tokens [from, to) that placement p leaves open, if what is there is just what the read shows.
    double odds_if_same(int32_t from, int32_t to, size_t p) const {
        double x = std::min(odds_at(from - 1, p), odds_at(to, p));
        for (auto it = std::lower_bound(edge_.begin(), edge_.end(), from); n_ > 1 && it != edge_.end() && *it < to; ++it) x += least_[(size_t)(it - edge_.begin())];
        return x;
    }

private:
    size_t n_ = 0;
    std::vector<int32_t> edge_;
    std::vector<double> cost_, least_, upto_, behind_, all_, stay_, enter_, odds_; // `least_`: what a stretch costs at least with a placement that says what is there
    std::vector<uint8_t> open_;
};

// The part of an alignment whose tokens of the read (on the aligned strand) lie in [from, to).
inline carina_ext::FastAln part_of(const carina_ext::FastAln& a, int32_t from, int32_t to) {
    carina_ext::FastAln out;
    out.cigar.clear();
    int32_t u = a.u_beg, v = a.v_beg;
    bool open = false;
    for (const uint32_t c : a.cigar) {
        const uint32_t op = c & 3u;
        const auto n = (int32_t)(c >> 2);
        const int32_t beg = op == 2u ? 0 : std::clamp(from - v, 0, n), end = op == 2u ? (v > from && v <= to ? n : 0) : std::clamp(to - v, 0, n);
        if (beg < end) {
            if (!open) { out.u_beg = u + (op == 0u ? beg : 0); out.v_beg = v + beg; open = true; }
            out.cigar.push_back((uint32_t)(end - beg) << 2 | op);
            out.u_end = u + (op == 1u ? 0 : end);
            out.v_end = v + (op == 2u ? 0 : end);
        }
        if (op != 1u) u += n;
        if (op != 2u) v += n;
    }
    if (!open) { out.u_beg = out.u_end = u; out.v_beg = out.v_end = v; }
    return out;
}

} // namespace carina::v10
