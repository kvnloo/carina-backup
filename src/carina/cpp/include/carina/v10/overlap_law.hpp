#pragma once
// Do the differences between two corrected reads that overlap speak against a join?
//
// What the correction leaves are errors at places that few other reads cover, and wrong lengths of short arrays. How many
// differences overlaps have, substitutions and gaps apart, is learned from all of them, as a mixture over rates. Two copies of a
// sequence differ at any rate, one as likely as ten times that. Where this explains the differences better than what overlaps
// have otherwise, a join of the two reads costs the difference (nats): at most as if no other overlap were like it.

#include "types.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

namespace carina::v10 {

class OverlapLaw {
public:
    void learn(const std::vector<OvlEdge>& overlaps) {
        seen_ = (double)overlaps.size();
        rate_.clear();
        if (overlaps.empty()) return;
        std::array<std::map<std::pair<int32_t, int32_t>, double>, 2> counts; // by length and number of differences
        int32_t longest = 1;
        for (const auto& e : overlaps) {
            const int32_t n = length(e), of_like_length = (int32_t)std::lround(std::exp2(std::round(8.0 * std::log2((double)n)) / 8.0));
            longest = std::max(longest, n);
            ++counts[0][{of_like_length, e.n_sub}];
            ++counts[1][{of_like_length, e.n_gap}];
        }
        for (double x = std::log(0.5); x > -std::log(4.0 * (double)longest); x -= 0.25) rate_.push_back(std::exp(x));
        const size_t J = rate_.size();
        for (size_t kind = 0; kind < 2; ++kind) {
            struct Row { double times; std::vector<double> chance; };
            std::vector<Row> rows;
            for (const auto& [at, times] : counts[kind]) {
                Row r{times, {}};
                for (double q : rate_) r.chance.push_back(chance(at.second, q * (double)at.first));
                rows.push_back(std::move(r));
            }
            auto& often = often_[kind];
            often.assign(J, 1.0 / (double)J);
            std::vector<double> next(J);
            for (double before = -HUGE_VAL; ; ) {
                std::fill(next.begin(), next.end(), 0.0);
                double now = 0.0;
                for (const auto& r : rows) {
                    double p = 1e-300;
                    for (size_t j = 0; j < J; ++j) p += often[j] * r.chance[j];
                    now += r.times * std::log(p);
                    for (size_t j = 0; j < J; ++j) next[j] += r.times * often[j] * r.chance[j] / p;
                }
                if (now - before < 0.1) break; // nats, over all overlaps
                before = now;
                double sum = 0.0;
                for (double x : next) sum += x;
                for (size_t j = 0; j < J; ++j) often[j] = next[j] / sum;
            }
        }
    }
    double cost(const OvlEdge& e) const { return std::max(0.0, against(0, e.n_sub, length(e)) + against(1, e.n_gap, length(e))); }

private:
    double seen_ = 0.0;
    std::vector<double> rate_; // of differences per token
    std::array<std::vector<double>, 2> often_;

    static int32_t length(const OvlEdge& e) { return std::max(1, e.u_end - e.u_beg); }
    static double chance(int32_t k, double mean) { return std::exp((double)k * std::log(mean) - mean - std::lgamma((double)k + 1.0)); }
    // How much more likely (nats) are k differences between two copies than in an overlap, with one more of these at any rate?
    double against(size_t kind, int32_t k, int32_t n) const {
        double p = 0.0, any = 1e-300;
        for (size_t j = 0; j < rate_.size(); ++j) {
            const double x = chance(k, rate_[j] * (double)n);
            p += often_[kind][j] * x;
            any += x / (double)rate_.size();
        }
        return std::log(any) - std::log((seen_ * p + any) / (seen_ + 1.0));
    }
};

} // namespace carina::v10
