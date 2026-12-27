#pragma once
// What reads show of a sequence
//
// A sequencer errs at some sequences far more often than at others, and there in the same few ways each time: nanopores at methylated
// motifs, every sequencer at long runs of one base. What the reads of one place show is therefore understood from what they show at
// all places of its kind. A read is taken to be made base by base. A base is right, changed or lost with probabilities that depend on
// it and the three bases on either side; others are added between two bases, one or more, as depends on the three on either side.
// Both strands count together, so that a sequence and its reverse complement have one law. The probabilities are learned by
// expectation maximisation from the reads of the sample; nothing is known of any sequencer beforehand.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "carina/common.hpp"

namespace carina::v10 {

class ReadErrors {
public:
    static constexpr int kBeside = 3;                                                                     // bases on either side that matter
    static constexpr uint32_t kBases = 1u << (2 * (2 * kBeside + 1)), kGaps = 1u << (2 * 2 * kBeside);    // contexts of a base, and of a gap
    static constexpr size_t kLost = 4;                                                                    // after the four bases it is read as
    using Events = std::array<double, 5>;

    // How often each error is expected to have happened, and how many reads lie where it could have. Whole numbers, so that sums do not
    // depend on the order in which reads are looked at.
    struct Counts {
        static constexpr double kUnit = 1048576.0;
        std::vector<std::array<int64_t, 5>> base = std::vector<std::array<int64_t, 5>>(kBases), gap = std::vector<std::array<int64_t, 5>>(kGaps);
        std::vector<int64_t> bases = std::vector<int64_t>(kBases), gaps = std::vector<int64_t>(kGaps);
        int64_t longer = 0, ended = 0; // added stretches that go on after a base, and that do not
        static int64_t whole(double x) { return (int64_t)std::llround(x * kUnit); }
        void operator+=(const Counts& o) {
            for (size_t c = 0; c < kBases; ++c) { bases[c] += o.bases[c]; for (size_t e = 0; e < 5; ++e) base[c][e] += o.base[c][e]; }
            for (size_t c = 0; c < kGaps; ++c) { gaps[c] += o.gaps[c]; for (size_t e = 0; e < 5; ++e) gap[c][e] += o.gap[c][e]; }
            longer += o.longer;
            ended += o.ended;
        }
        // So many reads lie over a base and the gap behind it.
        void see(uint32_t around, double reads) { bases[around] += whole(reads); gaps[around & (kGaps - 1u)] += whole(reads); }
    };
    struct Scratch { std::vector<double> before, in_gap, after_gap, rest_before, rest_in_gap, rest_after; std::vector<uint32_t> base, gap; };

    static uint32_t extend(uint32_t around, char next) { return ((around << 2) | carina::base2code(next)) & (kBases - 1u); }

    // ln probability that a read shows `s` where the sequence is t[at, at + n), by errors, or because it is from elsewhere, for which
    // e^`stray` stands. kBeside more bases of t on either side, of which the read has those next to it. `counts`: the events expected in
    // `reads` such reads are added.
    double show(std::string_view t, size_t at, size_t n, std::string_view s, Scratch& w, double stray = -HUGE_VAL, Counts* counts = nullptr, double reads = 1.0) const {
        const Band b(n, s.size());
        const double least = std::max(1e-290, std::exp(stray - 40.0)); // less than that adds nothing
        contexts(t, at, n, w);
        for (auto* v : {&w.before, &w.in_gap, &w.after_gap}) v->assign((n + 1) * b.width, 0.0);
        // Row i: the first i bases are read, and j bases of the read. Before the gap behind them, in it, and after it.
        w.before[b.row(0)] = 1.0;
        for (size_t i = 0; i <= n; ++i) {
            const Events& a = gap_[w.gap[i]];
            const bool open = i > 0 && i < n; // nothing is added where the stretch begins or ends
            const double next = longer_ / added(a);
            const size_t row = b.row(i), below = b.row(i + 1);
            double row_sum = 0.0;
            for (size_t j = b.first(i); j <= b.last(i); ++j) {
                if (open && j > 0) w.in_gap[row + j] = (w.before[row + j - 1] + w.in_gap[row + j - 1] * next) * a[code(s[j - 1])];
                row_sum += w.after_gap[row + j] = open ? w.before[row + j] * (1.0 - added(a)) + w.in_gap[row + j] * (1.0 - longer_) : w.before[row + j];
            }
            if (!(row_sum > least)) return stray;
            if (i == n) break;
            const Events& e = base_[w.base[i]];
            const size_t own = code(t[at + i]);
            const double right = none(e);
            for (size_t j = b.first(i + 1); j <= b.last(i + 1); ++j) w.before[below + j] = w.after_gap[row + j] * e[kLost] + (j > 0 ? w.after_gap[row + j - 1] * (code(s[j - 1]) == own ? right : e[code(s[j - 1])]) : 0.0);
        }
        const double all = w.after_gap[b.row(n) + s.size()];
        if (!(all > least)) return stray;
        const double odds = std::exp(stray - std::log(all)); // that it is from elsewhere
        if (counts) expect(t, at, n, s, b, w, all, *counts, reads / (1.0 + odds));
        return std::log(all) + std::log1p(odds);
    }

    // The probabilities under which these counts are most likely. A context leans on the shorter one within it as if that had been seen
    // at one more place, over which `depth` reads lie. `by_context`: or one law for all.
    void learn(const Counts& n, double depth, bool by_context) {
        fit(base_, n.base, n.bases, 2 * kBeside + 1, 5, depth, by_context, [](size_t e) { return e == kLost ? e : 3 - e; });
        fit(gap_, n.gap, n.gaps, 2 * kBeside, 4, depth, by_context, [](size_t e) { return 3 - e; });
        longer_ = ((double)n.longer / Counts::kUnit + 0.25) / ((double)(n.longer + n.ended) / Counts::kUnit + 1.0);
        for (Events& a : gap_) for (double& x : a) x *= 1.0 - longer_; // the first base of a stretch
    }
    // The base that reads show wrong most often, with those beside it; and by what share of the reads.
    std::pair<std::string, double> worst() const {
        uint32_t w = 0;
        for (uint32_t c = 1; c < kBases; ++c) if (none(base_[c]) < none(base_[w])) w = c;
        std::string s;
        for (int i = 2 * kBeside; i >= 0; --i) s += "ACGT"[(w >> (2 * i)) & 3u];
        return {s, 1.0 - none(base_[w])};
    }

private:
    std::vector<Events> base_ = std::vector<Events>(kBases, Events{0.002, 0.002, 0.002, 0.002, 0.004}), gap_ = std::vector<Events>(kGaps, Events{0.001, 0.001, 0.001, 0.001, 0.0});
    double longer_ = 0.25;

    static size_t code(char c) { return (size_t)carina::base2code(c); }
    static double none(const Events& e) { return 1.0 - e[0] - e[1] - e[2] - e[3] - e[kLost]; }
    static double added(const Events& a) { return a[0] + a[1] + a[2] + a[3]; }
    static uint32_t turned(uint32_t c, int length) { uint32_t r = 0; for (int i = 0; i < length; ++i, c >>= 2) r = (r << 2) | (3u - (c & 3u)); return r; }

    static void contexts(std::string_view t, size_t at, size_t n, Scratch& w) {
        w.base.clear();
        w.gap.clear();
        uint32_t c = 0;
        for (size_t i = at - kBeside; i < at + n + kBeside; ++i) {
            c = extend(c, t[i]);
            if (i + 1 >= at + kBeside) w.gap.push_back(c & (kGaps - 1u));  // the gap in front of base i + 1 - kBeside
            if (i >= at + kBeside) w.base.push_back(c);                    // base i - kBeside
        }
    }

    // The cells that count: those near the diagonals between the two corners. A way that strays further has so many errors that others
    // are far likelier. Cell (i, j) is at row(i) + j, and there is an empty one on either side of every row.
    struct Band {
        static constexpr int64_t kWide = 32;
        int64_t low, high, m;
        size_t width = 0;
        Band(size_t n, size_t of_read) : low(-(int64_t)n), high((int64_t)of_read), m((int64_t)of_read) {
            const int64_t longer = m + low;
            low = std::max(low, std::min<int64_t>(0, longer) - kWide);
            high = std::min(high, std::max<int64_t>(0, longer) + kWide);
            width = (size_t)(high - low + 3);
        }
        size_t row(size_t i) const { return i * width + 1 - (size_t)((int64_t)i + low); } // wraps around, as the sum with j does
        size_t first(size_t i) const { return (size_t)std::max<int64_t>(0, (int64_t)i + low); }
        size_t last(size_t i) const { return (size_t)std::min<int64_t>(m, (int64_t)i + high); }
    };

    // Adds what is expected to have happened, given the read: forward and backward sums over all ways.
    void expect(std::string_view t, size_t at, size_t n, std::string_view s, const Band& b, Scratch& w, double all, Counts& counts, double reads) const {
        const size_t m = s.size();
        for (auto* v : {&w.rest_before, &w.rest_in_gap, &w.rest_after}) v->assign((n + 1) * b.width, 0.0);
        const double each = reads / all;
        for (size_t i = n + 1; i-- > 0; ) {
            const Events& a = gap_[w.gap[i]];
            const bool open = i > 0 && i < n;
            const size_t row = b.row(i), below = b.row(i + 1);
            std::array<double, 5> base{}, gap{};
            double longer = 0.0, ended = 0.0;
            for (size_t j = b.last(i) + 1; j-- > b.first(i); ) {
                const size_t x = j < m ? code(s[j]) : 0, cell = row + j;
                double& rest = w.rest_after[cell];
                if (i == n) rest = j == m ? 1.0 : 0.0;
                else {
                    const Events& e = base_[w.base[i]];
                    const bool is_right = j < m && x == code(t[at + i]);
                    const double lost = e[kLost] * w.rest_before[below + j], read = j < m ? (is_right ? none(e) : e[x]) * w.rest_before[below + j + 1] : 0.0;
                    rest = lost + read;
                    base[kLost] += w.after_gap[cell] * lost;
                    if (j < m && !is_right) base[x] += w.after_gap[cell] * read;
                }
                if (!open) { w.rest_before[cell] = rest; continue; }
                const double add_a = added(a);
                const double more = j < m ? a[x] * w.rest_in_gap[cell + 1] : 0.0, goes_on = add_a > 0.0 ? more * longer_ / add_a : 0.0;
                w.rest_in_gap[cell] = (1.0 - longer_) * rest + goes_on;
                w.rest_before[cell] = (1.0 - added(a)) * rest + more;
                if (j < m) gap[x] += w.before[cell] * more + w.in_gap[cell] * goes_on;
                longer += w.in_gap[cell] * goes_on;
                ended += w.in_gap[cell] * (1.0 - longer_) * rest;
            }
            if (i < n) for (size_t e = 0; e < 5; ++e) if (base[e] > 0.0) counts.base[w.base[i]][e] += Counts::whole(base[e] * each);
            if (!open) continue;
            for (size_t e = 0; e < 4; ++e) if (gap[e] > 0.0) counts.gap[w.gap[i]][e] += Counts::whole(gap[e] * each);
            counts.longer += Counts::whole(longer * each);
            counts.ended += Counts::whole(ended * each);
        }
    }

    // From the shortest context, the base alone or the gap, to the whole one.
    template <class Turned>
    static void fit(std::vector<Events>& rate, const std::vector<std::array<int64_t, 5>>& events, const std::vector<int64_t>& chances, int length, size_t kinds, double depth, bool by_context, const Turned& other) {
        const auto all = (uint32_t)rate.size();
        std::vector<Events> shorter{Events{}}, n, now;
        std::vector<double> seen;
        for (int width = length & 1; width <= length; width += 2) {
            const uint32_t size = 1u << (2 * width), shift = (uint32_t)(length - width);
            n.assign(size, Events{});
            seen.assign(size, 0.0);
            for (uint32_t c = 0; c < all; ++c) {
                const uint32_t x = (c >> shift) & (size - 1u), y = turned(x, width); // seen from either strand
                seen[x] += (double)chances[c] / Counts::kUnit;
                seen[y] += (double)chances[c] / Counts::kUnit;
                for (size_t e = 0; e < kinds; ++e) { n[x][e] += (double)events[c][e] / Counts::kUnit; n[y][other(e)] += (double)events[c][e] / Counts::kUnit; }
            }
            now.assign(size, Events{});
            for (uint32_t x = 0; x < size; ++x) {
                const Events& within = shorter[width >= 2 && shorter.size() > 1 ? (x >> 2) & ((uint32_t)shorter.size() - 1u) : 0u];
                const double denom = seen[x] + depth;
                for (size_t e = 0; e < kinds; ++e) now[x][e] = denom > 0.0 ? (n[x][e] + depth * within[e]) / denom : 0.0;
            }
            shorter.swap(now);
            if (!by_context) break;
        }
        const uint32_t size = (uint32_t)shorter.size();
        int width = 0;
        while ((1u << (2 * width)) < size) ++width;
        for (uint32_t c = 0; c < all; ++c) {
            rate[c] = shorter[(c >> (uint32_t)(length - width)) & (size - 1u)];
            if (length & 1) rate[c][(c >> (uint32_t)(length - 1)) & 3u] = 0.0; // the base itself
            double sum = 0.0;
            for (size_t e = 0; e < kinds; ++e) sum += rate[c][e] = (std::isfinite(rate[c][e]) ? std::max(rate[c][e], 1e-6) : 1e-6);
            if (length & 1) { double& own = rate[c][(c >> (uint32_t)(length - 1)) & 3u]; sum -= own; own = 0.0; }
            if (sum > 0.95) for (double& x : rate[c]) x *= 0.95 / sum; // nothing is wrong always
        }
    }
};

} // namespace carina::v10
