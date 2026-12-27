#pragma once
// A read is only as long as other reads confirm.
//
// Where the alignment with another read stops although both go on, the reads there fall into two parts: those that go on with this
// one, and those that do not. There are three explanations. This read is wrong from there on: a chimera, an adapter, a stretch that
// the sequencer lost. Or the others are. Or two copies of a sequence differ from there on. Each has a density, so many per run of a
// read, which is learned from all reads:
//   * A read is wrong q times per run. By chance k of n others are wrong at the same place, w runs wide, and in the same way, so that
//     they go on with it. The local rate differs from place to place (exponentially distributed around q), so that this has probability
//     (k + 1) (1 - x)^2 x^k with x = n a q w / (1 + n a q w), where a is the share of those that are wrong in the same way.
//   * That this one is right and s others are wrong there: (1 - x) x^s / w, whichever way they are.
//   * Where copies differ, k others are of the same one as often as is seen, whatever is read of the others. A genome is read to some
//     depth: of what is there less often than that, there is the less, the rarer it is. So those of two reads tell how many of a single
//     read are real at most.
// q and a are learned apart for the inside of a read, for its ends (adapters), and for turns: a pore can read one strand of a molecule
// and then, as if it went on, the other. The same other reads then lie over both halves, in opposite directions, and go straight on
// where this one turns; or, in a true palindrome, turn with it. Reads that turn at the same place are always alike (a = 1). They
// gather where a strand folds back on itself: so for turns it is learned as well how evenly the rate is spread. If it has a gamma
// distribution of the shape r, then k others are wrong there with probability G(k + r + 1) / (G(r + 1) k!) (1 - x)^(r + 1) x^k with
// x = n q w / (r + n q w); r = 1 is the exponential distribution. And palindromes are too rare to tell how often they are read, so
// that every division of the reads is taken to be as likely as any other: k go on with probability 2 (k + 1) / (n (n + 1)), a read
// being the more often in a part, the larger it is. A read that goes straight on where it ought to turn is wrong inside, not at its end.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

namespace carina::v10 {

// Places of a read at which others stop to go along with it although both go on, those too close for seeds to tell apart as one.
struct ReadBreak {
    int32_t first = 0, last = 0;       // where nobody goes on, or the least do
    int32_t others = 0;                // so many others go on
    int32_t ending = 0, beginning = 0; // so many do not: they stop when read towards it from the left, or from the right
    int32_t turns = 0;                 // so many lie over the read on both sides, in opposite directions
    int32_t from = 0, to = 0;          // the first and the last place at which an alignment stops
    int32_t window = 1;                // what stops within so many runs counts as the same place
    bool near_end = false;             // of the read: nothing can be aligned beyond
    int32_t here() const { return others + std::max(ending, beginning); } // one that goes on elsewhere, or straight on, can stop on both sides
};

class BreakLaw {
public:
    enum Kind { kInside, kNearEnd, kTurn };

    // A read of so many runs was looked at; these are its breaks.
    void see(int32_t length, int32_t shortest, const std::vector<ReadBreak>& breaks) {
        runs_ += (uint64_t)length;
        near_ends_ += (uint64_t)std::min(length, 2 * shortest);
        for (const auto& b : breaks) seen_.push_back(place(b));
    }
    void add(const BreakLaw& o) {
        runs_ += o.runs_;
        near_ends_ += o.near_ends_;
        seen_.insert(seen_.end(), o.seen_.begin(), o.seen_.end());
    }
    // `depth`: so many reads lie over a place of one haplotype.
    void learn(double depth) {
        std::sort(seen_.begin(), seen_.end()); // sums do not depend on the order in which reads were seen
        // To begin with a read is wrong where nobody goes on with it. One event of every sort is assumed beforehand.
        rates_ = Rates();
        for (const auto& p : seen_) ++(p.others == 0 ? rates_.wrong[p.kind] : p.kind == kTurn ? rates_.palindromes : rates_.copies[octave(p.others)]);
        for (double moved = 1.0; moved > 1e-6; ) {
            Rates next;
            std::array<double, 3> by_chance{}, alike{}; // others that are wrong where a wrong read is, and those that are so in the same way
            std::vector<std::array<double, 3>> turned; // turns that are wrong: how many, and of the others there how many do and are expected to do the same
            for (size_t i = 0, j = 0; i < seen_.size(); i = j) {
                while (j < seen_.size() && seen_[j] == seen_[i]) ++j;
                const Place& p = seen_[i];
                const Odds o = odds(p);
                const double each = (double)(j - i) / (o.this_one + o.others + o.copies), wrong = each * o.this_one, weight = wrong / (1.0 + rates_.alike[p.kind] * others_wrong(p, p.kind));
                next.wrong[p.kind] += wrong;
                if (p.kind == kTurn) turned.push_back({wrong, (double)p.others, others_wrong(p, kTurn)});
                (p.kind == kTurn ? next.palindromes : next.copies[octave(p.others)]) += each * o.copies;
                by_chance[p.kind] += 2.0 * weight * others_wrong(p, p.kind);
                alike[p.kind] += weight * p.others;
            }
            for (const size_t k : {kInside, kNearEnd}) if (alike[k] < by_chance[k]) next.alike[k] = alike[k] / by_chance[k];
            next.even = likeliest_shape(turned);
            next.rarer_is_less(depth);
            moved = next.apart(rates_);
            rates_ = next;
        }
    }
    bool wrong(const ReadBreak& b) const {
        const Odds o = odds(place(b));
        return o.this_one > o.others + o.copies;
    }
    // For the log: places per million runs at which a read is wrong inside, near an end, or turns; and at which copies differ.
    std::array<double, 4> per_million() const {
        const double all = (double)runs_ / 1e6;
        return {rates_.wrong[kInside] / all, rates_.wrong[kNearEnd] / all, rates_.wrong[kTurn] / all, (std::accumulate(rates_.copies.begin(), rates_.copies.end(), rates_.palindromes)) / all};
    }

private:
    struct Place {
        int32_t others, here, window;
        uint8_t kind;
        auto operator<=>(const Place&) const = default;
    };
    static Place place(const ReadBreak& b) { return {b.others, b.here(), b.window, (uint8_t)(b.turns > 0 ? kTurn : b.near_end ? kNearEnd : kInside)}; }

    // Of K reads that are of one copy, this one and those that go on with it: 1 or 2, 3 or 4, 5 to 8, 9 to 16 and so on.
    static constexpr size_t kOctaves = 32;
    static size_t octave(int32_t others) { return (size_t)std::max(0, std::bit_width((uint32_t)others) - 1); }
    static double width(size_t octave) { return octave == 0 ? 2.0 : std::ldexp(1.0, (int)octave); }

    struct Rates { // events in all reads
        std::array<double, 3> wrong, alike;   // `alike`: a
        std::array<double, kOctaves> copies;  // by the number of reads of this one
        double palindromes = 0.5;
        double even = 1.0; // the shape r for turns
        Rates() { wrong.fill(0.5); alike.fill(1.0); copies.fill(0.5 / (double)kOctaves); }
        // The likeliest numbers of copies read so and so often if there are never less of those read more often, up to `depth`.
        void rarer_is_less(double depth) {
            std::vector<std::array<double, 2>> level; // events and width of octaves that are taken together
            size_t n = 0;
            for (; n < kOctaves && (n == 0 || std::ldexp(1.0, (int)n) < depth); ++n) {
                level.push_back({copies[n], width(n)});
                for (size_t k = level.size(); --k > 0 && level[k - 1][0] * level[k][1] > level[k][0] * level[k - 1][1]; level.pop_back()) for (size_t x : {0, 1}) level[k - 1][x] += level[k][x];
            }
            size_t at = 0;
            for (const auto& l : level) for (double w = 0.0; w < l[1]; w += width(at++)) copies[at] = l[0] / l[1] * width(at);
        }
        double apart(const Rates& o) const {
            double sum = std::abs(std::log(palindromes / o.palindromes)) + std::abs(std::log(even / o.even));
            for (size_t k = 0; k < 3; ++k) sum += std::abs(std::log(wrong[k] / o.wrong[k]));
            for (size_t k = 0; k < kOctaves; ++k) sum += std::abs(std::log(copies[k] / o.copies[k]));
            return sum;
        }
    };

    std::vector<Place> seen_;
    uint64_t runs_ = 1, near_ends_ = 1; // of all reads looked at
    Rates rates_;

    double runs(size_t kind) const { // at which this can happen
        return kind == kTurn ? (double)runs_ : kind == kNearEnd ? (double)near_ends_ : std::max(1.0, (double)runs_ - (double)near_ends_);
    }
    // So many of the others are wrong at a place on average: at any of its runs, and at any of theirs.
    double others_wrong(const Place& p, size_t kind) const { return p.here * rates_.wrong[kind] / (double)runs_ * p.window; }
    // How likely k others are wrong where this one is, if so many are on average (ln).
    static double with_others(double k, double mean, double shape) {
        return std::lgamma(k + shape + 1.0) - std::lgamma(shape + 1.0) - std::lgamma(k + 1.0) - (shape + 1.0) * std::log1p(mean / shape) - (k > 0.0 ? k * std::log1p(shape / mean) : 0.0);
    }
    // One turn is assumed beforehand at which as many others do the same as are expected to.
    static double likeliest_shape(const std::vector<std::array<double, 3>>& turned) {
        auto fits = [&](double log_shape) {
            double sum = with_others(1.0, 1.0, std::exp(log_shape));
            for (const auto& [n, k, mean] : turned) sum += n * with_others(k, mean, std::exp(log_shape));
            return sum;
        };
        double low = std::log(1e-3), high = 0.0; // rates are never more even than if they were as often so high as it is unlikely
        while (high - low > 1e-3) {
            const double a = low + (high - low) / 3.0, b = high - (high - low) / 3.0;
            if (fits(a) < fits(b)) low = a; else high = b;
        }
        return std::exp(0.5 * (low + high));
    }
    struct Odds { double this_one, others, copies; }; // per run
    Odds odds(const Place& p) const {
        const double all = (double)runs_, n = p.here, k = p.others;
        const double same = rates_.alike[p.kind] * others_wrong(p, p.kind), wrong = others_wrong(p, kInside) + others_wrong(p, kTurn) + (p.kind == kTurn ? 0.0 : others_wrong(p, kNearEnd)), y = wrong / (1.0 + wrong);
        return {rates_.wrong[p.kind] / runs(p.kind) * (same > 0.0 ? std::exp(with_others(k, same, p.kind == kTurn ? rates_.even : 1.0)) : k == 0.0 ? 1.0 : 0.0),
                (1.0 - y) * std::pow(y, n - k) / p.window,
                p.kind == kTurn ? rates_.palindromes / all * 2.0 * (k + 1.0) / (n * (n + 1.0)) : rates_.copies[octave(p.others)] / width(octave(p.others)) / all};
    }
};

// `shortest`: what alignments have at least; two that end and begin less than that apart leave no room for a third. `further`: places
// at which reads that were not aligned seem to stop, going by their seeds, which are never further apart than `spacing`; these reads are
// not counted yet (see count_unaligned).
template <typename Alignment>
inline void find_breaks(const std::vector<Alignment>& alns, size_t n_alns, int length, int seed, int spacing, int shortest, const std::vector<int32_t>& further, std::vector<ReadBreak>& out) {
    out.clear();
    enum Side : uint8_t { kEnds, kBegins, kSeeds };
    struct Stop {
        int32_t at;
        Side side;
        auto operator<=>(const Stop&) const = default;
    };
    std::vector<Stop> stops;
    auto stops_right = [&](const Alignment& a) { return length - a.u_end > seed && a.v_len - a.v_end > seed; };
    auto stops_left = [&](const Alignment& a) { return a.u_beg > seed && a.v_beg > seed; };
    for (size_t i = 0; i < n_alns; ++i) {
        if (stops_right(alns[i])) stops.push_back({alns[i].u_end, kEnds});
        if (stops_left(alns[i])) stops.push_back({alns[i].u_beg, kBegins});
    }
    for (const int32_t at : further) stops.push_back({at, kSeeds});
    if (stops.empty()) return;
    std::sort(stops.begin(), stops.end());
    struct Turn { int32_t from, to, cut_from, cut_to; }; // over which the halves meet, and what belongs to neither
    std::vector<Turn> turns;
    for (size_t i = 0; i < n_alns; ++i) for (size_t k = 0; k < n_alns; ++k) {
        const auto &a = alns[i], &b = alns[k];
        if (a.v != b.v || a.rc == b.rc || a.u_beg >= b.u_beg || !stops_right(a) || !stops_left(b) || std::abs(b.u_beg - a.u_end) >= shortest) continue;
        const int32_t middle = (a.u_end + b.u_beg) / 2; // sequence at the turn can be its own reverse complement: then both halves go on for a while
        turns.push_back({std::min(a.u_end, b.u_beg), std::max(a.u_end, b.u_beg), std::min(a.u_end, middle), std::max(b.u_beg, middle)});
    }
    const int32_t apart = seed + spacing;
    auto together = [&](int32_t p, int32_t q) { return q - p <= apart || std::any_of(turns.begin(), turns.end(), [&](const Turn& t) { return t.from <= p && q <= t.to; }); };
    auto going_on = [&](int32_t from, int32_t to) {
        return (int32_t)std::count_if(alns.begin(), alns.begin() + (std::ptrdiff_t)n_alns, [&](const Alignment& a) { return a.u_beg + seed <= from && a.u_end >= to + seed; });
    };
    std::vector<int32_t> cut_from, cut_to;
    for (size_t i = 0, j = 0; i < stops.size(); i = j) {
        ReadBreak b;
        for (j = i; j < stops.size() && (j == i || together(stops[j - 1].at, stops[j].at)); ++j) {
            b.beginning += stops[j].side == kBegins;
            b.ending += stops[j].side == kEnds;
        }
        b.from = stops[i].at;
        b.to = stops[j - 1].at;
        cut_from.clear();
        cut_to.clear();
        for (const auto& t : turns) if (b.from <= t.from && t.to <= b.to) { cut_from.push_back(t.cut_from); cut_to.push_back(t.cut_to); }
        if ((b.turns = (int32_t)cut_from.size()) > 0) {
            for (auto* c : {&cut_from, &cut_to}) std::nth_element(c->begin(), c->begin() + b.turns / 2, c->end());
            b.first = cut_from[(size_t)b.turns / 2];
            b.last = std::max(b.first, cut_to[(size_t)b.turns / 2]);
            b.others = going_on(b.from, b.to);
        } else {
            b.others = INT32_MAX;
            for (size_t k = i; k < j; ++k) {
                if (k > i && stops[k].at == stops[k - 1].at) continue;
                const int32_t others = going_on(stops[k].at, stops[k].at);
                if (others < b.others) { b.others = others; b.first = stops[k].at; }
                if (others == b.others) b.last = stops[k].at;
            }
        }
        b.window = (b.turns > 0 ? b.to - b.from : b.last - b.first) + 2 * apart + 1;
        b.near_end = std::min(b.first, length - b.last) < shortest;
        out.push_back(b);
    }
}

// Reads are aligned in the order of what they share with this one, and only so many; those that belong elsewhere for the most part are
// not aligned at all: so it is with the reads from either half of a chimera. They count by the seeds that they share: `seeds` calls visit(u, v) with
// the place of every one in this read and in the other, which is `v_len` long. `same(du, dv)`: could an alignment go on from one seed
// to another that is du further in this read, and dv in the other?
template <typename Seeds, typename Same>
inline void count_unaligned(ReadBreak& b, const Seeds& seeds, int32_t v_len, int seed, int shortest, const Same& same) {
    const int32_t far_before = b.from - shortest - seed, far_after = b.to + shortest;
    int32_t before = far_before, after = far_after, v_before = 0, v_after = 0; // the last seed in front of the place, the first one behind it
    seeds([&](int32_t u, int32_t v) {
        if (u + seed <= b.from && u > before) { before = u; v_before = v; }
        if (u >= b.to && u < after) { after = u; v_after = v; }
    });
    const bool left = before > far_before, right = after < far_after;
    if (left && right && same(after - before, v_after - v_before)) { ++b.others; return; }
    b.ending += left && v_len - v_before - seed > shortest; // rather than that the other read is at its end
    b.beginning += right && v_after > shortest;
}

// What is left of a read when it is cut wherever it is likely wrong: the piece of which other reads show most.
template <typename Alignment>
inline std::pair<int32_t, int32_t> confirmed_part(const std::vector<Alignment>& alns, size_t n_alns, int length, const std::vector<ReadBreak>& breaks, const BreakLaw& law) {
    std::pair<int32_t, int32_t> best{0, length};
    int64_t most = -1;
    int32_t from = 0;
    auto piece = [&](int32_t to) {
        std::vector<std::pair<int32_t, int32_t>> shown;
        for (size_t k = 0; k < n_alns; ++k) if (std::min(alns[k].u_end, to) > std::max(alns[k].u_beg, from)) shown.push_back({std::max(alns[k].u_beg, from), std::min(alns[k].u_end, to)});
        std::sort(shown.begin(), shown.end());
        int64_t n = 0;
        int32_t end = from;
        for (const auto& [a, b] : shown) { n += std::max(0, b - std::max(a, end)); end = std::max(end, b); }
        if (n > most) { most = n; best = {from, to}; }
    };
    for (const auto& b : breaks) {
        if (!law.wrong(b)) continue;
        piece(b.first);
        from = b.last;
    }
    if (from > 0) piece(length);
    return best;
}

} // namespace carina::v10
