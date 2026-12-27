#pragma once
// Are two reads from the same place, or from copies of it? What the seeds that they share, or that one of them lacks, say of this.
//
// Of the N reads over a place, those of all its copies and haplotypes together, n have a seed. If a seed is read without an error with
// probability p, any of these reads has it with probability p n / N. A read from the same place and haplotype has it with probability p,
// or, where fewer reads have it than lie over one place of one haplotype, with p n / own: not even all of these have it. So a seed that
// both reads have is worth ln(N / max(n, own)), and one that the other one lacks ln((1 - p min(1, n / own)) / (1 - p n / N)). N is the
// number of reads that have the most frequent seed nearby: so close that no seed between the two could be left out by a difference that
// changes one but not the other. Where reads err alike, those that show the same error are no more from the same place than others: r is the
// probability that n of N reads have the seed because copies differ, by one of three other bases at one of its runs or in length there, and
// not because reads err (SiteLaw). Both ratios become r x + 1 - r. Seeds overlap, and one
// difference changes all those over it: what they say is divided by the number of seeds over a base, as if averaged over all choices of
// seeds side by side. Of seeds so frequent that not all reads that have them are looked up nothing is said.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "length_law.hpp"
#include "site_law.hpp"

namespace carina::v10 {

class SamePlace {
public:
    // The laws of places where reads show different bases, or differ in length, tell r. `read_right`: p. `own`: reads over a place of one
    // haplotype. `seed`: runs of a seed. `around`: runs within which seeds tell how many reads there are.
    void begin(const SiteLaw& bases, const SiteLaw& lengths, double read_right, double own, int seed, int around) {
        bases_ = &bases;
        lengths_ = &lengths;
        p_ = read_right;
        own_ = own;
        seed_ = seed;
        around_ = around;
        seeds_.clear();
    }
    // The seeds of a read from its beginning to its end: where, how many reads have it, and are all of them looked up?
    void add(int32_t at, uint32_t reads, bool all) { seeds_.push_back({at, reads, all, 0}); }
    void finish(int length) {
        const size_t n = seeds_.size();
        before_.assign(n + 1, 0);
        over_ = std::max(1.0, (double)n * (double)seed_ / (double)std::max(1, length));
        for (size_t i = 0; i < n; ++i) {
            before_[i + 1] = before_[i];
            if (!seeds_[i].all) continue;
            uint32_t most = seeds_[i].reads;
            for (size_t j = i; j-- > 0 && seeds_[i].at - seeds_[j].at <= around_; ) most = std::max(most, seeds_[j].reads);
            for (size_t j = i + 1; j < n && seeds_[j].at - seeds_[i].at <= around_; ++j) most = std::max(most, seeds_[j].reads);
            const double have = (double)seeds_[i].reads, all = std::max(own_, (double)most);
            const int others = (int)std::lround(std::min(have, all - have));
            const double r = others > 0 ? copies_differ(others, (int)std::lround(all)) : 0.0;
            const int64_t missing = units(std::log(r * (1.0 - p_ * std::min(1.0, have / own_)) / (1.0 - p_ * have / all) + 1.0 - r));
            seeds_[i].weight = (uint32_t)(units(std::log(r * all / std::max(have, own_) + 1.0 - r)) - missing);
            before_[i + 1] += missing;
        }
    }
    // What the i-th seed adds if the other read has it too.
    uint32_t weight(size_t i) const { return seeds_[i].weight; }
    // What it means if the other read, which lies over [from, to) of this one, has none of the seeds there.
    int64_t none(int32_t from, int32_t to) const {
        auto first = [&](int32_t at) { return (size_t)(std::lower_bound(seeds_.begin(), seeds_.end(), at, [](const Seed& s, int32_t x) { return s.at < x; }) - seeds_.begin()); };
        const size_t i = first(from), j = first(to - seed_ + 1);
        return i < j ? before_[j] - before_[i] : 0;
    }
    // Of every run of the read: is there a seed nearby that more than `once` reads have?
    void repeated(double once, int length, std::vector<uint8_t>& at) const {
        at.assign((size_t)length, 0u);
        for (const Seed& s : seeds_) if ((double)s.reads > once)
            std::fill(at.begin() + std::max(0, s.at - around_), at.begin() + std::min(length, s.at + seed_ + around_), 1u);
    }
    // Such sums in nats.
    double nats(int64_t sum) const { return (double)sum / kUnits / over_; }

private:
    struct Seed { int32_t at; uint32_t reads; bool all; uint32_t weight; };
    static constexpr double kUnits = 4096.0; // of one nat: sums of whole numbers do not depend on their order
    static int64_t units(double nats) { return (int64_t)std::llround(kUnits * nats); }
    double copies_differ(int k, int n) const {
        const double variant = 3.0 * bases_->variants() + LengthLaws::kSteps * lengths_->variants();
        return variant / (variant + 3.0 * bases_->alike(k, n) + LengthLaws::kSteps * lengths_->alike(k, n));
    }
    const SiteLaw* bases_ = nullptr;
    const SiteLaw* lengths_ = nullptr;
    double p_ = 1.0, own_ = 1.0, over_ = 1.0;
    int seed_ = 1, around_ = 0;
    std::vector<Seed> seeds_;
    std::vector<int64_t> before_; // sums of what missing seeds mean
};

} // namespace carina::v10
