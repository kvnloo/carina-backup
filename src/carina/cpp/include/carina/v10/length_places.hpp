#pragma once
// Places at which reads differ in length.
//
// Where sequence is repeated, an alignment can put one and the same difference in length at any place within the repeat, or at several: all
// that can be put at one place counts together. What two reads are compared by is how many runs longer or shorter they are there. Reads of
// one copy err by a unit of the repeat, or two. So it is a step in the lengths that can tell copies apart: reads that are longer by so much
// or more against all others. The greater the step, and the shorter the repeat, the rarer it is that errors make one.

#include <algorithm>
#include <array>
#include <bit>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "carina/v10/alignment.hpp"
#include "carina/common.hpp"
#include "length_law.hpp"

namespace carina::v10 {

class LengthPlaces {
public:
    static constexpr int kRepeats = LengthLaws::kRepeats;
    static constexpr int kSteps = LengthLaws::kSteps;
    struct Place {
        int32_t from = 0, to = 0; // the runs within which the difference can be put
        int32_t reads = 0;        // that lie over these, the read itself among them
        uint8_t repeat = 0;
        size_t beg = 0, end = 0;  // the reads that differ from it, in `differ`
    };
    struct Read { int32_t id, longer; }; // than the read all are compared with, by so many runs
    std::vector<Place> places;           // from the beginning of the read to its end
    std::vector<Read> differ;

    static uint8_t kind(int step) { return (uint8_t)(1 + step); } // greater steps are rarer
    bool covers(size_t read, const Place& p) const { return over_[read].first <= p.from && p.to <= over_[read].second; }

    // Where do `n` reads aligned with u differ from it in length, but for `margin` runs at the ends of the alignments? Places at which
    // fewer than `least` reads do are left out.
    template <class Skip>
    void find(const carina::RLESeq& u, const std::vector<carina_ext::FastAln>& alns, const std::vector<carina::RLESeq>& others, int n, int margin, size_t least, const Skip& skip) {
        const char* const ub = u.bases.data();
        const int Lu = (int)u.bases.size();
        gaps_.clear();
        over_.assign((size_t)n, {INT32_MAX, INT32_MIN});
        begun_.assign((size_t)Lu + 1, 0);
        ended_.assign((size_t)Lu + 1, 0);
        shortest_ = INT32_MAX;
        for (int r = 0; r < n; ++r) {
            const auto& a = alns[(size_t)r];
            const int first = a.u_beg + margin, last = a.u_end - margin;
            if (skip(a) || first >= last) continue;
            over_[(size_t)r] = {first, last};
            ++begun_[(size_t)first];
            ++ended_[(size_t)last];
            shortest_ = std::min(shortest_, last - first);
            const char* const vb = others[(size_t)r].bases.data();
            const int Lv = (int)others[(size_t)r].bases.size();
            int cu = a.u_beg, cv = a.v_beg;
            for (const uint32_t c : a.cigar) {
                const uint32_t op = c & 3u;
                const int len = (int)(c >> 2);
                if (op == 0u) { cu += len; cv += len; continue; }
                int left = 0, right = 0;
                if (op == 2u) { // the other read lacks these
                    while (cu - left > 0 && ub[cu - 1 - left] == ub[cu + len - 1 - left]) ++left;
                    while (cu + len + right < Lu && ub[cu + right] == ub[cu + len + right]) ++right;
                    gaps_.push_back({cu - left, cu + len + right, -len, r});
                    cu += len;
                } else {
                    while (cu - left > 0 && cv + len - left > 0 && ub[cu - 1 - left] == vb[cv + len - 1 - left]) ++left;
                    while (cu + right < Lu && cv + right < Lv && ub[cu + right] == vb[cv + right]) ++right;
                    gaps_.push_back({cu - left, cu + right, len, r});
                    cv += len;
                }
                if (gaps_.back().from < first || gaps_.back().to > last) gaps_.pop_back();
            }
        }
        for (int t = 0; t < Lu; ++t) begun_[(size_t)t + 1] += begun_[(size_t)t]; // reads that begin there or before
        for (int t = Lu; t > 0; --t) ended_[(size_t)t - 1] += ended_[(size_t)t]; // and that end there or after
        find_repeats(u.bases);
        put_together(Lu, n, least);
    }

    // The steps in the lengths at a place, `visit(step, least, reads)`: so many reads are longer than the read itself by `least` runs or
    // more, and all others lack as many of these as the class of the step says.
    template <class Visit>
    void steps(const Place& p, const Visit& visit) {
        lengths_.clear();
        for (size_t i = p.beg; i < p.end; ++i) lengths_.push_back(differ[i].longer);
        lengths_.push_back(0); // of the read itself and all those like it
        std::sort(lengths_.begin(), lengths_.end());
        const int alike = p.reads - (int)(p.end - p.beg);
        int above = p.reads;
        for (size_t i = 0; i + 1 < lengths_.size(); ++i) {
            above -= lengths_[i] == 0 ? alike : 1;
            if (lengths_[i + 1] > lengths_[i]) visit(std::min((int)std::bit_width((uint32_t)(lengths_[i + 1] - lengths_[i])) - 1, kSteps - 1), lengths_[i + 1], above);
        }
    }

    // What is seen at all places of the read, for the laws of errors. A repeat is one place. `repeated`: of every run, whether the genome
    // has copies of it elsewhere.
    void count(int min_reads, const std::vector<uint8_t>& repeated, std::array<SiteCounts, kRepeats>& seen) {
        std::array<std::map<std::pair<bool, int>, int64_t>, kRepeats> alike; // by reads over a place: steps that none of them makes
        const int Lu = (int)repeat_.size();
        for (int t = 0; t < Lu; ++t) {
            const int reads = reads_over(t, t + 1);
            if (reads < min_reads || (t > 0 && repeat_[(size_t)t] > 0 && repeat_[(size_t)t] == repeat_[(size_t)t - 1])) continue;
            const size_t r = repeat_class(repeat_[(size_t)t]);
            seen[r].repeated = repeated[(size_t)t] != 0u;
            alike[r][{seen[r].repeated, reads}] += kSteps;
            for (int s = 0; s < kSteps; ++s) seen[r].see_chances(kind(s), 1);
        }
        for (const Place& p : places) if (p.reads >= min_reads) steps(p, [&](int, int32_t, int above) {
            seen[p.repeat].repeated = repeated[(size_t)std::min(p.from, Lu - 1)] != 0u;
            seen[p.repeat].see(std::min(above, p.reads - above), p.reads);
            --alike[p.repeat][{seen[p.repeat].repeated, p.reads}];
        });
        for (size_t r = 0; r < kRepeats; ++r) for (const auto& [at, times] : alike[r]) if (times > 0) {
            seen[r].repeated = at.first;
            seen[r].see(0, at.second, (uint64_t)times);
        }
    }

private:
    struct Gap { int32_t from, to, size, read; };
    std::vector<Gap> gaps_, sorted_;
    std::vector<std::pair<int32_t, int32_t>> over_; // the runs that every read lies over, but for the margin
    std::vector<int32_t> begun_, ended_;            // up to every run, and from it on
    int32_t shortest_ = 0;
    std::vector<int32_t> repeat_;                   // of every run: how long the tandem repeat is in which it lies, 0: in none
    std::vector<int32_t> first_, reach_, lengths_;
    std::vector<std::pair<int32_t, int32_t>> alike_; // gaps at the same runs: the first, and how many
    std::vector<uint8_t> used_;

    static uint8_t repeat_class(int32_t runs) { return runs < 8 ? 0u : (uint8_t)std::min(std::bit_width((uint32_t)runs) - 3, kRepeats - 1); }

    // Reads that lie over the runs [from, to), the read itself among them.
    int reads_over(int32_t from, int32_t to) const {
        const int all = begun_.back();
        int n = 1 + begun_[(size_t)from] + ended_[(size_t)to] - all;
        if (to - from > shortest_) for (const auto& [first, last] : over_) n += first > from && last < to && first < last;
        return n;
    }

    // Tandem repeats of 8 runs or more: a unit of up to six runs, twice or more.
    void find_repeats(const std::string& s) {
        const int n = (int)s.size();
        repeat_.assign((size_t)n, 0);
        for (int unit = 2; unit <= 6; ++unit) for (int i = unit, j = i; i < n; i = j + 1) {
            for (j = i; j < n && s[(size_t)j] == s[(size_t)(j - unit)]; ++j) {}
            const int beg = i - unit, runs = j - beg;
            if (runs >= std::max(8, 2 * unit)) for (int t = beg; t < j; ++t) repeat_[(size_t)t] = std::max(repeat_[(size_t)t], runs);
        }
    }

    // Gaps that most reads have at the same runs come first, and take along all others that touch these.
    void put_together(int Lu, int n, size_t least) {
        places.clear();
        differ.clear();
        first_.assign((size_t)Lu + 2, 0); // sorted by where they begin, and end
        for (const Gap& g : gaps_) ++first_[(size_t)g.from + 1];
        for (int t = 0; t <= Lu; ++t) first_[(size_t)t + 1] += first_[(size_t)t];
        sorted_.resize(gaps_.size());
        for (const Gap& g : gaps_) sorted_[(size_t)first_[(size_t)g.from]++] = g;
        const int32_t all = (int32_t)sorted_.size();
        reach_.resize((size_t)all);
        used_.assign((size_t)all, 0u);
        alike_.clear();
        for (int32_t i = 0, j = 0; i < all; i = j) {
            for (j = i; j < all && sorted_[(size_t)j].from == sorted_[(size_t)i].from; ++j) {}
            if (j - i > 1) std::stable_sort(sorted_.begin() + i, sorted_.begin() + j, [](const Gap& a, const Gap& b) { return a.to < b.to; });
            for (int32_t k = i; k < j; ++k) {
                reach_[(size_t)k] = std::max(sorted_[(size_t)k].to, k > 0 ? reach_[(size_t)k - 1] : INT32_MIN);
                if (k > i && sorted_[(size_t)k].to == sorted_[(size_t)k - 1].to) ++alike_.back().second;
                else alike_.push_back({k, 1});
            }
        }
        std::stable_sort(alike_.begin(), alike_.end(), [](const auto& a, const auto& b) { return a.second > b.second; });
        for (const auto& [i, count] : alike_) {
            if (used_[(size_t)i]) continue;
            const int32_t from = sorted_[(size_t)i].from, to = sorted_[(size_t)i].to;
            Place p{from, to, 0, 0u, differ.size(), 0};
            auto take = [&](int32_t k) {
                const Gap& g = sorted_[(size_t)k];
                if (used_[(size_t)k] || g.to < from) return;
                used_[(size_t)k] = 1u;
                if (over_[(size_t)g.read].first <= from && to <= over_[(size_t)g.read].second) differ.push_back({g.read, g.size});
            };
            for (int32_t k = i; k-- > 0 && reach_[(size_t)k] >= from; ) take(k);
            for (int32_t k = i; k < all && sorted_[(size_t)k].from <= to; ++k) take(k);
            std::sort(differ.begin() + (ptrdiff_t)p.beg, differ.end(), [](const Read& a, const Read& b) { return a.id < b.id; });
            size_t out = p.beg;
            for (size_t k = p.beg, e = k; k < differ.size(); k = e) {
                Read sum{differ[k].id, 0};
                for (e = k; e < differ.size() && differ[e].id == sum.id; ++e) sum.longer += differ[e].longer;
                if (sum.longer != 0) differ[out++] = sum;
            }
            if (out - p.beg < least) out = p.beg;
            differ.resize(out);
            if (out == p.beg) continue;
            p.end = out;
            p.reads = reads_over(from, to);
            int32_t longest = 0;
            for (int32_t t = std::max(0, from - 1); t <= to && t < Lu; ++t) longest = std::max(longest, repeat_[(size_t)t]);
            p.repeat = repeat_class(longest);
            places.push_back(p);
        }
        (void)n;
        std::sort(places.begin(), places.end(), [](const Place& a, const Place& b) { return a.from != b.from ? a.from < b.from : a.beg < b.beg; });
    }
};

} // namespace carina::v10
