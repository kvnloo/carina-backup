#pragma once
// An alignment of runs, read base by base
//
// Reads are compared as runs of equal bases. A read that lost the A of GAG has one run, GG, where there were three: run by run it lacks
// two of them, and in GAGAGA it cannot be told which; the gap goes to the same end of the repeat, whichever base was lost. Many reads
// that each lost another base would then agree that two are missing, though most have every one of them. But the run that such a
// read has instead is as long as the two around the lost base together. So where a gap of an even number of runs is better explained,
// by the lengths of the runs, as the loss of what lies between equal bases, or as its replacement by them, it is read like this; and
// where in a repeat this fits best tells which base it was. The same holds for bases added within a run. And if a single run is
// missing beside one that is longer by as much, its bases were replaced by those of the neighbour.

#include "carina/common.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <string_view>
#include <utility>
#include <vector>

namespace carina::v10 {

struct AlnPiece {
    enum Kind : uint8_t {
        kAligned, // n runs from u on, one by one with those of the read from v on
        kAdded,   // the read has n more runs, from v on, before u
        kLost,    // it lacks n runs from u on
        kJoined,  // it has one run, v, for n of them from u on, some of which are of the same base: every second one, or one of two
        kSplit,   // it has n runs (an odd number) from v on, every second one of the same base, for the one run u
    };
    Kind kind = kAligned;
    bool replaced = false; // kJoined, kSplit: what lies between the equal runs stands in place of other bases; else it was lost, or added
    int32_t u = 0, v = 0, n = 0;
};

namespace detail {

// A gap: B lacks the runs [a, a + n) of A and goes on with b. Before it `before` runs are aligned, behind it `behind`.
struct GapWithin { bool found = false, replaced = false; int32_t shift = 0; };
inline GapWithin gap_within_a_run(const carina::RLESeq& A, const carina::RLESeq& B, int32_t a, int32_t b, int32_t n, int32_t before, int32_t behind) {
    GapWithin g;
    if (n % 2 != 0 || before < 1) return g;
    auto same = [&](int32_t i, int32_t j) { return A.bases[(size_t)i] == A.bases[(size_t)j]; };
    auto agree = [&](int32_t i, int32_t j) { return A.bases[(size_t)i] == B.bases[(size_t)j]; };
    int32_t left = 0, right = 0; // how far the gap can be moved
    while (left + 1 < before && same(a - 1 - left, a + n - 1 - left) && agree(a - 1 - left, b - 1 - left)) ++left;
    while (right < behind && same(a + right, a + n + right) && agree(a + right, b + right)) ++right;
    auto apart = [&](int32_t i, int32_t j) { return std::abs((int)A.runs[(size_t)i] - (int)B.runs[(size_t)j]); };
    int now = 0; // by how much the runs differ in length if the gap is moved by s
    for (int32_t k = -left; k < right; ++k) now += apart(a + n + k, b + k);
    int least = INT32_MAX, least_within = INT32_MAX;
    for (int32_t s = -left; s <= right; ++s) {
        const int32_t x = a + s - 1, y = b + s - 1; // the last run before the gap
        const int own = apart(x, y);
        now += s > -left ? own - apart(a + n + s - 1, y) : own;
        least = std::min(least, now);
        int equal = (int)A.runs[(size_t)x], between = 0;
        bool within = agree(x, y);
        for (int32_t k = 1; k <= n && within; ++k) {
            if (k % 2 != 0) between += A.runs[(size_t)(x + k)];
            else { within = same(x, x + k); equal += A.runs[(size_t)(x + k)]; }
        }
        if (!within) continue;
        const int run = (int)B.runs[(size_t)y], lost = std::abs(run - equal), replaced = std::abs(run - equal - between), with = now - own + std::min(lost, replaced);
        if (with < least_within) { least_within = with; g.shift = s; g.replaced = replaced < lost; }
    }
    g.found = least_within < least;
    return g;
}

} // namespace detail

// The pieces of an alignment of T with a read R (u_beg, v_beg, cigar: length << 2 | 0 aligned, 1 added in R, 2 lost).
template <class Alignment>
inline void pieces_of(const carina::RLESeq& T, const carina::RLESeq& R, const Alignment& aln, std::vector<AlnPiece>& out) {
    out.clear();
    int32_t u = aln.u_beg, v = aln.v_beg, moved = 0; // `moved`: aligned runs that a gap has given to the next piece (or taken from it)
    auto add = [&](AlnPiece::Kind kind, int32_t n) {
        if (n <= 0) return;
        if (kind == AlnPiece::kAligned && !out.empty() && out.back().kind == kind && out.back().u + out.back().n == u && out.back().v + out.back().n == v) out.back().n += n;
        else out.push_back({kind, false, u, v, n});
        if (kind != AlnPiece::kAdded) u += n;
        if (kind != AlnPiece::kLost) v += n;
    };
    const auto lu = (int32_t)T.bases.size(), lv = (int32_t)R.bases.size();
    for (size_t i = 0; i < aln.cigar.size(); ++i) {
        const uint32_t op = aln.cigar[i] & 3u;
        const auto n = (int32_t)(aln.cigar[i] >> 2);
        if (op == 0u) { add(AlnPiece::kAligned, n + moved); moved = 0; continue; }
        const int32_t before = out.empty() || out.back().kind != AlnPiece::kAligned ? 0 : out.back().n;
        const int32_t behind = i + 1 < aln.cigar.size() && (aln.cigar[i + 1] & 3u) == 0u ? (int32_t)(aln.cigar[i + 1] >> 2) : 0;
        const bool lost = op != 1u, inside = u - before >= 0 && v - before >= 0 && u + (lost ? n : 0) + behind <= lu && v + (lost ? 0 : n) + behind <= lv;
        const auto g = !inside ? detail::GapWithin{} : lost ? detail::gap_within_a_run(T, R, u, v, n, before, behind) : detail::gap_within_a_run(R, T, v, u, n, before, behind);
        if (!g.found && lost && n == 1 && inside) { // is a neighbour longer by what is missing?
            auto better = [&](int32_t x, int32_t y) { const int more = (int)R.runs[(size_t)y] - (int)T.runs[(size_t)x]; return T.bases[(size_t)x] == R.bases[(size_t)y] ? std::abs(more) - std::abs(more - (int)T.runs[(size_t)u]) : 0; };
            const int by_last = before > 0 ? better(u - 1, v - 1) : 0, by_next = behind > 0 ? better(u + 1, v) : 0;
            if (std::max(by_last, by_next) > 0) {
                const int32_t back = by_last >= by_next ? 1 : 0;
                if (back > 0) { if (--out.back().n == 0) out.pop_back(); }
                out.push_back({AlnPiece::kJoined, true, u - back, v - back, 2});
                u += 2 - back;
                v += 1 - back;
                moved = back - 1;
                continue;
            }
        }
        if (!g.found) { add(lost ? AlnPiece::kLost : AlnPiece::kAdded, n); continue; }
        const int32_t back = 1 - g.shift; // runs that the last piece gives away: the one before the gap is part of the new piece
        out.back().n -= back;
        if (out.back().n == 0) out.pop_back();
        u -= back;
        v -= back;
        out.push_back({lost ? AlnPiece::kJoined : AlnPiece::kSplit, g.replaced, u, v, n + 1});
        u += lost ? n + 1 : 1;
        v += lost ? 1 : n + 1;
        moved = -g.shift;
        if (behind == 0) { add(AlnPiece::kAligned, moved); moved = 0; }
    }
}

// The lengths that a read shows for equal runs that it has as one (kJoined): each as it is, but for the longest, on which the
// difference falls. Returns the index of that one in the piece, and its length.
inline std::pair<int32_t, int32_t> joined_length(const carina::RLESeq& T, const carina::RLESeq& R, const AlnPiece& p) {
    int32_t longest = -1, rest = R.runs[(size_t)p.v];
    for (int32_t k = 0; k < p.n; ++k) {
        const bool equal = T.bases[(size_t)(p.u + k)] == R.bases[(size_t)p.v];
        if (equal || p.replaced) rest -= T.runs[(size_t)(p.u + k)];
        if (equal && (longest < 0 || T.runs[(size_t)(p.u + k)] > T.runs[(size_t)(p.u + longest)])) longest = k;
    }
    return {longest, std::max(1, (int32_t)T.runs[(size_t)(p.u + longest)] + rest)};
}
// The length that a read shows for a run within which it has other bases (kSplit).
inline int32_t split_length(const carina::RLESeq& R, const AlnPiece& p) {
    int32_t sum = 0;
    for (int32_t k = 0; k < p.n; ++k) if (k % 2 == 0 || p.replaced) sum += R.runs[(size_t)(p.v + k)];
    return sum;
}

// How many bases have to be lost, gained or changed to make one short sequence the other.
inline int32_t edits(std::string_view a, std::string_view b, std::vector<int32_t>& row) {
    row.resize(b.size() + 1);
    std::iota(row.begin(), row.end(), 0);
    for (size_t i = 0; i < a.size(); ++i) {
        int32_t before = row[0]++;
        for (size_t j = 0; j < b.size(); ++j) {
            const int32_t x = std::min({before + (a[i] != b[j]), row[j] + 1, row[j + 1] + 1});
            before = row[j + 1];
            row[j + 1] = x;
        }
    }
    return row.back();
}

// Of several versions of a sequence, each shown by some reads, the one from which all of them differ least: how many bases differ in
// all, then how many reads show it, then the first one. `sequence(i)`, `weight(i)`: of version i; `distance`: edits between two.
template <class Sequence, class Weight, class Distance>
inline size_t central_version(size_t n, const Sequence& sequence, const Weight& weight, Distance&& distance) {
    size_t best = 0;
    double least = HUGE_VAL;
    for (size_t a = 0; a < n; ++a) {
        double sum = 0.0;
        for (size_t b = 0; b < n && sum <= least; ++b) if (b != a) sum += (double)distance(sequence(a), sequence(b)) * (double)weight(b);
        if (sum < least || (sum == least && weight(a) > weight(best))) { best = a; least = sum; }
    }
    return best;
}

} // namespace carina::v10
