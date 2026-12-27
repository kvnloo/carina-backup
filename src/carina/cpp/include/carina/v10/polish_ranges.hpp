#pragma once

#include "carina/common.hpp"
#include "carina/v10/aln_pieces.hpp"

#include <algorithm>
#include <cassert>
#include <array>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace carina::v10::detail {

// A tile-local token index uses all 16 bits. This is a storage partition,
// not an alignment or polish boundary. Coverage bins divide it exactly.
inline constexpr uint32_t kVoteTile = uint32_t{1} << std::numeric_limits<uint16_t>::digits;
inline constexpr uint32_t kCovShift = 4u;
static_assert(kVoteTile % (1u << kCovShift) == 0);

struct ColVote {
    uint16_t base[4];
    uint16_t lost;
    uint16_t run[11]; // the last one: longer
};

struct InsObs {
    uint64_t pos_key;
    uint64_t tok_off;
    uint16_t len;
    uint8_t wq;
    uint16_t first = 0; // within the run before: how many bases of it come first
};

struct LongRunObs {
    uint64_t pos_key;
    uint16_t rl;
    uint8_t wq;
};

struct Insertions {
    std::vector<InsObs> obs;
    std::vector<uint8_t> bases;
    std::vector<uint16_t> runs;

    void append(const Insertions& src) {
        const size_t off = bases.size();
        for (auto x : src.obs) { x.tok_off += off; obs.push_back(x); }
        bases.insert(bases.end(), src.bases.begin(), src.bases.end());
        runs.insert(runs.end(), src.runs.begin(), src.runs.end());
    }
};

// A placement contributes matching draft base AND run throughout [begin,end),
// except at the sparse set of differences. Each difference cancels the default
// before saturation, then votes for the actual observation instead.
struct RangeVotes {
    struct Span { uint16_t first, last; uint8_t weight; }; // inclusive, within tile
    struct Exception { uint16_t pos, run; uint8_t code, weight; };
    enum : uint8_t { deletion = 4, excluded = 5 };
    std::vector<Span> spans;
    std::vector<Exception> exceptions;
    Insertions insertions;
};

using VoteMap = std::unordered_map<size_t, RangeVotes>;

// Traverses one alignment once, never once per memory group. In particular,
// an insertion at the right edge belongs to the following reference token.
template<class Alignment>
inline void route_votes(VoteMap& dst, size_t first_tile,
                        const carina::RLESeq& ref, const carina::RLESeq& read,
                        const Alignment& aln, uint8_t weight, uint32_t max_ins) {
    const int n = (int)ref.bases.size(), m = (int)read.bases.size();
    const int begin = std::max(0, aln.u_beg), end = std::min(n, aln.u_end);
    auto tile = [&](int p) -> RangeVotes& { return dst[first_tile + (uint32_t)p / kVoteTile]; };
    for (int i = begin; i < end; ) {
        const int j = i + std::min(end - i, (int)(kVoteTile - (uint16_t)i));
        tile(i).spans.push_back({(uint16_t)i, (uint16_t)(j - 1), weight});
        i = j;
    }
    if (weight == 0) return; // still counted in raw coverage
    auto replace = [&](int p, uint8_t code, uint16_t run = 0) {
        tile(p).exceptions.push_back({(uint16_t)p, run, code, weight});
    };
    auto insert = [&](int p, int from, int len, uint16_t first) { // before the run p
        if (len > (int)max_ins || p <= 0 || p >= n || from < 2 || from + len + 2 > m) return;
        auto& x = tile(p).insertions;
        x.obs.push_back({(uint32_t)p, x.bases.size(), (uint16_t)len, weight, first});
        for (int k = from; k < from + len; ++k) {
            x.bases.push_back(carina::base2code(read.bases[(size_t)k]));
            x.runs.push_back(read.runs[(size_t)k]);
        }
    };
    // Even exact long runs require the unbinned length and individual weight.
    auto show = [&](int p, char b, int run) { if (run >= 11 || run != (int)ref.runs[(size_t)p] || b != ref.bases[(size_t)p]) replace(p, carina::base2code(b), (uint16_t)std::min(run, 65535)); };
    std::vector<AlnPiece> pieces;
    pieces_of(ref, read, aln, pieces);
    for (const auto& x : pieces) {
        const int len = x.kind == AlnPiece::kSplit ? 1 : x.n;
        const bool at_end = x.v < 2 || x.v + (x.kind == AlnPiece::kSplit ? x.n : 1) + 1 >= m; // of the read
        if (x.kind == AlnPiece::kAdded) { insert(x.u, x.v, x.n, 0u); continue; }
        const auto joined = x.kind == AlnPiece::kJoined ? joined_length(ref, read, x) : std::pair{0, 0};
        for (int k = 0; k < len; ++k) {
            const int i = x.u + k, j = x.v + k;
            if (i < 0 || i >= n) continue;
            if (x.kind == AlnPiece::kLost) replace(i, RangeVotes::deletion);
            else if (x.kind == AlnPiece::kAligned) { if (j < 2 || j + 2 >= m) replace(i, RangeVotes::excluded); else show(i, read.bases[(size_t)j], read.runs[(size_t)j]); }
            else if (at_end) replace(i, RangeVotes::excluded);
            else if (x.kind == AlnPiece::kSplit) show(i, read.bases[(size_t)x.v], split_length(read, x));
            else if (x.replaced || ref.bases[(size_t)i] == read.bases[(size_t)x.v]) show(i, read.bases[(size_t)x.v], k == joined.first ? joined.second : ref.runs[(size_t)i]);
            else replace(i, RangeVotes::deletion);
        }
        if (x.kind == AlnPiece::kSplit && !at_end) insert(x.u + 1, x.v + 1, x.n - 1, read.runs[(size_t)x.v]);
    }
    // The pieces lie side by side from one end of the alignment to the other.
    assert(pieces.empty() || pieces.back().u + (pieces.back().kind == AlnPiece::kAdded ? 0 : pieces.back().kind == AlnPiece::kSplit ? 1 : pieces.back().n) == aln.u_end);
}

// One worker owns a tile. Difference sums fit in int64 even if every read
// votes at every position; no CAS and no dependence on order of arrival.
struct VoteSweep {
    std::vector<ColVote> votes;
    std::vector<int64_t> diff;
    std::vector<uint8_t> raw_cov;
    std::vector<LongRunObs> long_runs;
    Insertions ins;

    static void add(uint16_t& dst, int64_t value) noexcept {
        dst = (uint16_t)std::min<int64_t>(65000, dst + value);
    }

    void reset(size_t n, bool cover) {
        votes.assign(n, {});
        diff.assign(n + 1, 0);
        raw_cov.assign(cover ? (n >> kCovShift) + 1 : 0, 0);
        long_runs.clear();
        ins.obs.clear(); ins.bases.clear(); ins.runs.clear();
    }

    void merge(const RangeVotes& part, const carina::RLESeq& ref, size_t offset) {
        ins.append(part.insertions);
        for (const auto& s : part.spans) {
            diff[s.first] += s.weight;
            diff[(size_t)s.last + 1] -= s.weight;
            if (!raw_cov.empty()) {
                for (uint32_t b = s.first >> kCovShift; b <= (uint32_t)s.last >> kCovShift; ++b)
                    if (raw_cov[b] < 8u) ++raw_cov[b];
            }
        }
        for (const auto& x : part.exceptions) {
            diff[x.pos] -= x.weight;
            diff[(size_t)x.pos + 1] += x.weight;
            auto& v = votes[x.pos];
            if (x.code == RangeVotes::excluded) continue;
            if (x.code == RangeVotes::deletion) {
                add(v.lost, x.weight);
                continue;
            }
            add(v.base[x.code], x.weight);
            const size_t p = offset + x.pos;
            if (x.code != carina::base2code(ref.bases[p])) continue;
            add(v.run[x.run < 11u ? x.run - 1u : 10u], x.weight);
            if (x.run >= 11u) long_runs.push_back({p, std::min<uint16_t>(x.run, 65000), x.weight});
        }
    }

    void sweep(const carina::RLESeq& ref, size_t offset) {
        int64_t here = 0;
        for (size_t k = 0; k < votes.size(); ++k) {
            here += diff[k];
#if defined(__SANITIZE_ADDRESS__) || !defined(__OPTIMIZE__)
            assert(here >= 0);
#endif
            if (here == 0) continue;
            const size_t i = offset + k;
            auto& v = votes[k];
            add(v.base[carina::base2code(ref.bases[i])], here);
            // Long runs are always explicit; respect the histogram bound even
            // when processing an inconsistent upstream alignment.
            add(v.run[std::min<size_t>(ref.runs[i] - 1u, std::size(v.run) - 1u)], here);
        }
    }
};

} // namespace carina::v10::detail
