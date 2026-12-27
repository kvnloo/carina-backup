#pragma once

#include <algorithm>
#include <bit>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string_view>
#include <vector>

namespace carina::v10::detail {

// Levenshtein distance. Furthest-reaching diagonals need O(n + d^2) steps, columns of 64 cells at a time O(n m / 64)
// whatever the distance is. The first way is given up once it has cost as much as the second one would.
class EditDistance {
public:
    int operator()(std::string_view a, std::string_view b) {
        const int64_t n = (int64_t)a.size(), m = (int64_t)b.size();
        const int64_t columns = (n + 63) / 64 * m;
        const int64_t diff = std::abs(n - m);
        if (diff * diff <= columns) {
            const int d = by_diagonals(a, b, columns);
            if (d >= 0) return d;
        }
        return by_columns(a, b);
    }

    void prepare(std::string_view a) {
        prep_a_ = a;
        const size_t n = a.size(), W = (n + 63) / 64;
        prep_W_ = W;
        prep_dna_ = true;
        for (const char c : a) {
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N') { prep_dna_ = false; break; }
        }
        if (n == 0) return;
        const size_t alpha = prep_dna_ ? 5 : 256;
        prep_same_.assign(alpha * W, 0ULL);
        if (prep_dna_) {
            for (size_t i = 0; i < n; ++i) prep_same_[dna5(a[i]) * W + (i >> 6)] |= 1ULL << (i & 63);
        } else {
            for (size_t i = 0; i < n; ++i) prep_same_[(size_t)(uint8_t)a[i] * W + (i >> 6)] |= 1ULL << (i & 63);
        }
    }

    int against_prepared(std::string_view b) {
        const int64_t n = (int64_t)prep_a_.size(), m = (int64_t)b.size();
        if (n == 0) return (int)m;
        if (m == 0) return (int)n;
        const int64_t columns = (int64_t)prep_W_ * m;
        const int64_t diff = std::abs(n - m);
        if (diff * diff <= columns / 2) {
            const int d = by_diagonals(prep_a_, b, columns / 2);
            if (d >= 0) return d;
        }
        return by_columns_with(prep_a_.size(), prep_W_, prep_same_, prep_dna_, b);
    }

    // -1 if the distance is not found within `steps` diagonals.
    int by_diagonals(std::string_view a, std::string_view b, int64_t steps) {
        const int n = (int)a.size(), m = (int)b.size();
        reach_.assign((size_t)(n + m + 3), -2); // furthest position in a on the diagonal k = position in b - position in a
        int* const at = reach_.data() + n + 1;
        for (int e = 0; ; ++e) {
            const int lo = std::max(-e, -n), hi = std::min(e, m);
            steps -= hi - lo + 1;
            if (steps < 0 && e > 0) return -1;
            int left = -2; // the diagonal before, one edit ago
            for (int k = lo; k <= hi; ++k) {
                const int was = at[k];
                int i = e == 0 ? 0 : std::max({left, was + 1, at[k + 1] + 1}); // one more base of b, a substitution, one more base of a
                left = was;
                i = std::min({i, n, m - k});
                if (i < 0 || i + k < 0) { at[k] = -2; continue; }
                i = slide(a, b, i, i + k);
                if (i == n && i + k == m) return e;
                at[k] = i;
            }
        }
    }

    // Bit-vectors of vertical differences (Myers 1999, Hyyro 2003), from end to end.
    int by_columns(std::string_view a, std::string_view b) {
        const size_t n = a.size(), W = (n + 63) / 64;
        if (n == 0) return (int)b.size();
        bool dna = true;
        for (const char c : a) {
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N') { dna = false; break; }
        }
        if (dna) {
            same_.assign(5 * W, 0ULL);
            for (size_t i = 0; i < n; ++i) same_[dna5(a[i]) * W + (i >> 6)] |= 1ULL << (i & 63);
        } else {
            same_.assign(256 * W, 0ULL);
            for (size_t i = 0; i < n; ++i) same_[(size_t)(uint8_t)a[i] * W + (i >> 6)] |= 1ULL << (i & 63);
        }
        return by_columns_with(n, W, same_, dna, b);
    }

private:
    static inline size_t dna5(char c) noexcept {
        switch (c) {
            case 'A': return 0;
            case 'C': return 1;
            case 'G': return 2;
            case 'T': return 3;
            case 'N': return 4;
            default: return 5;
        }
    }

    int by_columns_with(size_t n, size_t W, const std::vector<uint64_t>& tbl, bool dna, std::string_view b) {
        up_.assign(W, ~0ULL);
        down_.assign(W, 0ULL);
        zero_.assign(W, 0ULL);
        const uint64_t last = 1ULL << ((n - 1) & 63);
        int d = (int)n;
        for (const char c : b) {
            const uint64_t* eq;
            if (dna) {
                const size_t id = dna5(c);
                eq = id < 5 ? tbl.data() + id * W : zero_.data();
            } else {
                eq = tbl.data() + (size_t)(uint8_t)c * W;
            }
            uint64_t up_in = 1ULL, down_in = 0ULL;
            for (size_t w = 0; w < W; ++w) {
                const uint64_t pv = up_[w], mv = down_[w], e = eq[w] | down_in;
                const uint64_t xv = eq[w] | mv, xh = (((e & pv) + pv) ^ pv) | e;
                uint64_t ph = mv | ~(xh | pv), mh = pv & xh;
                if (w + 1 == W) d += (ph & last ? 1 : 0) - (mh & last ? 1 : 0);
                const uint64_t up_out = ph >> 63, down_out = mh >> 63;
                ph = (ph << 1) | up_in;
                mh = (mh << 1) | down_in;
                up_[w] = mh | ~(xv | ph);
                down_[w] = ph & xv;
                up_in = up_out;
                down_in = down_out;
            }
        }
        return d;
    }

    std::vector<int> reach_;
    std::vector<uint64_t> same_, prep_same_, up_, down_, zero_;
    std::string_view prep_a_;
    size_t prep_W_ = 0;
    bool prep_dna_ = true;

    static int slide(std::string_view a, std::string_view b, int i, int j) {
        const int n = (int)a.size(), m = (int)b.size();
        while (i + 8 <= n && j + 8 <= m) {
            uint64_t x, y;
            std::memcpy(&x, a.data() + i, 8);
            std::memcpy(&y, b.data() + j, 8);
            if (x != y) {
                if constexpr (std::endian::native == std::endian::little) {
                    return i + (std::countr_zero(x ^ y) >> 3);
                } else {
                    return i + (std::countl_zero(x ^ y) >> 3);
                }
            }
            i += 8; j += 8;
        }
        while (i < n && j < m && a[(size_t)i] == b[(size_t)j]) { ++i; ++j; }
        return i;
    }
};

// The path of the fewest edits from end to end: 64 cells of a row at a time (as in edit_band.hpp), within the band that holds all
// such paths. Of several the one whose gaps lie farthest to the left. Of a large table only every so many rows are kept, from which
// those in between are computed again.
class EditPath {
public:
    enum Step { kBoth, kLost, kGained }; // a base of each, one that only the first sequence has, or only the second

    explicit EditPath(size_t at_once = size_t{1} << 20) : at_once_(at_once) {} // words of a table that is kept whole

    // Calls visit(step) from the ends to the beginnings, for sequences that differ by `apart` edits.
    template <typename Visit>
    void backwards(std::string_view a, std::string_view b, int64_t apart, const Visit& visit) {
        const auto n = (int64_t)a.size(), m = (int64_t)b.size();
        const int64_t longer = m - n, spare = (apart - std::abs(longer)) / 2; // so many bases can be lost and gained in turn
        a_ = a;
        m_ = m;
        below_ = std::min<int64_t>(0, longer) - spare;
        above_ = std::max<int64_t>(0, longer) + spare;
        words_ = (m + 63) / 64;
        stride_ = std::min(words_, (above_ - below_ + 64) / 64 + 1);
        same_.assign((size_t)words_, 0ULL); // of letters that b lacks
        line_.fill(0);
        for (int64_t j = 0; j < m; ++j) {
            auto& line = line_[(uint8_t)b[(size_t)j]];
            if (line == 0) { line = same_.size(); same_.resize(same_.size() + (size_t)words_, 0ULL); }
            same_[line + (size_t)(j / 64)] |= 1ULL << (j % 64);
        }
        across_.assign((size_t)words_, {~0ULL, 0ULL});
        int64_t every = n;
        if ((uint64_t)(n * stride_) > at_once_) while (every * every > 4 * n) every /= 2;
        kept_.clear();
        for (int64_t i = 0; i + every < n; i += every) {
            kept_.insert(kept_.end(), across_.begin(), across_.end());
            rows(i, i + every, nullptr);
        }
        table_.resize((size_t)(every * stride_));
        int64_t i = n, j = m;
        for (int64_t beg = n == 0 ? 0 : (n - 1) / every * every; i > 0; beg -= every) {
            if (i < n) std::copy_n(kept_.begin() + (std::ptrdiff_t)(beg / every * words_), words_, across_.begin());
            rows(beg, i, table_.data());
            while (i > beg) {
                Step step = kLost;
                if (j > 0) {
                    const auto& way = table_[(size_t)((i - beg - 1) * stride_ + (j - 1) / 64 - first(i) / 64)];
                    const uint64_t bit = 1ULL << ((j - 1) % 64);
                    step = way.up & bit ? kLost : way.down & bit ? kGained : kBoth;
                }
                i -= step != kGained;
                j -= step != kLost;
                visit(step);
            }
        }
        for (; j > 0; --j) visit(kGained);
    }

private:
    struct Signs { uint64_t up, down; }; // differences of +1 and of -1; in the table: come from above, or from the left

    size_t at_once_;
    std::string_view a_;
    int64_t m_ = 0, below_ = 0, above_ = 0, words_ = 0, stride_ = 0;
    std::array<size_t, 256> line_{};
    std::vector<uint64_t> same_;
    std::vector<Signs> across_, kept_, table_; // between neighbours of the present row; of rows kept; the way to every cell

    int64_t first(int64_t i) const { return std::max<int64_t>(0, i + below_ - 1); }

    // Rows (from, to] from the differences along row `from`.
    void rows(int64_t from, int64_t to, Signs* table) {
        for (int64_t i = from + 1; i <= to; ++i) {
            const int64_t lo = first(i), hi = std::min(m_, i + above_);
            const uint64_t* const same = same_.data() + line_[(uint8_t)a_[(size_t)i - 1]];
            uint64_t up_in = 1ULL, down_in = 0ULL; // what lies outside the band cannot be better
            for (int64_t w = lo / 64; w * 64 < hi; ++w) {
                const uint64_t in = (w == lo / 64 ? ~0ULL << (lo % 64) : ~0ULL) & (hi - w * 64 < 64 ? ~(~0ULL << (hi - w * 64)) : ~0ULL);
                const uint64_t eq = same[w] & in, hp = across_[(size_t)w].up & in, hn = across_[(size_t)w].down & in, g = eq | hn | down_in;
                const uint64_t z = g | (((g & hp) + hp) ^ hp), vn = z & hp, vp = hn | ~(z | hp), left_n = (vn << 1) | down_in, left_p = (vp << 1) | up_in;
                if (table) table[w - lo / 64] = {hn & ~eq, left_n & ~(eq | hn)};
                across_[(size_t)w] = {left_n | ~(z | left_p) | ~in, z & left_p & in};
                up_in = vp >> 63;
                down_in = vn >> 63;
            }
            if (table) table += stride_;
        }
    }
};

} // namespace carina::v10::detail
