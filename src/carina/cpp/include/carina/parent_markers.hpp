#pragma once

#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

namespace carina_ext {

// An immutable sorted sequence of (key << 1) | parent_bit.  The high bits
// select a range. A bitmap can prove a miss; a hit always requires equality
// on all remaining bits. Duplicates keep their original lower_bound order.
class ParentMarkers {
    using Word = uint64_t;
    static constexpr unsigned bits = std::numeric_limits<Word>::digits;
    std::vector<Word> data_;
    size_t ranges_ = 0;
    Word mask_ = 0;
    unsigned suffix_ = 0, stride_ = 0, tags_ = 0;

    Word prefix(Word x) const { return suffix_ == bits ? 0 : x >> suffix_; }
    Word tag(Word key) const { return Word(1) << (key & (tags_ - 1)); }
    Word at(size_t i) const {
        const auto* bytes = reinterpret_cast<const unsigned char*>(data_.data() + ranges_ + 1);
        const auto* p = bytes + i * stride_;
        Word value = 0;
        if constexpr (std::endian::native == std::endian::little)
            std::memcpy(&value, p, sizeof(value));
        else
            for (unsigned j = 0; j < stride_; ++j) value |= Word(p[j]) << (8 * j);
        return value & mask_;
    }

public:
    void assign(const std::vector<Word>& sorted) {
        if (sorted.empty()) { *this = {}; return; }
        assert(std::is_sorted(sorted.begin(), sorted.end()));
        const size_t n = sorted.size();
        const unsigned width = std::bit_width(sorted.back() | Word(1));
        // At most one directory byte per key (minimum one range); never
        // put the parent bit in the prefix. Entries are byte addressable.
        const unsigned high = std::min(width - 1, unsigned(std::bit_width(std::max<size_t>(1, n / sizeof(Word))) - 1));
        ranges_ = size_t(1) << high;
        suffix_ = width - high;
        stride_ = (suffix_ + 7) / 8;
        mask_ = ~Word(0) >> (bits - suffix_);
        // Each word stores a start offset; use spare low bits for tags.
        // A power of two permits masking the key instead of dividing it.
        tags_ = std::bit_floor(unsigned(bits - std::bit_width(n)));
        // One terminal offset plus one pad word for a final unaligned load.
        data_.assign(ranges_ + 2 + (n * stride_ + sizeof(Word) - 1) / sizeof(Word), 0);
        auto* p = reinterpret_cast<unsigned char*>(data_.data() + ranges_ + 1);
        size_t i = 0;
        for (size_t g = 0; g < ranges_; ++g) {
            Word head = Word(i) << tags_;
            for (; i < n && prefix(sorted[i]) == g; ++i) {
                head |= tag(sorted[i] >> 1);
                const Word value = sorted[i] & mask_;
                for (unsigned j = 0; j < stride_; ++j) *p++ = static_cast<unsigned char>(value >> (8 * j));
            }
            data_[g] = head;
        }
        data_[ranges_] = Word(n) << tags_;
    }

    unsigned parent(Word key) const {
        const Word x = key << 1, g = prefix(x);
        if (g >= ranges_ || (key >> (bits - 1))) return 0;
        const Word head = data_[g];
        if (!(head & tag(key))) return 0;
        const Word y = x & mask_;
        const size_t end = data_[g + 1] >> tags_;
        size_t lo = head >> tags_, hi = end;
        while (lo < hi) {
            const size_t mid = lo + (hi - lo) / 2;
            if (at(mid) < y) lo = mid + 1;
            else hi = mid;
        }
        if (lo == end) return 0;
        const Word difference = at(lo) ^ y;
        return difference < 2 ? 1 + unsigned(difference) : 0;
    }

    size_t bytes() const { return data_.capacity() * sizeof(Word); }
    std::vector<Word> entries() const {
        std::vector<Word> out;
        for (size_t g = 0; g < ranges_; ++g) {
            const Word high = suffix_ == bits ? 0 : Word(g) << suffix_;
            for (size_t i = data_[g] >> tags_; i < (data_[g + 1] >> tags_); ++i)
                out.push_back(high | at(i));
        }
        return out;
    }
};

} // namespace carina_ext
