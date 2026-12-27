#pragma once

#include "carina/common.hpp"
#include "carina/v10/types.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace carina {

// The contigs of a diploid genome as two sets, where nothing is known of their phase: of two that share sequence each set has one, and
// both have what there is only one of. They share it if 15 % of the 31-mers of the shorter one (a sample of one in 64) are in the other.
inline std::array<std::vector<v10::ContigRecord>, 2> split_alleles(const std::vector<v10::ContigRecord>& contigs) {
    constexpr int k = 31;
    constexpr uint64_t mask = (1ULL << (2 * k)) - 1ULL;
    const size_t n = contigs.size();
    std::vector<std::vector<uint64_t>> words(n);
    for (size_t i = 0; i < n; ++i) {
        uint64_t forward = 0, back = 0;
        int run = 0;
        for (const char ch : contigs[i].seq) {
            if (ch == 'N') { run = 0; continue; }
            const uint64_t c = base2code(ch);
            forward = ((forward << 2) | c) & mask;
            back = (back >> 2) | ((3ULL - c) << (2 * (k - 1)));
            if (++run >= k && (splitmix64(std::min(forward, back)) & 63ULL) == 0ULL) words[i].push_back(std::min(forward, back));
        }
        std::sort(words[i].begin(), words[i].end());
        words[i].erase(std::unique(words[i].begin(), words[i].end()), words[i].end());
    }
    std::vector<std::vector<size_t>> alike(n);
    for (size_t i = 0; i < n; ++i) for (size_t j = i + 1; j < n; ++j) {
        size_t both = 0;
        for (auto a = words[i].begin(), b = words[j].begin(); a != words[i].end() && b != words[j].end(); ) {
            if (*a == *b) { ++both; ++a; ++b; }
            else if (*a < *b) ++a;
            else ++b;
        }
        if (both > 0 && (double)both >= 0.15 * (double)std::min(words[i].size(), words[j].size())) { alike[i].push_back(j); alike[j].push_back(i); }
    }
    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return contigs[a].seq.size() > contigs[b].seq.size(); });
    std::vector<int> in(n, -1); // the set, or 2: both
    for (const size_t i : order) {
        std::array<int, 3> of{};
        for (const size_t j : alike[i]) if (in[j] >= 0) ++of[(size_t)in[j]];
        in[i] = alike[i].empty() ? 2 : of[0] > of[1] ? 1 : 0;
    }
    std::array<std::vector<v10::ContigRecord>, 2> out;
    for (size_t i = 0; i < n; ++i) for (int h = 0; h < 2; ++h) if (in[i] == h || in[i] == 2) {
        out[(size_t)h].push_back(contigs[i]);
        out[(size_t)h].back().name += std::string(h == 0 ? "_hap1" : "_hap2") + (in[i] == 2 ? "_hom" : "");
    }
    return out;
}

} // namespace carina
