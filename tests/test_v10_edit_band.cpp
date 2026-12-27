// Check every valid traceback cell against ordinary score DP, including cells
// that are visited but never taken by the final traceback. Also check ends and
// CIGAR output at the two call sites, in both directions and on reused scratch.
#include "carina/v10/hap_ec.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
namespace band = carina::v10::edit_band;

struct Grid {
    std::vector<int> previous, current;
    std::vector<std::uint8_t> directions;
    int stride = 0;

    int direction(int i, int j) const {
        return directions[std::size_t(i) * stride + j];
    }

    band::Endpoint score(const std::string& a, const std::string& b, int half,
                         bool extend, bool reverse, int drop) {
        constexpr int missing = -1000000000;
        const int m = int(a.size()), n = int(b.size());
        stride = n + 1;
        previous.resize(stride);
        current.resize(stride);
        directions.resize(std::size_t(m + 1) * stride);
        auto set = [&](int i, int j, int d) {
            directions[std::size_t(i) * stride + j] = std::uint8_t(d);
        };
        band::Endpoint result{};
        for (int j = 0; j <= std::min(n, half); ++j) {
            previous[j] = -5 * j;
            set(0, j, 2);
        }
        for (int i = 1; i <= m; ++i) {
            result.rows = i;
            if (i <= half) {
                current[0] = -5 * i;
                set(i, 0, 1);
            }
            int best = missing;
            for (int j = std::max(1, i - half); j <= std::min(n, i + half); ++j) {
                const bool same = a[reverse ? m - i : i - 1] == b[reverse ? n - j : j - 1];
                const int diag = previous[j - 1] + (same ? 2 : -4);
                const int up = j <= i - 1 + half ? previous[j] - 5 : missing;
                const int left = j - 1 >= i - half ? current[j - 1] - 5 : missing;
                current[j] = std::max({diag, up, left});
                set(i, j, current[j] == diag ? 0 : current[j] == up ? 1 : 2);
                if (extend && current[j] >= result.score) result = {i, j, i, current[j]};
                best = std::max(best, current[j]);
            }
            if (extend && best < result.score - drop) break;
            previous.swap(current);
        }
        if (!extend) { result.i = m; result.j = n; }
        return result;
    }
};

std::uint64_t cases, cells, stopped, traced;

[[noreturn]] void mismatch(const char* what, int i, int j) {
    std::cerr << "alignment mismatch: " << what << " in case " << cases
              << " at (" << i << ", " << j << ")\n";
    std::exit(1);
}

void check(const std::string& a, const std::string& b, int half, bool reverse, int drop) {
    static band::Scratch scratch;
    static Grid grid;
    const int m = int(a.size()), n = int(b.size());
    for (bool extend : {false, true}) {
        if (!extend && std::abs(m - n) > half) continue;
        ++cases;
        const auto x = grid.score(a, b, half, extend, reverse, drop);
        const auto y = extend
            ? band::fill<true>(a.data(), m, b.data(), n, half, reverse, drop, scratch)
            : band::fill<false>(a.data(), m, b.data(), n, half, reverse, drop, scratch);
        if (x.i != y.i || x.j != y.j || x.rows != y.rows || x.score != y.score)
            mismatch("endpoint", x.i, x.j);
        if (extend && x.rows < m) ++stopped;
        if (extend) {
            auto& t = scratch.extension;
            const auto z = t.run(a.data(), m, b.data(), n, half, reverse, drop);
            if (x.i != z.i || x.j != z.j || x.rows != z.rows || x.score != z.score) {
                mismatch("frontier", x.i, x.j);
            }
            for (int i = x.i, j = x.j; i || j;) {
                const bool same = i && j && a[reverse ? m - i : i - 1] == b[reverse ? n - j : j - 1];
                const auto dir = t.step(i, j, same);
                if (dir != grid.direction(i, j)) mismatch("frontier move", i, j);
                i -= int(dir != 2); j -= int(dir != 1);
            }
        }
        for (int i = 0; i <= x.rows; ++i) {
            for (int j = std::max(0, i - half); j <= std::min(n, i + half); ++j) {
                if (!i && !j) continue;
                ++cells;
                if (grid.direction(i, j) != scratch.direction(i, j)) mismatch("direction", i, j);
            }
        }
    }
}

// Each input pair here has mismatches at the first and last two positions
// and fits one extension window. No trimming, exact run or substitution-only
// shortcut should apply before the first DP.
void check_trace(const std::string& a, const std::string& b, bool extend, bool reverse) {
    static carina::v10::AlnScratchV10 scratch;
    static Grid grid;
    const int m = int(a.size()), n = int(b.size());
    const auto end = grid.score(a, b, extend ? 36 : 128, extend, reverse, 54);
    int i = end.i, j = end.j, eq = 0, sub = 0, gap = 0;
    std::vector<int> events;
    while (i || j) {
        const int dir = grid.direction(i, j);
        if (dir == 0) {
            events.push_back(0);
            if (a[reverse ? m - i : i - 1] == b[reverse ? n - j : j - 1]) ++eq;
            else ++sub;
            --i; --j;
        } else if (dir == 1) {
            events.push_back(2); --i; ++gap;
        } else {
            events.push_back(1); --j; ++gap;
        }
    }
    if (!reverse) std::reverse(events.begin(), events.end());
    int matches = 1, mismatches = 2, indels = 3;
    std::vector<std::uint32_t> cigar;
    if (extend) {
        cigar.push_back(5);
        carina::v10::xdrop_end_v10(a.data(), m, b.data(), n, reverse, i, j, cigar,
                                   matches, mismatches, indels, scratch);
        if (i != end.i || j != end.j) mismatch("extent", i, j);
    } else {
        if (!carina::v10::banded_nw_v10(a.data(), m, b.data(), n, 128, cigar,
                                         matches, mismatches, indels, scratch))
            mismatch("accepted span", m, n);
    }
    std::vector<int> actual;
    for (auto run : cigar) {
        if (!(run >> 2) || (!actual.empty() && actual.back() == int(run & 3)))
            mismatch("noncanonical run", m, n);
        actual.insert(actual.end(), run >> 2, int(run & 3));
    }
    if (matches != eq + 1 || mismatches != sub + 2 || indels != gap + 3 || actual != events)
        mismatch("traceback", m, n);
    ++traced;
}

// Integrate step-by-step, without a lookup table. Exhaust all legal sign
// patterns for short spans and include tails of each possible machine length.
void check_peak(band::Word p, band::Word q, int n) {
    const auto valid = ~band::Word{} >> (band::width - n);
    p |= ~valid;
    q &= valid;
    int score = 0, best = -1000, where = 0;
    band::detail::peak(p, q, n, 41, score, best, where);
    int sum = 0, high = -1000, col = 0;
    for (int j = 0; j < n; ++j) {
        sum += 1 + 6 * (int((q >> j) & 1) - int((p >> j) & 1));
        if (sum >= high) { high = sum; col = 41 + j + 1; }
    }
    if (score != sum || best != high || where != col) mismatch("peak", n, col);
}

std::string binary(int i) {
    std::string s;
    while (i > 1) { s.push_back(i & 1 ? 'A' : 'G'); i /= 2; }
    return s;
}
// Reads with the same sequence differ from another one in the same way, wherever their seeds are, and wherever they begin and end.
void one_alignment_from_any_seed(std::mt19937_64& rng) {
    using carina::RLESeq;
    std::size_t differences = 0, apart = 0;
    for (int trial = 0; trial < 60; ++trial) {
        std::string truth, noisy;
        auto other = [&](char than) { char c; do c = "ACGT"[rng() & 3]; while (c == than); return c; };
        while (truth.size() < 6000) {
            if (!truth.empty() && rng() % 60 == 0) { const char x = other(truth.back()), y = other(x); for (int k = 3 + int(rng() % 9); k > 0; --k) { truth += x; truth += y; } }
            else truth += truth.empty() ? 'A' : other(truth.back()); // every run is one base long
        }
        for (const char c : truth) {
            const auto p = rng() % 1000;
            if (p >= 27) noisy += p < 54 ? other(c) : c; // else it is lost
            if (p >= 54 && p < 81) noisy += "ACGT"[rng() & 3];
        }
        const RLESeq u = carina::rle_encode(noisy);
        constexpr int from = 1500, to = 4500, seed = 15; // both pieces of the truth have this part
        const std::array<int, 2> begins{0, from};
        const std::array<RLESeq, 2> v{carina::rle_encode(truth.substr(0, to)), carina::rle_encode(truth.substr(from))};
        std::array<std::set<std::array<int, 3>>, 2> differ;
        bool aligned = true;
        for (int x = 0; x < 2; ++x) { // the one has a seed near its end only, the other near its beginning
            std::vector<std::pair<int32_t, int32_t>> seeds;
            for (int k = 0; k < 400 && seeds.empty(); ++k) {
                const int at = x == 0 ? int(v[0].bases.size()) - seed - 200 - k : 200 + k;
                const auto found = u.bases.find(v[x].bases.substr(std::size_t(at), seed));
                if (found != std::string::npos && u.bases.find(v[x].bases.substr(std::size_t(at), seed), found + 1) == std::string::npos && std::abs(int(found) - (at + begins[x])) < 300) seeds.push_back({int32_t(found), at});
            }
            carina_ext::FastAln out;
            carina::v10::AlnScratchV10 scratch;
            if (seeds.empty() || !carina::v10::align_rle_pair_v10(u, v[x], seeds, seed, 1000, 0.3, out, scratch)) { aligned = false; break; }
            int a = out.u_beg, b = out.v_beg;
            for (const std::uint32_t c : out.cigar) for (std::uint32_t k = c >> 2; k > 0; --k) {
                const int op = int(c & 3u), place = b + begins[x];
                if ((op != 0 || u.bases[std::size_t(a)] != v[x].bases[std::size_t(b)]) && place >= from + 100 && place < to - 100) differ[x].insert({a, place, op});
                a += op != 1;
                b += op != 2;
            }
            if (a != out.u_end || b != out.v_end) throw std::runtime_error("an alignment does not end where it says");
        }
        if (!aligned) continue;
        differences += differ[0].size();
        for (const auto& d : differ[0]) apart += differ[1].count(d) == 0;
        for (const auto& d : differ[1]) apart += differ[0].count(d) == 0;
    }
    std::cout << "of " << differences << " differences from a noisy read, " << apart << " are not the same for both copies" << std::endl;
    if (differences < 5000 || 200 * apart > differences) throw std::runtime_error("copies of one sequence are aligned in different ways");
}
// Where two bases alternate only the lengths of the runs tell at which place something is missing, and whether two reads are the same at all.
void lengths_tell_where_bases_alternate(std::mt19937_64& rng) {
    using carina::RLESeq;
    auto random = [&](std::size_t n) { std::string s; while (s.size() < n) s += "ACGT"[rng() & 3]; return s; };
    auto alternate = [&](int n) { std::vector<int> runs; for (int k = 0; k < n; ++k) { const auto p = rng() % 10; runs.push_back(p < 5 ? 1 : p < 8 ? 2 : 3); } return runs; };
    auto spelled = [](const std::vector<int>& runs) { std::string s; for (std::size_t k = 0; k < runs.size(); ++k) s.append(std::size_t(runs[k]), k % 2 ? 'T' : 'A'); return s; };
    constexpr int seed = 15, flank = 2000, n = 400;
    auto align = [&](const RLESeq& u, const RLESeq& v, carina_ext::FastAln& out) { // seeds near either end
        std::vector<std::pair<int32_t, int32_t>> seeds;
        for (const int back : {0, 1}) for (int k = 300; k < 900; k += 50) {
            const auto at = back ? v.bases.size() - std::size_t(k) : std::size_t(k), found = u.bases.find(v.bases.substr(at, seed));
            if (found != std::string::npos && u.bases.find(v.bases.substr(at, seed), found + 1) == std::string::npos) seeds.push_back({int32_t(found), int32_t(at)});
        }
        carina::v10::AlnScratchV10 scratch;
        return carina::v10::align_rle_pair_v10(u, v, seeds, seed, 500, 0.1, out, scratch);
    };
    int astray = 0, all = 0, whole = 0, ended = 0;
    constexpr int trials = 50;
    for (int trial = 0; trial < trials; ++trial) {
        const std::string left = random(flank) + "CG", right = "CG" + random(flank);
        const std::vector<int> runs = alternate(n);
        const RLESeq u = carina::rle_encode(left + spelled(runs) + right);
        // Two runs less, and further on two more; and one in ten has another length.
        const int less = 100 + int(rng() % 40), more = less + 100 + int(rng() % 60);
        std::vector<int> changed(runs.begin(), runs.begin() + less);
        changed.insert(changed.end(), runs.begin() + less + 2, runs.begin() + more);
        changed.insert(changed.end(), {2, 1});
        changed.insert(changed.end(), runs.begin() + more, runs.end());
        for (int& r : changed) if (rng() % 10 == 0) ++r;
        const RLESeq v = carina::rle_encode(left + spelled(changed) + right);
        carina_ext::FastAln out;
        if (!align(u, v, out)) continue;
        whole += out.u_beg < 50 && out.u_end + 50 > int(u.bases.size());
        const int first = int(carina::rle_encode(left).bases.size());
        int a = out.u_beg, b = out.v_beg;
        for (const std::uint32_t c : out.cigar) for (std::uint32_t k = c >> 2; k > 0; --k) {
            const int op = int(c & 3u), at = a - first;
            if (at >= 0 && at < n && (at < less || at >= less + 2)) { ++all; astray += op != 0 || b - a != (at < less || at >= more ? 0 : -2); }
            a += op != 1;
            b += op != 2;
        }
        // Another stretch of this kind, longer by some runs.
        const RLESeq w = carina::rle_encode(left + spelled(alternate(n + 2 * int(rng() % 10))) + right);
        if (align(u, w, out)) ended += out.u_end - out.u_beg < first + 100 && (out.u_beg < 50 || out.u_end + 50 > int(u.bases.size()));
    }
    std::cout << "alternate bases: " << astray << " of " << all << " runs out of step; " << whole << " of " << trials << " alignments of the same sequence are whole, " << ended << " of different ones end" << std::endl;
    if (20 * astray > all || whole != trials || ended != trials) throw std::runtime_error("lengths of runs do not tell where bases alternate");
}
} // namespace

int main() {
    // Scores 1, -4, -3, -2, -1, 0, 1: a tied maximum across a block boundary.
    check_peak(2, 0, 7);
    std::mt19937_64 rng(145451);
    for (int n = 1; n <= band::width; ++n) {
        if (n <= 6) {
            for (unsigned p = 0; p < (1u << n); ++p)
                for (unsigned q = 0; q < (1u << n); ++q)
                    if (!(p & q)) check_peak(p, q, n);
        }
        for (int j = 0; j < 100; ++j) {
            const auto p = rng(), q = rng() & ~p;
            check_peak(p, q, n);
        }
    }
    for (int i = 2; i < 64; ++i) for (int j = 2; j < 64; ++j) {
        const auto a = binary(i), b = binary(j);
        for (int k = 0; k <= 6; ++k) for (bool reverse : {false, true}) {
            check(a, b, k, reverse, 54);
            check(a, b, k, reverse, 0);
        }
    }
    const int spans[] = {1, 2, 3, 5, 6, 7, 11, 12, 13, 30, 31, 32, 33, 35, 36, 37,
                         62, 63, 64, 65, 66, 71, 72, 73, 126, 127, 128, 129, 193,
                         256, 257, 511, 512, 1199, 1200, 1201, 1999, 2000};
    for (int half : {0, 1, 2, 5, 12, 16, 31, 32, 33, 36, 63, 64, 65, 127, 128}) {
        for (int n : spans) {
            std::string a(n, 'A'), b(n, 'A');
            check(a, b, half, false, 54);
            for (int j = 0; j < n; ++j) { a[j] = char(rng() % 256); b[j] = char(rng() % 256); }
            check(a, b, half, true, 54);
        }
    }
    for (int i = 0; i < 1200; ++i) {
        const int n = 1 + rng() % 265, m = 1 + rng() % 265, half = rng() % 129;
        std::string a(n, 'A'), b(m, 'A');
        for (char& c : a) c = "GTNAC"[rng() % 5];
        for (char& c : b) c = "GTNAC"[rng() % 5];
        check(a, b, half, i & 1, i % 78);
    }
    for (int n : spans) if (n >= 5) {
        std::string a(n, 'A');
        for (char& c : a) c = "GTAC"[rng() % 4];
        a[0] = a[1] = a[n - 2] = a[n - 1] = 'T';
        for (int remove = 0; remove <= std::min(n - 4, 32); ++remove) {
            auto b = a;
            b.erase((n - remove) / 2, remove);
            b[0] = b[1] = b[b.size() - 2] = b.back() = 'A';
            check_trace(a, b, false, false);
            if (n <= 1200) {
                check_trace(a, b, true, false);
                check_trace(a, b, true, true);
            }
        }
    }
    // Edge cases: empty strings (n=0 / m=0) and wide half-bands > 128 (multi-word DP).
    check("", "", 0, false, 0);
    check("", "", 16, true, 10);
    check("", "ACGTACGT", 16, false, 20);
    check("ACGTACGT", "", 16, true, 20);
    for (int half : {129, 160, 192}) {
        std::string a(240, 'A'), b(240, 'A');
        for (char& c : a) c = "ACGT"[rng() % 4];
        for (char& c : b) c = "ACGT"[rng() % 4];
        check(a, b, half, false, 54);
        check(a, b, half, true, 54);
    }
    // Half-periodic period-6 sequences create equal-penalty (6*d+k) ties at different edit depths;
    // pins Extension's descending-d (largest-column) tie-breaking rule in both directions.
    for (int trial = 0; trial < 200; ++trial) {
        const std::string unit = (trial & 1) ? "ACGTAC" : "GTTACG";
        std::string a, b;
        const int n = 36 + int(rng() % 72), m = 36 + int(rng() % 72);
        a.reserve((size_t)n); b.reserve((size_t)m);
        for (int i = 0; i < n; ++i) a.push_back((rng() % 10 == 0) ? "ACGT"[rng() & 3] : unit[(size_t)(i % 6)]);
        for (int i = 0; i < m; ++i) b.push_back((rng() % 10 == 0) ? "ACGT"[rng() & 3] : unit[(size_t)((i + (trial % 6)) % 6)]);
        for (int half : {6, 12, 24, 36}) {
            check(a, b, half, false, 54);
            check(a, b, half, true, 54);
            check(a, b, half, false, 12);
        }
    }
    one_alignment_from_any_seed(rng);
    lengths_tell_where_bases_alternate(rng);
    std::cout << "checked " << cases << " grids, " << cells << " cells, "
              << stopped << " early stops, " << traced << " traces\n";
}
