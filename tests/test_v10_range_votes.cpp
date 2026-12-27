#include "carina/v10/polish.hpp"
#include "carina/v10/polish_ranges.hpp"
#include <cstdlib>

#include <algorithm>
#include <filesystem>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <tuple>
#include <vector>

using namespace carina::v10::detail;
using Run = std::tuple<size_t, unsigned, unsigned>;
using Ins = std::tuple<size_t, unsigned, unsigned, std::string, std::vector<uint16_t>>;
using carina::v10::AlnPiece;

struct Alignment {
    int u_beg, u_end, v_beg;
    std::vector<uint32_t> cigar;
};

int main() {
    const size_t n = 2 * kVoteTile + 37;
    std::mt19937 rng(13);
    carina::RLESeq ref;
    for (size_t i = 0; i < n; ++i) {
        char b = carina::code2base((uint8_t)(rng() % 4));
        while (i > 0 && b == ref.bases.back()) b = carina::code2base((uint8_t)(rng() % 4));
        ref.bases += b;
        ref.runs.push_back((i % 97 == 0) ? 65000 : 1 + rng() % 11);
    }
    std::vector<ColVote> expected(n);
    std::vector<uint8_t> cov((n + 15) / 16);
    std::vector<Ins> ins, received;
    std::vector<Run> longs, observed;
    std::vector<VoteMap> workers(7);
    const size_t origin = 3;

    // Plain scalar reference: visit every run in every piece of an alignment, never represent defaults.
    size_t n_joined = 0, n_split = 0;
    auto emit = [&](const Alignment& a, const carina::RLESeq& read, uint8_t w) {
        route_votes(workers[rng() % workers.size()], origin, ref, read, a, w, 128);
        for (int b = a.u_beg / 16; b <= (a.u_end - 1) / 16; ++b)
            cov[b] = (uint8_t)std::min(8, 1 + cov[b]);
        if (!w) return;
        const int m = (int)read.bases.size();
        auto count = [w](uint16_t& x) { x = (uint16_t)std::min(65000, x + w); };
        auto inner = [&](int from, int to) { return from >= 2 && to + 2 < m; }; // not at an end of the read
        auto show = [&](size_t i, char base, int run) {
            auto& v = expected[i];
            count(v.base[carina::base2code(base)]);
            if (base != ref.bases[i]) return;
            if (run < 1) throw std::logic_error("test histogram index");
            const int bin = std::min(11, run) - 1; // apart: g++ 13 reads the temporary unset in one branch of the conditional
            count(v.run[bin]);
            if (run >= 11) longs.emplace_back(i, std::min(run, 65000), w);
        };
        auto lose = [&](size_t i) { count(expected[i].lost); };
        auto gain = [&](int i, int j, int len, unsigned first) {
            if (i > 0 && i < (int)n && len <= 128 && inner(j, j + len - 1)) ins.emplace_back(i, w, first, read.bases.substr(j, len), std::vector<uint16_t>(read.runs.begin() + j, read.runs.begin() + j + len));
        };
        std::vector<AlnPiece> pieces;
        carina::v10::pieces_of(ref, read, a, pieces);
        int i = a.u_beg;
        for (const auto& p : pieces) {
            if (p.u != i) throw std::logic_error("test pieces");
            const bool lone = p.kind == AlnPiece::kSplit;
            if (p.kind == AlnPiece::kAdded) { gain(p.u, p.v, p.n, 0u); continue; }
            for (int k = 0; k < (lone ? 1 : p.n); ++k, ++i) {
                if (p.kind == AlnPiece::kLost) { lose(i); continue; }
                if (p.kind == AlnPiece::kAligned) { if (inner(p.v + k, p.v + k)) show(i, read.bases[p.v + k], read.runs[p.v + k]); continue; }
                if (!inner(p.v, p.v + (lone ? p.n - 1 : 0))) continue;
                if (lone) { show(i, read.bases[p.v], carina::v10::split_length(read, p)); gain(i + 1, p.v + 1, p.n - 1, read.runs[p.v]); ++n_split; continue; }
                const auto [longest, run] = carina::v10::joined_length(ref, read, p); // every run that the read has as one with others is as long as it is, but for one
                if (p.replaced || ref.bases[i] == read.bases[p.v]) show(i, read.bases[p.v], k == longest ? run : ref.runs[i]); else lose(i);
                ++n_joined;
            }
        }
        if (i != a.u_end) throw std::logic_error("test CIGAR span");
    };

    emit({0, (int)n, 0, {(uint32_t)n << 2}}, ref, 9);
    for (int k = 0; k < 14000; ++k) {
        const size_t left = k < 10000 ? kVoteTile - 19 : rng() % (n - 140);
        const unsigned gap = rng() % 3, ins_len = 1 + rng() % 130;
        Alignment a{(int)left, (int)(left + 19 + gap + 64), 0,
                    {19u << 2, (ins_len << 2) | 1u, (gap << 2) | 2u, 64u << 2, 5}};
        carina::RLESeq read;
        auto copy = [&](size_t p) {
            const unsigned r = rng() % 16;
            read.bases += r != 0 ? ref.bases[p] : carina::code2base(rng() % 4);
            read.runs.push_back(r > 2 ? ref.runs[p] : (uint16_t)(1 + rng() % 65535));
        };
        for (size_t i = 0; i < 19; ++i) copy(left + i);
        for (unsigned i = 0; i < ins_len; ++i) copy(i);
        for (size_t i = 0; i < 64; ++i) copy(left + 19 + gap + i);
        for (unsigned i = 0; i < 1 + (unsigned)(k & 3); ++i) copy(i);
        emit(a, read, k < 10000 ? 16 : (uint8_t)(rng() % 17));
    }
    for (int k = 0; k < 4000; ++k) { // one base more within a run
        const size_t p = k < 1000 ? kVoteTile - 1 + (size_t)(k & 1) : 20 + rng() % (n - 70);
        if (ref.runs[p] < 2) continue;
        carina::RLESeq read;
        auto put = [&](char b, unsigned run) { read.bases += b; read.runs.push_back((uint16_t)run); };
        for (size_t i = p - 20; i < p; ++i) put(ref.bases[i], ref.runs[i]);
        const unsigned first = 1 + rng() % (ref.runs[p] - 1u);
        put(ref.bases[p], first);
        put(carina::code2base((uint8_t)((carina::base2code(ref.bases[p]) + 1 + rng() % 3) % 4)), 1);
        put(ref.bases[p], ref.runs[p] - first);
        for (size_t i = p + 1; i <= p + 40; ++i) put(ref.bases[i], ref.runs[i]);
        emit({(int)p - 20, (int)p + 41, 0, {21u << 2, (2u << 2) | 1u, 40u << 2}}, read, (uint8_t)(1 + rng() % 16));
    }
    // The last base before the boundary and a trailing insertion on the far
    // side are handled by separate tiles. Zero-weight alignments count in depth.
    emit({(int)kVoteTile - 8, (int)kVoteTile, 2, {32, 5}}, ref, 13);
    emit({(int)n - 4, (int)n, 0, {16}}, ref, 0);
    VoteSweep s;
    for (size_t offset = 0; offset < n; offset += kVoteTile) {
        s.reset(std::min<size_t>(kVoteTile, n - offset), true);
        for (auto it = workers.rbegin(); it != workers.rend(); ++it)
            if (auto found = it->find(origin + offset / kVoteTile); found != it->end())
                s.merge(found->second, ref, offset);
        s.sweep(ref, offset);
        for (size_t i = 0; i < s.votes.size(); ++i) {
            const auto& x = s.votes[i];
            const auto& y = expected[offset + i];
            if (std::memcmp(&x, &y, sizeof(x)) != 0 || s.raw_cov[i / 16] != cov[(offset + i) / 16]) {
                std::cerr << "vote mismatch at token " << offset + i << '\n';
                return 1;
            }
        }
        for (const auto& v : s.long_runs) observed.emplace_back(v.pos_key, v.rl, v.wq);
        for (const auto& x : s.ins.obs) {
            std::string bases;
            for (size_t i = 0; i < x.len; ++i) bases += carina::code2base(s.ins.bases[x.tok_off + i]);
            auto first = s.ins.runs.begin() + x.tok_off;
            received.emplace_back(x.pos_key, x.wq, x.first, bases, std::vector<uint16_t>(first, first + x.len));
        }
    }
    std::sort(longs.begin(), longs.end()); std::sort(observed.begin(), observed.end());
    std::sort(ins.begin(), ins.end()); std::sort(received.begin(), received.end());
    if (longs != observed || ins != received) throw std::runtime_error("range event mismatch");
    if (n_joined < 100 || n_split < 100) throw std::runtime_error("too few gaps within a run: " + std::to_string(n_joined) + " " + std::to_string(n_split));
    std::cout << n << " columns, " << ins.size() << " insertions, " << longs.size() << " long runs, " << n_joined << " runs in one, " << n_split << " runs split: exact\n";

    // Multi-group routing & cid_hint_valid invalidation regression test (forced 20,000-token groups
    // with intentional orientation-flipping edge edits across rounds, verified at 1t and 2t!).
    {
        const char* env_tmp = std::getenv("CARINA_TEST_TMP");
        std::string tmp_base = env_tmp ? std::string(env_tmp) : std::string("/tmp");
        std::string store_p = tmp_base + "/rv_multigroup.2b";
        std::mt19937_64 mrng(20261224ULL);
        auto mk_seq = [&](size_t len) {
            static const char B[] = "ACGT";
            std::string s(len, 'A');
            for (size_t k = 0; k < len; ++k) s[k] = B[mrng() & 3u];
            return s;
        };
        // Two 36 kb contigs (2 groups under max_group_rle=18000):
        // - Shared 8 kb region [14000..22000]: truth[0] differs from shared_blk by 12 SNPs; truth[1] equals shared_blk.
        // - Draft[0] starts with shared_blk (0 SNPs vs shared_blk!) + end-flip AAAA -> Round 1 fixes Draft[0] to
        //   truth[0] (12 SNPs away) and flips canonical orientation (setting cid_hint_valid[0] = 0).
        // - Draft[1] starts with shared_blk + 3 SNPs at [16500, 18000, 19500], and its ONLY coverage over
        //   [15000..21000] comes from 12x short (3 kb) shared_blk reads that match Draft[0] with 0 mismatches in
        //   Round 1 (so they hint to cid=0 in Round 1 and MUST drop that hint & migrate to cid=1 in Round 2!).
        // - Draft[1] also has a 2-step edit on [30000..30100] (a second SNP fixed only in Round 2 by cid=1-hinted
        //   reads), catching always-set routed[rid]=1 in Group 0!
        std::vector<std::string> truths(2);
        std::vector<carina::v10::ContigRecord> draft(2);
        auto mut_b = [](char c) { return "ACGT"[((carina::base2code(c) + 1) & 3)]; };
        std::string shared_blk = mk_seq(8000);
        for (int c = 0; c < 2; ++c) {
            std::string t = mk_seq(36000);
            if (c == 0) {
                // Make first 40 bp palindromic with last 40 bp so a single interior SNP at pos 40
                // controls lexical canonicality: draft[0] has 'A' at pos 40 (< 'G' in RC -> non-flipped),
                // truth[0] has 'T' at pos 40 (> 'G' in RC -> Round 1 FLIPS cid=0 & sets cid_hint_valid[0]=0!).
                std::string end40 = mk_seq(40);
                t.replace(0, 40, end40);
                t.replace(t.size() - 40, 40, carina::revcomp(end40));
                t[40] = 'T';
                t[t.size() - 41] = 'C'; // RC[40] = 'G' < 'T', while draft[40] = 'A' < 'G'!
            } else {
                // Ensure Contig 1 stays strictly canonical (starts with AAAA, ends with AAAA -> RC starts TTTT)
                // so cid_hint_valid[1] stays 1 across rounds!
                for (int k = 0; k < 8; ++k) { t[k] = 'A'; t[t.size() - 1 - k] = 'A'; }
            }
            std::string blk = shared_blk;
            if (c == 0) {
                for (size_t k = 0; k < 12; ++k) blk[800 + k * 550] = mut_b(blk[800 + k * 550]);
            }
            t.replace(14000, 8000, blk);
            truths[c] = t;
            std::string d = t;
            if (c == 0) {
                d[40] = 'A';
                d.replace(14000, 8000, shared_blk); // matches shared_blk with 0 mismatches in Round 1!
            } else {
                // 3 SNPs inside shared_blk (only fixable in Round 2 once migrating reads drop stale cid=0 hint!)
                d[16500] = mut_b(d[16500]);
                d[18000] = mut_b(d[18000]);
                d[19500] = mut_b(d[19500]);
                // Dense edits + 6-bp del at 28000 on Contig 1 (needs Round 2 cid=1 hinted reads!)
                for (size_t k = 0; k < 18; ++k) d[28000 + k * 9] = mut_b(d[28000 + k * 9]);
                d.erase(28080, 6);
            }
            draft[c].name = "mg_c" + std::to_string(c);
            draft[c].seq = d;
            draft[c].is_circular = false;
            draft[c].dosage = 1;
        }
        carina_ext::PackedReadStore st;
        if (!st.open_for_write(store_p, true)) throw std::runtime_error("store open failed");
        uint64_t rid = 0;
        auto emit_rd = [&](const std::string& r) {
            st.append_seq((rid & 1u) ? carina::revcomp(r) : r, 30.0f, 0u, false, {rid + 1, rid + 100}, 0u);
            ++rid;
        };
        // Contig 0 reads: dense 28x across all of truth[0] (fixes Draft[0] from shared_blk -> truth[0] in Round 1!)
        for (int r = 0; r < 10; ++r) {
            emit_rd(truths[0].substr(0, 6000));
            emit_rd(truths[0].substr(truths[0].size() - 6000, 6000));
        }
        for (size_t p = 0; p + 6000 <= truths[0].size(); p += 220) emit_rd(truths[0].substr(p, 6000));
        // Contig 1 reads: OUTSIDE [15500..20500] cover flanks + 28000 densely; INSIDE [15500..20500] ONLY emit
        // 3.5 kb interior shared_blk reads that have 0 mismatches to Draft[0] vs 3 mismatches to Draft[1] in Round 1!
        for (int r = 0; r < 10; ++r) {
            emit_rd(truths[1].substr(0, 6000));
            emit_rd(truths[1].substr(truths[1].size() - 6000, 6000));
        }
        for (size_t p = 0; p + 5000 <= 15500; p += 300) emit_rd(truths[1].substr(p, 5000));
        for (size_t p = 20500; p + 5000 <= truths[1].size(); p += 300) emit_rd(truths[1].substr(p, 5000));
        // 7 cid=1-hinted reads spanning unique left flank [12000..14000] into shared_blk [14000..17600]
        // (anchored to Contig 1 -> hint_cid=1, chv[1]=1 -> routed ONCE in Group 1; carry truth[1] at 17000!).
        for (int r = 0; r < 8; ++r) emit_rd(truths[1].substr(12200 + (size_t)r * 40u, 5600));
        // 5 migrating shared_blk reads carrying competing alt base at pos 17000 (and truth at 16500/18000/19500):
        // - Correct: 5 alt < 8 truth -> keeps truth at 17000, fixes 16500/18000/19500!
        // - never_routed: migrating reads routed TWICE (10 alt > 8 truth -> flips 17000 -> KILLED!)
        // - always_routed: cid=1-hinted reads dropped in Group 0 (0 truth vs 5 alt -> flips 17000 -> KILLED!)
        // - del_hint_reset: migrating reads stuck on cid=0 (18000/19500 unfixed -> KILLED!)
        for (int r = 0; r < 5; ++r) {
            std::string rd = truths[1].substr(14500 + (size_t)r * 100u, 5800);
            size_t rel = 17000 - (14500 + (size_t)r * 100u);
            rd[rel] = mut_b(rd[rel]);
            emit_rd(rd);
        }
        // Additional migrating reads covering 18000 & 19500 (not 17000!)
        for (int rep = 0; rep < 3; ++rep) {
            for (size_t p = 17200; p + 4000 <= 21500; p += 500) emit_rd(truths[1].substr(p, 4000));
        }
        st.finalize_and_mmap(false);
        auto c_single = draft;
        auto c_multi1 = draft;
        auto c_multi2 = draft;
        const uint64_t chg_s  = carina::v10::polish_contigs(c_single, st, 1, 0.002, nullptr, nullptr, nullptr, 0ULL);
        const uint64_t chg_m1 = carina::v10::polish_contigs(c_multi1, st, 1, 0.002, nullptr, nullptr, nullptr, 18000ULL);
        const uint64_t chg_m2 = carina::v10::polish_contigs(c_multi2, st, 2, 0.002, nullptr, nullptr, nullptr, 18000ULL);
        if (chg_s == 0ULL || chg_m1 != chg_s || chg_m2 != chg_s) {
            throw std::runtime_error("multi-group change count mismatch: s=" + std::to_string(chg_s) +
                                     " m1=" + std::to_string(chg_m1) + " m2=" + std::to_string(chg_m2));
        }
        for (int c = 0; c < 2; ++c) {
            if (c_multi1[c].seq != c_single[c].seq || c_multi2[c].seq != c_single[c].seq) {
                throw std::runtime_error("multi-group sequence mismatch on contig " + std::to_string(c));
            }
        }
        st.close_mapping();
        std::remove(store_p.c_str());
        std::cout << "multi-group routing (cap=18000 vs single-group, 1t==2t, chg=" << chg_s << "): exact\n";
    }
}
