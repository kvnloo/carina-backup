#pragma once

#include "carina/v10/aln_pieces.hpp"
#include "carina/v10/edit_distance.hpp"
#include "carina/v10/hap_ec.hpp"
#include "carina/v10/hpc_seed.hpp"
#include "carina/v10/read_placements.hpp"
#include "carina/v10/read_support.hpp"
#include "carina/v10/types.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace carina::v10 {

// =============================================================================
// Consensus by the likeliest read
//
// Votes per column fail where reads disagree about the length of a low-complexity array: their insertions and
// deletions fall into different columns, none of them reaches a majority, and what remains is a mixture that occurs in
// no read. Such places betray themselves by 31-mers that no read confirms. There the contig takes over the sequence that
// makes all reads across the place most likely. Every read comes either from here, with a chance that falls geometrically
// with its edit distance to the sequence, or from another contig that it fits as well. How well it fits elsewhere and on
// either side of the place is measured by its alignments; how much reads scatter is learned at the place itself, for every
// sequence that is considered. Reads that end within the place tell which words it has. The search starts from the sequences
// that reads show. The best of them has the right number of copies of what is repeated, but also all errors of its read; so
// the reads are aligned with it, and as long as that makes them likelier it is changed to what most of them show.
// =============================================================================
namespace detail {

struct UnconfirmedPlace {
    uint32_t cid = 0;
    int32_t beg = 0, end = 0;         // run-length tokens of the contig
    int64_t raw_beg = 0, raw_end = 0; // the same in bases
};

// What one read shows at a place, and the log-odds that it is from here rather than from any other contig it fits, if just
// this is the sequence here.
struct ObservedSegment {
    uint32_t place = 0;
    float odds = 0.0f;
    std::string seq;
};

// What reads show along a sequence, base by base.
class SequenceVotes {
public:
    void start(const std::string& s) {
        s_ = s;
        all_ = 0.0;
        shown_.assign(s.size(), {});
        gained_.assign(s.size() + 1, {});
    }
    // A read that differs by `apart` edits.
    void add(const std::string& r, int32_t apart, double weight) {
        all_ += weight;
        if (apart == 0 && r.size() == s_.size()) {
            for (size_t i = 0; i < s_.size(); ++i) shown_[i][(size_t)carina::base2code(s_[i])] += weight;
            return;
        }
        size_t i = s_.size(), j = r.size();
        std::string gained; // backwards
        auto put_gained = [&] {
            if (gained.empty()) return;
            std::reverse(gained.begin(), gained.end());
            gained_[i].push_back({std::move(gained), weight});
            gained.clear();
        };
        path_.backwards(s_, r, apart, [&](EditPath::Step step) {
            if (step == EditPath::kGained) { gained += r[--j]; return; }
            put_gained();
            shown_[--i][step == EditPath::kLost ? 4 : (size_t)carina::base2code(r[--j])] += weight;
        });
        put_gained();
    }
    // The sequence that differs least from all reads if they are aligned like this.
    std::string consensus() {
        std::string out;
        for (size_t i = 0; i <= s_.size(); ++i) {
            if (auto& versions = gained_[i]; !versions.empty()) {
                std::sort(versions.begin(), versions.end());
                size_t w = 0;
                double rest = all_;
                for (size_t k = 0; k < versions.size(); ++k) {
                    rest -= versions[k].second;
                    if (k > 0 && versions[k].first == versions[w].first) versions[w].second += versions[k].second;
                    else if (k > 0) { if (++w != k) versions[w] = std::move(versions[k]); }
                }
                versions.resize(w + 1);
                versions.push_back({std::string(), std::max(0.0, rest)});
                out += versions[central_version(versions.size(), [&](size_t k) { return std::string_view(versions[k].first); }, [&](size_t k) { return versions[k].second; }, distance_)].first;
            }
            if (i == s_.size()) break;
            const auto now = (size_t)carina::base2code(s_[i]);
            size_t most = now;
            for (size_t x = 0; x < 5; ++x) if (shown_[i][x] > shown_[i][most]) most = x;
            if (most < 4) out += carina::code2base((uint8_t)most);
        }
        return out;
    }

private:
    std::string s_;
    double all_ = 0.0;
    std::vector<std::array<double, 5>> shown_;                      // of every base: weight of the reads that show 0-3, or nothing
    std::vector<std::vector<std::pair<std::string, double>>> gained_; // before every base, and behind the last one
    EditPath path_;
    EditDistance distance_;
};

static inline double log_one_plus_exp(double x) { return std::max(x, 0.0) + std::log1p(std::exp(-std::abs(x))); }

constexpr int kWitness = 31; // reads confirm a sequence by words of so many bases

// Visits every word of a sequence that reads do not confirm: visit(where it begins).
template <class Visit>
inline void each_unconfirmed(std::string_view s, const ReadSupport& support, const Visit& visit) {
    constexpr uint64_t kMask = (1ULL << (2 * kWitness)) - 1ULL;
    uint64_t kf = 0, kr = 0;
    int run = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i] == 'N' || s[i] == 'n') { run = 0; continue; }
        const uint64_t b = (uint64_t)carina::base2code(s[i]) & 3ULL;
        kf = ((kf << 2) | b) & kMask;
        kr = (kr >> 2) | ((3ULL - b) << (2 * kWitness - 2));
        if (++run >= kWitness && !support.confirmed(mix64_pol(std::min(kf, kr)))) visit(i + 1 - (size_t)kWitness);
    }
}

// Stretches of contig covered by words that no second read contains, in whole run-length tokens. Two of them are one
// place unless reads can be anchored in between, that is unless `min_between` tokens lie there. Places at a contig end
// have no far side; they go to `at_ends` and reach to the end. `share`: of all words of the contigs, those that are not confirmed.
template <typename ContigT>
inline std::vector<UnconfirmedPlace> find_unconfirmed_places(const std::vector<ContigT>& contigs, const ReadSupport& support, int32_t min_between, [[maybe_unused]] int n_threads, double& share, std::vector<UnconfirmedPlace>* at_ends = nullptr) {
    constexpr int kK = kWitness;
    struct Piece { uint32_t cid; size_t beg, end; std::vector<std::pair<int64_t, int64_t>> found; }; // words that start in [beg, end)
    std::vector<Piece> pieces;
    constexpr size_t kPiece = 1 << 20;
    for (uint32_t c = 0; c < contigs.size(); ++c) for (size_t beg = 0; beg + kK <= contigs[c].seq.size(); beg += kPiece) pieces.push_back({c, beg, std::min(beg + kPiece, contigs[c].seq.size() - kK + 1), {}});
    uint64_t words = 0, unconfirmed = 0;
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1) reduction(+:words, unconfirmed)
    for (size_t q = 0; q < pieces.size(); ++q) {
        auto& [c, beg, end, found] = pieces[q];
        words += end - beg;
        each_unconfirmed(std::string_view(contigs[c].seq).substr(beg, end - beg + kK - 1), support, [&](size_t at) {
            const auto p = (int64_t)(beg + at);
            ++unconfirmed;
            if (found.empty() || p >= found.back().second) found.push_back({p, 0});
            found.back().second = p + kK;
        });
    }
    share = (double)(unconfirmed + 1) / (double)(words + 2);
    std::vector<std::vector<UnconfirmedPlace>> per((size_t)contigs.size());
    for (const auto& piece : pieces) for (const auto& [beg, end] : piece.found) {
        auto& out = per[piece.cid];
        if (out.empty() || beg >= out.back().raw_end) { UnconfirmedPlace u; u.cid = piece.cid; u.raw_beg = beg; out.push_back(u); }
        out.back().raw_end = end;
    }
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (size_t c = 0; c < contigs.size(); ++c) {
        const std::string& s = contigs[c].seq;
        auto& out = per[c];
        if (out.empty()) continue;
        int64_t at = 0;
        int32_t tok = 0;
        size_t j = 0;
        bool open = false;
        for (size_t i = 0; i < s.size(); ++tok) {
            size_t e = i + 1;
            while (e < s.size() && s[e] == s[i]) ++e;
            at = (int64_t)e;
            while (j < out.size()) {
                if (!open && at > out[j].raw_beg) { out[j].raw_beg = (int64_t)i; out[j].beg = tok; open = true; }
                if (!open || at < out[j].raw_end) break;
                out[j].raw_end = at; out[j].end = tok + 1; ++j; open = false;
            }
            i = e;
        }
        size_t w = 0;
        for (size_t k = 1; k < out.size(); ++k) {
            if (out[k].beg - out[w].end < min_between) { out[w].end = out[k].end; out[w].raw_end = out[k].raw_end; }
            else out[++w] = out[k];
        }
        if (!out.empty()) out.resize(w + 1);
        for (UnconfirmedPlace& u : out) {
            if (u.beg < min_between) u.raw_beg = 0;
            if (u.end + min_between > tok) u.raw_end = (int64_t)s.size();
        }
    }
    std::vector<UnconfirmedPlace> all;
    for (const auto& v : per) for (const UnconfirmedPlace& u : v) {
        if (u.raw_beg > 0 && u.raw_end < (int64_t)contigs[u.cid].seq.size()) all.push_back(u);
        else if (at_ends) at_ends->push_back(u);
    }
    return all;
}

} // namespace detail

// Near its end a contig is what one read or two show, with their errors, and nothing can be put right there for want of a far side. So
// it is cut back until the reads confirm it from its new end on for `anchored` tokens. Returns how many bases that takes.
template <typename ContigT>
inline uint64_t cut_unconfirmed_ends(std::vector<ContigT>& contigs, const ReadSupport& support, int32_t anchored, int n_threads, std::vector<uint8_t>* contig_flipped = nullptr) {
    using namespace detail;
    std::vector<UnconfirmedPlace> ends;
    double share = 0.0;
    find_unconfirmed_places(contigs, support, anchored, n_threads, share, &ends);
    uint64_t gone = 0;
    for (size_t k = ends.size(); k-- > 0;) { // the right end of a contig before its left one
        const UnconfirmedPlace& u = ends[k];
        std::string& s = contigs[u.cid].seq;
        const size_t was = s.size();
        if (contigs[u.cid].is_circular || (u.raw_beg == 0 && u.raw_end >= (int64_t)was)) continue; // it has no end; or no part that is any better
        if (u.raw_beg == 0) s.erase(0, (size_t)u.raw_end - (size_t)(kWitness - 1)); // the last word that is wrong is so because of its first base
        else s.resize((size_t)u.raw_beg + (size_t)(kWitness - 1));
        gone += was - s.size();
        if (k > 0 && ends[k - 1].cid == u.cid) continue;
        bool flipped = false;
        s = carina::canonicalize_contig(s, false, &flipped);
        if (flipped && contig_flipped && u.cid < contig_flipped->size()) (*contig_flipped)[u.cid] ^= 1u;
    }
    return gone;
}

struct ReadConsensusStats { size_t n_places = 0, n_spanned = 0, n_changed = 0; uint64_t bases_changed = 0; int32_t anchored = 0; }; // the last: tokens beside a place in which reads are anchored
struct ContigRange { uint32_t cid = 0; int64_t beg = 0, end = 0; }; // in bases

// One pass over the given reads. The first one (`open` empty) judges every unconfirmed place. A better sequence lets
// reads be anchored that could not be before: on return `open` holds the places that changed and those that share a
// placed read with one of them, and `readers` the reads that may come from there, for the next pass.
template <typename ContigT>
inline ReadConsensusStats settle_once(
    std::vector<ContigT>& contigs,
    const carina_ext::PackedReadStore& raw_store,
    const std::vector<uint8_t>* contig_hap,
    const ReadSupport& support,
    double eps_hpc,
    int n_threads,
    std::vector<uint32_t>& readers,
    std::vector<ContigRange>& open,
    double& unconfirmed // share of the words of the contigs: found in the first pass
) {
    using namespace detail;
    ReadConsensusStats st;
    const size_t C = contigs.size();
    std::vector<carina::RLESeq> rle(C);
    uint64_t total = 0;
    #pragma omp parallel for num_threads(n_threads) reduction(+:total) schedule(dynamic, 4)
    for (size_t c = 0; c < C; ++c) { rle[c] = carina::rle_encode(contigs[c].seq); total += rle[c].bases.size(); }
    const HpcSeedParams sp = calibrate_hpc_seed(total * 20ULL, eps_hpc, 31);
    // Every window of W + K tokens holds a seed; a piece of contig is anchored by two.
    st.anchored = 2 * (sp.W + sp.K);
    double share = 0.0;
    std::vector<UnconfirmedPlace> places = find_unconfirmed_places(contigs, support, st.anchored, n_threads, share);
    if (open.empty()) unconfirmed = share;
    if (!open.empty()) {
        std::erase_if(places, [&](const UnconfirmedPlace& p) {
            const auto it = std::partition_point(open.begin(), open.end(), [&](const ContigRange& r) { return std::tie(r.cid, r.end) < std::tie(p.cid, p.raw_beg); });
            return it == open.end() || it->cid != p.cid || it->beg > p.raw_end;
        });
    }
    open.clear();
    st.n_places = places.size();
    if (places.empty()) return st;
    std::vector<uint32_t> first(C + 1, 0u); // places of contig c: [first[c], first[c + 1])
    for (const auto& p : places) ++first[p.cid + 1];
    for (size_t c = 0; c < C; ++c) first[c + 1] += first[c];
    HpcIndex idx;
    idx.build_from_contigs(rle, sp.K, sp.W, n_threads);

    const carina_ext::ReadWindows pages(raw_store, 64, &readers);
    struct Near { uint32_t rid, beg, end; }; // a read and the places [beg, end) under one of its placements
    std::vector<std::vector<Near>> tl_near((size_t)std::max(1, n_threads));
    std::vector<std::vector<ObservedSegment>> tl_seen((size_t)std::max(1, n_threads));
    #pragma omp parallel num_threads(n_threads)
    {
        auto& seen = tl_seen[(size_t)omp_get_thread_num()];
        auto& near = tl_near[(size_t)omp_get_thread_num()];
        struct Hits {
            uint64_t weight = 0; uint32_t cid = 0; uint8_t rc = 0;
            HitAxes::Anchor lo, hi;
            size_t start = 0, end = 0;
            std::vector<std::pair<size_t, size_t>> extra;
        };
        struct Cut { uint32_t place; int32_t v_beg, v_end; bool spanned; int32_t left, right; }; // tokens of the read on the contig's strand; where its alignments end
        struct Placement { uint32_t cid; uint8_t rc; std::vector<Cut> cuts; };
        carina::RLESeq fwd, rev, slice;
        std::vector<HpcMin> mins;
        HitAxes hits;
        std::vector<Hits> cand;
        std::vector<Placement> put;
        std::vector<ReadPlacement> from_there; // what the alignments of each of them show
        PlacementOdds from;
        std::vector<std::pair<int32_t, int32_t>> anc;
        carina_ext::AlnScratch sc;
        carina_ext::PolGotohScratch gs;
        #pragma omp for schedule(dynamic)
        for (size_t b = 0; b < pages.size(); ++b) for (uint32_t rid : pages[b]) {
            if (raw_store.meta[rid].rle_len < 200u) continue;
            raw_store.decode_rle(rid, fwd);
            const int L = (int)fwd.bases.size();
            idx.extract_minimizers(fwd.bases, mins);
            hits.clear();
            for (const auto& m : mins) {
                const auto* ke = idx.find_span(m.key, m.hash);
                if (!ke) continue;
                for (uint32_t j = 0; j < ke->len; ++j) {
                    const uint64_t val = idx.postings[(size_t)(ke->beg + j)];
                    const uint8_t rc = (m.ori != HpcIndex::unpack_ori(val)) ? 1u : 0u;
                    hits.push_back(WeightedHit::make(HpcIndex::unpack_rid(val), rc, (int32_t)HpcIndex::unpack_pos(val), rc ? (L - (int32_t)m.pos - sp.K) : (int32_t)m.pos, ke->raw_occ));
                }
            }
            hits.sort();
            // Colinear groups of seeds; two groups on either side of an unconfirmed place are one placement.
            cand.clear();
            const uint32_t max_dg = (uint32_t)std::max(128, std::min(1000, (int)std::ceil(4.0 * eps_hpc * (double)L) + 128));
            for (size_t i = 0; i < hits.size(); ) {
                const auto grp = hits.gather(i, max_dg);
                const size_t j = grp.end;
                if (grp.count >= 3) {
                    Hits h;
                    h.cid = hits[i].v(); h.rc = hits[i].rc();
                    h.weight = grp.sum;
                    std::tie(h.lo, h.hi) = hits.bounds(i, j);
                    h.start = i; h.end = j;
                    cand.push_back(std::move(h));
                }
                i = j;
            }
            if (cand.empty()) continue;
            std::sort(cand.begin(), cand.end(), [](const Hits& a, const Hits& b) { return std::tie(a.cid, a.rc, a.lo, a.hi) < std::tie(b.cid, b.rc, b.lo, b.hi); });
            auto place_after = [&](uint32_t cid, int32_t pos) { // first place of cid that ends behind pos
                return (uint32_t)(std::partition_point(places.begin() + first[cid], places.begin() + first[cid + 1], [&](const UnconfirmedPlace& p) { return p.end <= pos; }) - places.begin());
            };
            for (size_t i = 0; i + 1 < cand.size(); ) {
                auto &a = cand[i], &b = cand[i + 1];
                bool join = false;
                if (a.cid == b.cid && a.rc == b.rc && a.hi.second < b.lo.second) {
                    const uint32_t p = place_after(a.cid, a.hi.first);
                    join = p < first[a.cid + 1] && a.hi.first < places[p].end && b.lo.first + sp.K > places[p].beg && b.lo.first > a.hi.first
                        && b.lo.first - a.hi.first < L;
                }
                if (!join) { ++i; continue; }
                a.weight += b.weight;
                a.hi = b.hi;
                a.extra.emplace_back(b.start, b.end);
                a.extra.insert(a.extra.end(), b.extra.begin(), b.extra.end());
                cand.erase(cand.begin() + (std::ptrdiff_t)i + 1);
            }
            std::sort(cand.begin(), cand.end(), [](const Hits& a, const Hits& b) { return a.weight != b.weight ? a.weight > b.weight : std::tie(a.cid, a.rc, a.lo) < std::tie(b.cid, b.rc, b.lo); });
            if (cand.size() > 8) cand.resize(8);
            bool relevant = false;
            for (const auto& h : cand) {
                const int32_t lo = h.lo.first - h.lo.second, hi = h.hi.first + (L - h.hi.second);
                const uint32_t beg = place_after(h.cid, lo);
                uint32_t end = beg;
                while (end < first[h.cid + 1] && places[end].beg < hi) ++end;
                if (beg == end) continue;
                near.push_back({rid, beg, end});
                relevant = true;
            }
            if (!relevant) continue;

            // Align piece by piece between the unconfirmed places.
            put.clear();
            from_there.clear();
            bool have_rev = false;
            std::vector<HitAxes::Anchor> points;
            for (const auto& h : cand) {
                hits.expand(h.start, h.end, points);
                for (const auto& r : h.extra) hits.append(r.first, r.second, points);
                std::sort(points.begin(), points.end());
                if (h.rc && !have_rev) { raw_store.decode_rle_rc(rid, rev); have_rev = true; }
                const auto& R = h.rc ? rev : fwd;
                const auto& T = rle[h.cid];
                const int32_t lo = std::max<int32_t>(0, h.lo.first - h.lo.second - (int32_t)max_dg), hi = std::min<int32_t>((int32_t)T.bases.size(), h.hi.first + (L - h.hi.second) + (int32_t)max_dg);
                Placement P;
                P.cid = h.cid; P.rc = h.rc;
                ReadPlacement there;
                const uint8_t rh = raw_store.meta[rid].trio_hap, ch = contig_hap ? (*contig_hap)[P.cid] : 0u;
                if (rh != 0u && (ch == 1u || ch == 2u)) there.prior = ch == rh ? 8.0 : -8.0;
                uint32_t p = place_after(h.cid, lo);
                int32_t beg = lo, v_min = 0;
                size_t k = 0;
                bool last_ok = false; // the previous piece reached the place before this one
                for (;;) {
                    const bool more = p < first[h.cid + 1] && places[p].beg < hi;
                    const int32_t to = more ? places[p].beg : hi;
                    anc.clear();
                    while (k < points.size() && points[k].first + sp.K <= to) {
                        if (points[k].first >= beg && points[k].second >= v_min) anc.push_back({points[k].first - beg, points[k].second});
                        ++k;
                    }
                    while (k < points.size() && more && points[k].first < places[p].end) ++k;
                    carina_ext::FastAln aln;
                    bool ok = false;
                    if (to - beg >= sp.K && !anc.empty()) {
                        slice.bases.assign(T.bases, (size_t)beg, (size_t)(to - beg));
                        slice.runs.assign(T.runs.begin() + beg, T.runs.begin() + to);
                        ok = carina_ext::pol_align_rle_pair(slice, R, anc, sp.K, 2 * sp.K, eps_hpc * 4.0 + 0.025, aln, sc, gs);
                    }
                    if (ok) {
                        if (!P.cuts.empty() && P.cuts.back().v_end < 0) { // near side of the place this piece starts from
                            auto& c = P.cuts.back();
                            c.v_end = aln.v_beg - aln.u_beg;
                            c.spanned = last_ok && aln.u_beg < sp.K && c.v_end >= c.v_beg;
                            c.right = aln.v_beg;
                        }
                        v_min = aln.v_end;
                        there.add(T, beg, R, h.rc != 0u, aln);
                    }
                    if (!more) break;
                    // An alignment that stops less than a seed short of the place is carried on to it.
                    const int32_t rest = to - beg - aln.u_end;
                    last_ok = ok && rest < sp.K && aln.v_end + rest <= L;
                    P.cuts.push_back({p, last_ok ? aln.v_end + rest : v_min, -1, false, v_min, v_min});
                    beg = places[p].end;
                    ++p;
                }
                if (there.aligned.empty()) continue;
                for (auto& c : P.cuts) if (c.v_end < 0) c.v_end = c.v_beg;
                put.push_back(std::move(P));
                from_there.push_back(std::move(there));
            }
            if (put.empty()) continue;

            from.judge(from_there, (double)total, eps_hpc);
            for (size_t p = 0; p < put.size(); ++p) {
                const auto& P = put[p];
                const auto& R = P.rc ? rev : fwd;
                for (const auto& c : P.cuts) {
                    if (!c.spanned) continue;
                    ObservedSegment o;
                    o.place = c.place;
                    o.odds = (float)(P.rc ? from.odds_if_same(L - c.right, L - c.left, p) : from.odds_if_same(c.left, c.right, p));
                    if (o.odds < -30.0f) continue;
                    for (int32_t v = c.v_beg; v < c.v_end; ++v) o.seq.append((size_t)R.runs[(size_t)v], R.bases[(size_t)v]);
                    seen.push_back(std::move(o));
                }
            }
        }
    }
    // All placements are complete. Scoring distinct observations only needs
    // the segments themselves, not the read pages, seed index or run arrays.
    idx.clear();
    rle.clear();
    raw_store.release_page_cache();
    std::vector<ObservedSegment> seen;
    for (auto& v : tl_seen) { std::move(v.begin(), v.end(), std::back_inserter(seen)); v.clear(); }
    std::sort(seen.begin(), seen.end(), [](const ObservedSegment& a, const ObservedSegment& b) { return std::tie(a.place, a.seq, a.odds) < std::tie(b.place, b.seq, b.odds); });

    // Distinct sequences seen at every place, and all edit distances between them and to the present one. The distances of
    // a place are shared among threads: one long array can cost more than all other places together.
    struct Variant { size_t beg, end; }; // these reads show it
    std::vector<Variant> variants;
    std::vector<size_t> at(places.size() + 1, 0), row(places.size() + 1, 0); // first variant and first distance of a place
    for (size_t i = 0; i < seen.size(); ++i) {
        if (i > 0 && seen[i].place == seen[i - 1].place && seen[i].seq == seen[i - 1].seq) { variants.back().end = i + 1; continue; }
        variants.push_back({i, i + 1});
        ++at[(size_t)seen[i].place + 1];
    }
    for (size_t p = 0; p < places.size(); ++p) {
        row[p + 1] = row[p] + at[p + 1] * (at[p + 1] + 1) / 2;
        at[p + 1] += at[p];
    }
    std::vector<int32_t> distances(row.back()); // of the i-th variant to those before it; the last row is the present sequence
    std::vector<size_t> k_order(variants.size());
    std::iota(k_order.begin(), k_order.end(), (size_t)0);
    std::sort(k_order.begin(), k_order.end(), [&](size_t a, size_t b) {
        const size_t wa = (a + 1 - at[seen[variants[a].beg].place]) * seen[variants[a].beg].seq.size();
        const size_t wb = (b + 1 - at[seen[variants[b].beg].place]) * seen[variants[b].beg].seq.size();
        return wa > wb;
    });
    #pragma omp parallel num_threads(n_threads)
    {
        EditDistance distance;
        std::string now;
        #pragma omp for schedule(dynamic, 1)
        for (size_t idx = 0; idx < k_order.size(); ++idx) {
            const size_t k = k_order[idx];
            const uint32_t p = seen[variants[k].beg].place;
            const size_t i = k + 1 - at[p];
            if (k + 1 == at[p + 1]) now = contigs[places[p].cid].seq.substr((size_t)places[p].raw_beg, (size_t)(places[p].raw_end - places[p].raw_beg));
            const std::string& s = k + 1 < at[p + 1] ? seen[variants[k + 1].beg].seq : now;
            distance.prepare(s);
            for (size_t j = 0; j < i; ++j) distances[row[p] + i * (i - 1) / 2 + j] = distance.against_prepared(seen[variants[at[p] + j].beg].seq);
        }
    }

    // The sequence under which all reads are most likely: the best of those observed, or the present one, and what can be
    // made of it.
    std::vector<std::string> chosen(places.size());
    std::vector<uint8_t> better(places.size(), 0u);
    size_t n_spanned = 0;
    #pragma omp parallel num_threads(n_threads) reduction(+:n_spanned)
    {
    EditDistance distance;
    SequenceVotes votes;
    #pragma omp for schedule(dynamic, 1)
    for (size_t p = 0; p < places.size(); ++p) {
        const Variant* const v = variants.data() + at[p];
        const size_t n = at[p + 1] - at[p];
        if (n == 0) continue;
        ++n_spanned;
        auto apart = [&](size_t i, size_t j) { return i == j ? 0 : distances[row[p] + (i > j ? i * (i - 1) / 2 + j : j * (j - 1) / 2 + i)]; };
        const double reads = (double)(v[n - 1].end - v[0].beg) + 1.0; // and one more, seen with one edit
        std::vector<std::string> key(n); // ties do not depend on the strand
        for (size_t i = 0; i < n; ++i) key[i] = std::min(seen[v[i].beg].seq, carina::revcomp_keep_n(seen[v[i].beg].seq));
        std::vector<size_t> order(n);
        std::iota(order.begin(), order.end(), (size_t)0);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            const size_t na = v[a].end - v[a].beg, nb = v[b].end - v[b].beg;
            return na != nb ? na > nb : key[a] < key[b];
        });
        const ContigT& contig = contigs[places[p].cid];
        const std::string present = contig.seq.substr((size_t)places[p].raw_beg, (size_t)(places[p].raw_end - places[p].raw_beg));
        // What it costs (nats) to suppose a sequence here from which the others differ by so many edits: a read from here
        // shows it with a number of edits that is geometrically distributed, about the mean under which all reads are most
        // likely, but no smaller one than reads have anywhere. `per_edit`: what one costs then.
        double per_edit = 0.0;
        const double errors = std::max(1.0 / reads, eps_hpc * (double)present.size());
        auto cost = [&](const std::vector<int32_t>& edits_of, double best) {
            double least = best;
            const int32_t far = *std::max_element(edits_of.begin(), edits_of.end());
            for (double mean = errors; ; mean *= 2.0) {
                const double edit = std::log1p(1.0 / mean);
                double c = reads * std::log1p(mean) + edit;
                for (size_t j : order) {
                    if (c >= least) break;
                    const double away = edit * edits_of[j];
                    if (away == 0.0) continue;
                    // ln (1 + e^odds) - ln (1 + e^(odds - away)), also for odds beyond the range of e^x
                    for (size_t k = v[j].beg; k < v[j].end; ++k) c += away + log_one_plus_exp(-(double)seen[k].odds) - log_one_plus_exp(away - (double)seen[k].odds);
                }
                if (c < least) { least = c; per_edit = edit; }
                if (mean >= (double)far) return least;
            }
        };
        // And that its words are not confirmed, by reads that end within it either: every one that shares nothing with the others is
        // as unlikely as they are in the contigs.
        const std::string before = contig.seq.substr((size_t)std::max<int64_t>(0, places[p].raw_beg - (kWitness - 1)), (size_t)std::min<int64_t>(places[p].raw_beg, kWitness - 1)), behind = contig.seq.substr((size_t)places[p].raw_end, (size_t)kWitness - 1);
        std::string around;
        auto not_confirmed = [&](const std::string& s) {
            size_t words = 0;
            around.assign(before).append(s).append(behind);
            each_unconfirmed(around, support, [&](size_t) { ++words; });
            return -std::log(unconfirmed) * (double)words / (double)kWitness;
        };
        std::vector<int32_t> by(n), now(n);
        auto from = [&](size_t i) { for (size_t j = 0; j < n; ++j) now[j] = apart(i, j); };
        from(n);
        by = now;
        double best = cost(by, HUGE_VAL) + not_confirmed(present);
        const double enough = best - std::log((double)n + 1.0); // the best of so many sequences is better by chance
        size_t pick = n;
        for (size_t i : order) {
            from(i);
            double c = cost(now, best);
            if (!(c < best)) continue;
            c += not_confirmed(seen[v[i].beg].seq);
            if (c < best - 1e-9) { best = c; pick = i; by = now; }
        }
        std::string s = pick < n ? seen[v[pick].beg].seq : present;
        for (;;) { // what most of the reads from here show where they are aligned with it, for as long as they become likelier
            cost(by, HUGE_VAL);
            votes.start(s);
            for (size_t j = 0; j < n; ++j) {
                double weight = 0.0; // how many of its reads are from here
                for (size_t k = v[j].beg; k < v[j].end; ++k) weight += 1.0 / (1.0 + std::exp(per_edit * by[j] - (double)seen[k].odds));
                if (weight > 1e-3) votes.add(seen[v[j].beg].seq, by[j], weight);
            }
            std::string next = votes.consensus();
            if (next == s) break;
            for (size_t j = 0; j < n; ++j) now[j] = distance(seen[v[j].beg].seq, next);
            const double c = cost(now, HUGE_VAL) + not_confirmed(next);
            if (!(c < best - 1e-9)) break;
            best = c;
            by = now;
            s = std::move(next);
        }
        if (s == present || !(best < enough)) continue;
        // To repair a stretch one read may do. That much more is there, or less, than reads of one sequence differ takes as many
        // that agree on it as a consensus: every read of a satellite goes on differently.
        auto alike = [&](int32_t edits, size_t length) { return (double)edits <= std::max(31.0, (eps_hpc * 4.0 + 0.025) * (double)length); };
        if (pick < n && !alike(apart(pick, n), std::max(s.size(), present.size()))) {
            double agree = 0.0;
            for (size_t j = 0; j < n; ++j) {
                if (alike(by[j], std::max(s.size(), seen[v[j].beg].seq.size()))) for (size_t k = v[j].beg; k < v[j].end; ++k) agree += 1.0 / (1.0 + std::exp(per_edit * by[j] - (double)seen[k].odds));
            }
            if (agree < (double)kConsensus) continue;
        }
        chosen[p] = std::move(s);
        better[p] = 1u;
    }
    }
    st.n_spanned = n_spanned;
    std::vector<uint32_t> before(places.size() + 1, 0u); // marked places before each one
    auto holds = [&](const Near& x) { return before[x.end] > before[x.beg]; };
    auto count = [&](const std::vector<uint8_t>& mark) { for (size_t p = 0; p < places.size(); ++p) before[p + 1] = before[p] + mark[p]; };
    count(better);
    std::vector<uint8_t> again = better;
    for (const auto& v : tl_near) for (const auto& x : v) if (holds(x)) std::fill(again.begin() + x.beg, again.begin() + x.end, 1u);
    count(again);
    readers.clear();
    for (const auto& v : tl_near) for (const auto& x : v) if (holds(x)) readers.push_back(x.rid);
    std::sort(readers.begin(), readers.end());
    readers.erase(std::unique(readers.begin(), readers.end()), readers.end());
    int64_t shift = 0; // how far the rest of the contig moves
    for (uint32_t p = 0; p < places.size(); ++p) {
        if (p == first[places[p].cid]) shift = 0;
        if (!again[p]) continue;
        const int64_t beg = places[p].raw_beg + shift, was = places[p].raw_end - places[p].raw_beg, now = better[p] ? (int64_t)chosen[p].size() : was;
        open.push_back({places[p].cid, beg, beg + now});
        if (!better[p]) continue;
        ++st.n_changed;
        shift += now - was;
        st.bases_changed += (uint64_t)std::max(was, now);
    }
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (size_t c = 0; c < C; ++c) {
        std::string s;
        size_t from = 0;
        for (uint32_t p = first[c]; p < first[c + 1]; ++p) {
            if (!better[p]) continue;
            s.append(contigs[c].seq, from, (size_t)places[p].raw_beg - from);
            s += chosen[p];
            from = (size_t)places[p].raw_end;
        }
        if (from == 0) continue;
        s.append(contigs[c].seq, from, std::string::npos);
        contigs[c].seq.swap(s);
    }
    return st;
}

// Returns how many tokens there have to be beside a place for reads to be anchored in.
template <typename ContigT>
inline int32_t settle_on_likeliest_reads(
    std::vector<ContigT>& contigs,
    const carina_ext::PackedReadStore& raw_store,
    const std::vector<uint8_t>* contig_hap,
    const ReadSupport& support,
    double eps_hpc,
    int n_threads,
    std::vector<uint8_t>* contig_flipped = nullptr
) {
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<uint8_t> rewritten(contigs.size(), 0u);
    size_t n_places = 0, n_spanned = 0, n_changed = 0;
    uint64_t bases = 0;
    int passes = 0;
    int32_t anchored = 0;
    double unconfirmed = 0.5;
    auto run_frame = [&](std::vector<ContigRange> seed_open) {
        std::vector<uint32_t> readers(raw_store.size());
        std::iota(readers.begin(), readers.end(), 0u);
        std::vector<ContigRange> open = std::move(seed_open);
        for (size_t last = SIZE_MAX; ; ) { // for as long as fewer and fewer places change
            const auto s = settle_once(contigs, raw_store, contig_hap, support, eps_hpc, n_threads, readers, open, unconfirmed);
            if (++passes == 1) { n_places = s.n_places; n_spanned = s.n_spanned; anchored = s.anchored; }
            n_changed += s.n_changed;
            bases += s.bases_changed;
            for (const auto& r : open) rewritten[r.cid] = 1u;
            if (s.n_changed == 0 || s.n_changed >= last) break;
            last = s.n_changed;
        }
    };
    run_frame({});
    // Frame 2 strictly for circular contigs: cut at the exact opposite L/2 seam (independent of
    // canonical homopolymer origin shifts) reusing the already-built ReadSupport k-mer filters.
    std::vector<ContigRange> circ_open;
    for (size_t c = 0; c < contigs.size(); ++c) {
        if (contigs[c].is_circular && contigs[c].seq.size() >= 2) {
            auto& cs = contigs[c].seq;
            const size_t hh = cs.size() / 2;
            cs = cs.substr(hh) + cs.substr(0, hh);
            circ_open.push_back({(uint32_t)c, 0, (int64_t)cs.size()});
        }
    }
    if (!circ_open.empty()) run_frame(std::move(circ_open));
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
    for (size_t c = 0; c < contigs.size(); ++c) {
        if (rewritten[c] || contigs[c].is_circular) {
            bool flipped = false;
            contigs[c].seq = carina::canonicalize_contig(contigs[c].seq, contigs[c].is_circular, &flipped);
            if (flipped && contig_flipped && c < contig_flipped->size()) (*contig_flipped)[c] ^= 1u;
        }
    }
    std::cerr << "[CARINA-EXT-POL] Likeliest reads in " << std::fixed << std::setprecision(2)
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << "s | unconfirmed places=" << n_places
              << " spanned=" << n_spanned << " replaced=" << n_changed << " span_changed=" << bases << " passes=" << passes << "\n";
    return anchored;
}
} // namespace carina::v10
