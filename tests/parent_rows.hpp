#pragma once

#include "carina/carina_ext_store.hpp"

namespace parent_rows {
using Rows = std::vector<std::vector<uint64_t>>;

inline void freeze(Rows& rows, carina_ext::TrioYakFilter& trio) {
    trio.fbuckets.resize(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        auto& v = rows[i];
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        trio.fbuckets[i].assign(v);
    }
}

inline Rows unpack(const carina_ext::TrioYakFilter& trio) {
    Rows out;
    for (const auto& b : trio.fbuckets) out.push_back(b.entries());
    return out;
}
} // namespace parent_rows
