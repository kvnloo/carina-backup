#pragma once
// What errors look like, and what copies that differ, at places where reads differ in length (see length_places.hpp).

#include <array>
#include <cstddef>
#include <iomanip>
#include <sstream>
#include <string>

#include "site_law.hpp"

namespace carina::v10 {

struct LengthLaws {
    static constexpr int kRepeats = 5; // classes of places by the tandem repeat there: none of 8 runs or more, of up to 15, 31, 63, or longer
    static constexpr int kSteps = 8;   // classes of steps: 1 run, 2 or 3, 4 to 7, and so on
    std::array<SiteLaw, kRepeats> of;
    using Counts = std::array<SiteCounts, kRepeats>;
    template <class Do> void each(const Do& apply) {
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t r = 0; r < of.size(); ++r) apply(of[r], r);
    }
    void widen(int reads) { each([&](SiteLaw& law, size_t) { law.widen(reads); }); }
    void learn(const Counts& seen) { each([&](SiteLaw& law, size_t r) { law.learn(seen[r]); }); }
    void learn_company(const Counts& seen) { each([&](SiteLaw& law, size_t r) { law.learn_company(seen[r]); }); }
    void learn_chance(const Counts& seen) { each([&](SiteLaw& law, size_t r) { law.learn_chance(seen[r]); }); }
    std::string summary() const { // variants, and errors that a tenth of the reads repeat
        std::ostringstream o;
        o << std::scientific << std::setprecision(1) << " lengths=";
        for (const SiteLaw& law : of) o << (&law == &of[0] ? "" : ",") << law.variants() << "/" << law.repeated(0.1);
        return o.str();
    }
};

} // namespace carina::v10
