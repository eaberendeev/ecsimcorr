#pragma once

#include <algorithm>
#include <array>
#include <cassert>

#include "core/vector3.h"

// Canonical coupling footprint of one Linear particle response row. The table is
// shared by response.cpp (pattern construction) and the packed predictor plan so
// both use the same slot order.
namespace response_couplings {
constexpr int coupling_width = 123;

namespace detail {
constexpr int box_extent = 5;   // offsets -2..2 per axis
constexpr int box_entries = 3 * box_extent * box_extent * box_extent;

// Node offsets from a row of component c1 to the columns of component c2 that one
// Linear particle couples: [-1,1] per axis, [-1,2] along c1 and [-2,1] along c2
// when the components differ.
inline void coupling_box(int c1, int c2, Vector3I& lo, Vector3I& hi) {
    for (int a = 0; a < 3; ++a) {
        lo[a] = (a == c2 && a != c1) ? -2 : -1;
        hi[a] = (a == c1 && a != c2) ? 2 : 1;
    }
}

inline int box_index(int c2, const Vector3I& offset) {
    return ((c2 * box_extent + offset.x() + 2) * box_extent + offset.y() + 2) * box_extent + offset.z() + 2;
}

// Couplings of a row of component c1 as (dx, dy, dz, c2), sorted in the order of
// a regular row: nodes by x, y, z and then the component.
inline std::array<std::array<int, 4>, coupling_width> make_couplings(int c1) {
    std::array<std::array<int, 4>, coupling_width> keys;
    int count = 0;
    for (int c2 = 0; c2 < 3; ++c2) {
        Vector3I lo;
        Vector3I hi;
        coupling_box(c1, c2, lo, hi);
        for (int dx = lo.x(); dx <= hi.x(); ++dx) {
            for (int dy = lo.y(); dy <= hi.y(); ++dy) {
                for (int dz = lo.z(); dz <= hi.z(); ++dz) {
                    assert(count < coupling_width);
                    keys[count] = {dx, dy, dz, c2};
                    ++count;
                }
            }
        }
    }
    assert(count == coupling_width);
    std::sort(keys.begin(), keys.end());
    return keys;
}

inline std::array<int, box_entries> make_canonical_positions(
    const std::array<std::array<int, 4>, coupling_width>& keys) {
    std::array<int, box_entries> positions;
    positions.fill(-1);
    for (int p = 0; p < coupling_width; ++p) {
        positions[box_index(keys[p][3], Vector3I(keys[p][0], keys[p][1], keys[p][2]))] = p;
    }
    return positions;
}

}   // namespace detail

using CouplingRow = std::array<std::array<int, 4>, coupling_width>;
using PositionTable = std::array<std::array<int, detail::box_entries>, 3>;

inline const CouplingRow& couplings(int component) {
    static const std::array<CouplingRow, 3> table{detail::make_couplings(0), detail::make_couplings(1),
                                                  detail::make_couplings(2)};
    return table[component];
}

inline const PositionTable& positions() {
    static const PositionTable table{detail::make_canonical_positions(couplings(0)),
                                     detail::make_canonical_positions(couplings(1)),
                                     detail::make_canonical_positions(couplings(2))};
    return table;
}
}   // namespace response_couplings
