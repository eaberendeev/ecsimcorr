#pragma once

// Mass-matrix deposition of one population of markers, a template over the
// caller's point and response functions (see SimulationEccapfim).

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>

#include "eccapfim_mass_blocks.h"
#include "runtime/profiler.h"
#include "simulation_eccapfim.h"

template <typename Points, typename Point, typename Response>
void SimulationEccapfim::deposit_mass_source(int cells, const Points& points, const Point& point,
                                             const Response& response) {
    RECORD_TIMER;
    const Vector3I n = domain.num_cells();
    const int grid_cells = n.x() * n.y() * n.z();

    // Points per grid cell, then their (marker cell, index) grouped by grid cell.
    std::vector<int64_t> begin(grid_cells + 1, 0);
#pragma omp parallel for schedule(dynamic, 16)
    for (int cell = 0; cell < cells; ++cell)
        for (int index = 0; index < points(cell); ++index) {
            const int target = mass_cell(point(cell, index));
#pragma omp atomic update
            ++begin[target + 1];
        }
    std::partial_sum(begin.begin(), begin.end(), begin.begin());

    std::vector<int64_t> next(begin.begin(), begin.end() - 1);
    std::vector<std::pair<int, int>> entries(begin.back());
#pragma omp parallel for schedule(dynamic, 16)
    for (int cell = 0; cell < cells; ++cell)
        for (int index = 0; index < points(cell); ++index) {
            const int target = mass_cell(point(cell, index));
            int64_t slot;
#pragma omp atomic capture
            slot = next[target]++;
            entries[slot] = {cell, index};
        }

    // Each grid cell is one task; its points are sorted for a reproducible sum.
    if (mass_matrix_linear_)
        deposit_mass_cells<2>(begin, entries, point, response);
    else
        deposit_mass_cells<3>(begin, entries, point, response);
}

template <int Across, typename Point, typename Response>
void SimulationEccapfim::deposit_mass_cells(const std::vector<int64_t>& begin,
                                            std::vector<std::pair<int, int>>& entries, const Point& point,
                                            const Response& response) {
    // A node behind a wall (the S2 weights of a particle next to it reach
    // there) has no row; a Dirichlet row keeps the identity of the Maxwell
    // operator.
    const auto row_of = [&](const int node[3], int component) {
        const int row = reduced_dof(node[0] + GHOST_CELLS, node[1] + GHOST_CELLS, node[2] + GHOST_CELLS, component);
        return row >= 0 && electric_free_[row] != 0 ? row : -1;
    };
    for (const std::vector<int>& group : mass_color_groups()) {
#pragma omp parallel
        {
            eccapfim_mass::CellBlocks<Across> blocks;
#pragma omp for schedule(dynamic, 1)
            for (size_t g = 0; g < group.size(); ++g) {
                const int target = group[g];
                const std::vector<std::pair<int, int>>::iterator first = entries.begin() + begin[target];
                const std::vector<std::pair<int, int>>::iterator last = entries.begin() + begin[target + 1];
                std::sort(first, last);
                for (std::vector<std::pair<int, int>>::iterator e = first; e != last; ++e) {
                    const Vector3R position = point(e->first, e->second);
                    blocks.add(domain.to_cell_coordinates(position), response(position));
                }
                blocks.flush(stencil_operator_, row_of);
            }
        }
    }
}
