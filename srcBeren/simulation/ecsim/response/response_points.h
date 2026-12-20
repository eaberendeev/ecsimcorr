#pragma once

#include <omp.h>

#include <vector>

#include "grid/cell_tiles.h"
#include "response_kernels.h"
#include "runtime/profiler.h"

namespace ecsim_response {
// Adds the block of the storage cell `storage_cell` to the rows of `response`
// (pattern of response_pattern(), layout `layout`).
void add_cell_block(const Vector3I& storage_cell, const Block& block, const Domain& domain,
                    const std::vector<int>& unknown_index, const ResponseLayout& layout, Operator& response);

// The response of markers that are not Crank-Nicolson particles, each with its
// own 3x3 tensor T = (dt/2) dJ/dE for a uniform E at its position:
// `cell_points(storage_cell, block)` adds its markers of that storage cell
// (`cells`: the storage cell grid) to `block` with update_point() and returns
// whether it added any. Cells are taken in colored tiles as in accumulate_species, the markers
// of a cell are summed into one block and its rows written once.
template <typename CellPoints>
void accumulate_points(const Vector3I& cells, const CellPoints& cell_points, const Domain& domain,
                       const std::vector<int>& unknown_index, const ResponseLayout& layout, Operator& response) {
    RECORD_TIMER;
    const CellTiles tiles(cells, domain.num_cells(), 2, omp_get_max_threads());
#pragma omp parallel
    {
        Block block;
        for (const std::vector<Vector3I>& tiles_of_color : tiles.colors()) {
#pragma omp for schedule(dynamic, 1)
            for (int t = 0; t < static_cast<int>(tiles_of_color.size()); ++t) {
                tiles.for_each_cell(tiles_of_color[t], [&](const Vector3I& cell) {
                    block.setZero();
                    if (cell_points(cell, block)) {
                        add_cell_block(cell, block, domain, unknown_index, layout, response);
                    }
                });
            }
        }
    }
}
}   // namespace ecsim_response
