#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <iterator>
#include <vector>

#include "core/indexing.h"
#include "core/types.h"

// Storage cells in tiles of `width` interior cells along x and y (ghost cells
// go to the end tiles, the rest to the last tile). Along z a tile takes the
// full column, or a part of it when x and y give fewer than
// min_tiles_per_thread tiles of one color per thread: in a cylinder or a
// sparse plasma a large share of tiles is empty. Tiles alternate two colors
// along each axis. Across a periodic boundary the last tile is next to the
// first one (color 0): with an odd tile count the last tile gets a third color.
// A cell that writes the nodes from l cells below to r cells above it, with
// l + r <= width, never shares a node with a cell of another tile of its color:
// tiles of one color are processed in parallel without atomics, colors one
// after another.
class CellTiles {
   public:
    static constexpr int min_tiles_per_thread = 8;

    CellTiles(const Vector3I& storage_cells, const Vector3I& interior_cells, int width, int threads) {
        assert(width >= 2 && "same-color tiles must be two cells apart");
        for (int a = 0; a < 2; ++a) {
            starts_[a] = axis_tiles(storage_cells[a], interior_cells[a], width);
        }
        // z tiles alternate colors too, so a z tile count of 2m multiplies the
        // tiles of one color by m.
        const int xy_tiles_of_color = std::ssize(starts_[0]) / 2 * (std::ssize(starts_[1]) / 2);
        const int wanted = min_tiles_per_thread * threads;
        const int z_pairs = (wanted + xy_tiles_of_color - 1) / xy_tiles_of_color;
        if (z_pairs <= 1) {
            starts_[2] = {0, storage_cells.z()};
        } else {
            starts_[2] =
                axis_tiles(storage_cells.z(), interior_cells.z(), std::max(width, interior_cells.z() / (2 * z_pairs)));
        }

        const Vector3I tiles(std::ssize(starts_[0]) - 1, std::ssize(starts_[1]) - 1, std::ssize(starts_[2]) - 1);
        for (int tx = 0; tx < tiles.x(); ++tx) {
            for (int ty = 0; ty < tiles.y(); ++ty) {
                for (int tz = 0; tz < tiles.z(); ++tz) {
                    const int color =
                        (tile_color(tx, tiles.x()) * 3 + tile_color(ty, tiles.y())) * 3 + tile_color(tz, tiles.z());
                    colors_[color].emplace_back(tx, ty, tz);
                }
            }
        }
    }

    // Tiles by color, three colors per axis.
    const std::array<std::vector<Vector3I>, 27>& colors() const {
        return colors_;
    }

    bool intersects(const Vector3I& tile, const Vector3I& box_begin, const Vector3I& box_end) const {
        return starts_[0][tile.x()] < box_end.x() && starts_[0][tile.x() + 1] > box_begin.x() &&
               starts_[1][tile.y()] < box_end.y() && starts_[1][tile.y() + 1] > box_begin.y() &&
               starts_[2][tile.z()] < box_end.z() && starts_[2][tile.z() + 1] > box_begin.z();
    }

    template <typename Visit>
    void for_each_cell(const Vector3I& tile, const Visit& visit) const {
        for (int x = starts_[0][tile.x()]; x < starts_[0][tile.x() + 1]; ++x) {
            for (int y = starts_[1][tile.y()]; y < starts_[1][tile.y() + 1]; ++y) {
                for (int z = starts_[2][tile.z()]; z < starts_[2][tile.z() + 1]; ++z) {
                    visit(Vector3I(x, y, z));
                }
            }
        }
    }

    template <typename Visit>
    void for_each_cell_in(const Vector3I& tile, const Vector3I& box_begin, const Vector3I& box_end,
                          const Visit& visit) const {
        const int x0 = std::max(starts_[0][tile.x()], box_begin.x());
        const int x1 = std::min(starts_[0][tile.x() + 1], box_end.x());
        const int y0 = std::max(starts_[1][tile.y()], box_begin.y());
        const int y1 = std::min(starts_[1][tile.y() + 1], box_end.y());
        const int z0 = std::max(starts_[2][tile.z()], box_begin.z());
        const int z1 = std::min(starts_[2][tile.z() + 1], box_end.z());
        for (int x = x0; x < x1; ++x) {
            for (int y = y0; y < y1; ++y) {
                for (int z = z0; z < z1; ++z) {
                    visit(Vector3I(x, y, z));
                }
            }
        }
    }

   private:
    // Returns the tile starts in storage cells and the end of the storage range.
    static std::vector<int> axis_tiles(int storage_cells, int interior_cells, int width) {
        const int tiles = std::max(1, interior_cells / width);
        std::vector<int> starts(tiles + 1);
        starts[0] = 0;
        for (int t = 1; t < tiles; ++t) {
            starts[t] = GHOST_CELLS + width * t;
        }
        starts[tiles] = storage_cells;
        return starts;
    }

    static int tile_color(int tile, int tiles) {
        const bool odd_last = tiles % 2 == 1 && tiles > 1 && tile == tiles - 1;
        return odd_last ? 2 : tile % 2;
    }

    std::array<std::vector<int>, 3> starts_;
    std::array<std::vector<Vector3I>, 27> colors_;
};
