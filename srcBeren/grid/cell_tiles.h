#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <iterator>
#include <vector>

#include "core/indexing.h"
#include "core/types.h"

// Storage cells in 3D tiles of `width` interior cells along each axis (ghost cells
// go to the end tiles, the rest to the last tile). Tiling all three axes ensures
// ample parallelism and balanced work even for sparse plasmas (cylinders, beams)
// and multi-rank subdomains. Tiles alternate two colors along each axis; across a
// periodic boundary the last tile is next to the first one (color 0), so an odd
// tile count gives the last tile a third color.
// A cell that writes the nodes from l cells below to r cells above it, with
// l + r <= width, never shares a node with a cell of another tile of its color:
// tiles of one color are processed in parallel without atomics, colors one
// after another.
class CellTiles {
   public:
    CellTiles(const Vector3I& storage_cells, const Vector3I& interior_cells, int width, int /*threads*/ = 1) {
        assert(width >= 2 && "same-color tiles must be two cells apart");
        for (int a = 0; a < 3; ++a) {
            starts_[a] = axis_tiles(storage_cells[a], interior_cells[a], width);
        }
        tiles_ = Vector3I(std::ssize(starts_[0]) - 1, std::ssize(starts_[1]) - 1, std::ssize(starts_[2]) - 1);
    }

    // All global tiles grouped by color (built lazily on demand).
    std::array<std::vector<Vector3I>, 27> colors() const {
        std::array<std::vector<Vector3I>, 27> out;
        for (int tx = 0; tx < tiles_.x(); ++tx) {
            const int cx = tile_color(tx, tiles_.x());
            for (int ty = 0; ty < tiles_.y(); ++ty) {
                const int cy = tile_color(ty, tiles_.y());
                for (int tz = 0; tz < tiles_.z(); ++tz) {
                    const int color = (cx * 3 + cy) * 3 + tile_color(tz, tiles_.z());
                    out[color].emplace_back(tx, ty, tz);
                }
            }
        }
        return out;
    }

    // Tiles intersecting [box_begin, box_end) that contain at least one cell
    // where `has_work(x, y, z)` is true, grouped by color.
    template <typename HasWork>
    std::array<std::vector<Vector3I>, 27> active_colors_in(const Vector3I& box_begin, const Vector3I& box_end,
                                                           const HasWork& has_work) const {
        std::array<std::vector<Vector3I>, 27> out;
        const auto axis_range = [&](int a) -> std::pair<int, int> {
            int t0 = 0;
            while (t0 < tiles_[a] && starts_[a][t0 + 1] <= box_begin[a]) {
                ++t0;
            }
            int t1 = t0;
            while (t1 < tiles_[a] && starts_[a][t1] < box_end[a]) {
                ++t1;
            }
            return {t0, t1};
        };
        const std::pair<int, int> tx_range = axis_range(0);
        const std::pair<int, int> ty_range = axis_range(1);
        const std::pair<int, int> tz_range = axis_range(2);
        const int tx0 = tx_range.first;
        const int tx1 = tx_range.second;
        const int ty0 = ty_range.first;
        const int ty1 = ty_range.second;
        const int tz0 = tz_range.first;
        const int tz1 = tz_range.second;
        for (int tx = tx0; tx < tx1; ++tx) {
            const int cx = tile_color(tx, tiles_.x());
            const int x0 = std::max(starts_[0][tx], box_begin.x());
            const int x1 = std::min(starts_[0][tx + 1], box_end.x());
            for (int ty = ty0; ty < ty1; ++ty) {
                const int cy = tile_color(ty, tiles_.y());
                const int y0 = std::max(starts_[1][ty], box_begin.y());
                const int y1 = std::min(starts_[1][ty + 1], box_end.y());
                for (int tz = tz0; tz < tz1; ++tz) {
                    const int z0 = std::max(starts_[2][tz], box_begin.z());
                    const int z1 = std::min(starts_[2][tz + 1], box_end.z());
                    bool active = false;
                    for (int x = x0; x < x1 && !active; ++x) {
                        for (int y = y0; y < y1 && !active; ++y) {
                            for (int z = z0; z < z1; ++z) {
                                if (has_work(x, y, z)) {
                                    active = true;
                                    break;
                                }
                            }
                        }
                    }
                    if (active) {
                        const int color = (cx * 3 + cy) * 3 + tile_color(tz, tiles_.z());
                        out[color].emplace_back(tx, ty, tz);
                    }
                }
            }
        }
        return out;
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
    Vector3I tiles_{1, 1, 1};
};
