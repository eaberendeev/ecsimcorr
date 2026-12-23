#pragma once
#include "grid/domain.h"
#include "utils/containers.h"

// Planar electrodes on Yee nodes. For quadratic rho and transverse J only
// one exterior layer overlaps. Normal edges are shifted by half a cell.
// Apply once to the raw deposit, BEFORE the open/Dirichlet mask.
inline void fold_image_z(Field3d& f, const Domain& domain) {
    if (!domain.image_z) {
        return;
    }
    const int lo = GHOST_CELLS, hi = lo + domain.num_cells().z();
#pragma omp parallel for
    for (int i = 0; i < domain.size().x(); ++i) {
        for (int j = 0; j < domain.size().y(); ++j) {
            for (int wall : {lo, hi}) {
                const int s = wall == lo ? 1 : -1;
                for (int d = 0; d < std::min(2, f.nd()); ++d) {
                    f(i, j, wall + s, d) -= f(i, j, wall - s, d);
                    f(i, j, wall, d) = 0;
                    f(i, j, wall - s, d) = 0;
                }
                if (f.nd() == 3) {
                    const int inner = wall == lo ? lo : hi - 1;
                    f(i, j, inner, 2) += f(i, j, inner - s, 2);
                    f(i, j, inner - s, 2) = 0;
                }
            }
        }
    }
}
