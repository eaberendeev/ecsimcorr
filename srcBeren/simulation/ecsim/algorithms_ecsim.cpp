#include "algorithms_ecsim.h"

#include "coupling/field_bricks.h"
#include "coupling/gather.h"
#include "particles/boris_pusher.h"

namespace algorithmsECSIM {
namespace {

constexpr int kPushBatchSize = 16;
constexpr int kBrickThreshold = 8;

struct alignas(64) PushOctantBatch {
    alignas(64) double fx[kPushBatchSize];
    alignas(64) double fy[kPushBatchSize];
    alignas(64) double fz[kPushBatchSize];
    alignas(64) double fx05[kPushBatchSize];
    alignas(64) double fy05[kPushBatchSize];
    alignas(64) double fz05[kPushBatchSize];
    alignas(64) double vx[kPushBatchSize];
    alignas(64) double vy[kPushBatchSize];
    alignas(64) double vz[kPushBatchSize];
    int slot[kPushBatchSize];
    int count = 0;
};

inline double trilinear8(double x0, double x1, double y0, double y1, double z0, double z1, const double c[8]) noexcept {
    return x0 * (y0 * (z0 * c[0] + z1 * c[1]) + y1 * (z0 * c[2] + z1 * c[3])) +
           x1 * (y0 * (z0 * c[4] + z1 * c[5]) + y1 * (z0 * c[6] + z1 * c[7]));
}

// Vectorized linear Yee gather + Boris velocity push for particles sharing one octant.
// Delegates the velocity update to borisPusher::updated_velocity so the physics formula
// lives in one place.
template <int N>
void flush_push_batch(const PushOctantBatch& b, int count, coupling::Octant oct,
                      const coupling::LinearElectricBrick& e_brick, const coupling::MagneticBrick& b_brick,
                      double alpha, ParticleBin& bin) noexcept {
    const int n = (N > 0) ? N : count;
    double ex8[8];
    double ey8[8];
    double ez8[8];
    double bx8[8];
    double by8[8];
    double bz8[8];
    e_brick.extract_octant(oct.x, oct.y, oct.z, ex8, ey8, ez8);
    b_brick.extract_octant(oct.x, oct.y, oct.z, bx8, by8, bz8);

    alignas(64) double ovx[kPushBatchSize];
    alignas(64) double ovy[kPushBatchSize];
    alignas(64) double ovz[kPushBatchSize];
#pragma omp simd
    for (int l = 0; l < n; ++l) {
        const double sx1 = b.fx[l];
        const double sx0 = 1.0 - sx1;
        const double sy1 = b.fy[l];
        const double sy0 = 1.0 - sy1;
        const double sz1 = b.fz[l];
        const double sz0 = 1.0 - sz1;
        const double sx05_1 = b.fx05[l];
        const double sx05_0 = 1.0 - sx05_1;
        const double sy05_1 = b.fy05[l];
        const double sy05_0 = 1.0 - sy05_1;
        const double sz05_1 = b.fz05[l];
        const double sz05_0 = 1.0 - sz05_1;

        const double ex = trilinear8(sx05_0, sx05_1, sy0, sy1, sz0, sz1, ex8);
        const double ey = trilinear8(sx0, sx1, sy05_0, sy05_1, sz0, sz1, ey8);
        const double ez = trilinear8(sx0, sx1, sy0, sy1, sz05_0, sz05_1, ez8);
        const double bx = trilinear8(sx0, sx1, sy05_0, sy05_1, sz05_0, sz05_1, bx8);
        const double by = trilinear8(sx05_0, sx05_1, sy0, sy1, sz05_0, sz05_1, by8);
        const double bz = trilinear8(sx05_0, sx05_1, sy05_0, sy05_1, sz0, sz1, bz8);
        borisPusher::updated_velocity_components(b.vx[l], b.vy[l], b.vz[l], alpha, ex, ey, ez, bx, by, bz, ovx[l],
                                                 ovy[l], ovz[l]);
    }

    double* pvx = bin.vx();
    double* pvy = bin.vy();
    double* pvz = bin.vz();
    for (int l = 0; l < n; ++l) {
        const int idx = b.slot[l];
        pvx[idx] = ovx[l];
        pvy[idx] = ovy[l];
        pvz[idx] = ovz[l];
    }
}

void push_bin_octant_simd(ParticleBin& bin, int ix, int iy, int iz, const CellCoordMapper& coords,
                          const Field3d& fieldEp, const Field3d& fieldB, double alpha) noexcept {
    coupling::LinearElectricBrick e_brick;
    coupling::MagneticBrick b_brick;
    e_brick.load(fieldEp, ix, iy, iz);
    b_brick.load(fieldB, ix, iy, iz);

    const double ox_d = static_cast<double>(ix - GHOST_CELLS);
    const double oy_d = static_cast<double>(iy - GHOST_CELLS);
    const double oz_d = static_cast<double>(iz - GHOST_CELLS);
    const double* px = bin.x();
    const double* py = bin.y();
    const double* pz = bin.z();
    const double* pvx = bin.vx();
    const double* pvy = bin.vy();
    const double* pvz = bin.vz();

    PushOctantBatch batches[8];
    const int n = static_cast<int>(bin.size());
    for (int i = 0; i < n; ++i) {
        double ux = 0.0;
        double uy = 0.0;
        double uz = 0.0;
        coords.to_cell(px[i], py[i], pz[i], ux, uy, uz);
        const double sx = ux - 0.5;
        const double sy = uy - 0.5;
        const double sz = uz - 0.5;
        const coupling::Octant oct{sx < ox_d ? 0 : 1, sy < oy_d ? 0 : 1, sz < oz_d ? 0 : 1};
        PushOctantBatch& b = batches[oct.index()];
        const int slot = b.count++;
        b.fx[slot] = ux - ox_d;
        b.fy[slot] = uy - oy_d;
        b.fz[slot] = uz - oz_d;
        b.fx05[slot] = sx - (ox_d - (1 - oct.x));
        b.fy05[slot] = sy - (oy_d - (1 - oct.y));
        b.fz05[slot] = sz - (oz_d - (1 - oct.z));
        b.vx[slot] = pvx[i];
        b.vy[slot] = pvy[i];
        b.vz[slot] = pvz[i];
        b.slot[slot] = i;
        if (b.count == kPushBatchSize) {
            flush_push_batch<kPushBatchSize>(b, kPushBatchSize, oct, e_brick, b_brick, alpha, bin);
            b.count = 0;
        }
    }
    for (int oct_idx = 0; oct_idx < 8; ++oct_idx) {
        if (batches[oct_idx].count > 0) {
            flush_push_batch<0>(batches[oct_idx], batches[oct_idx].count, coupling::Octant::from_index(oct_idx),
                                e_brick, b_brick, alpha, bin);
        }
    }
}

}   // namespace

void predict_velocity_impl_linear(ParticlesArray& particles, const Field3d& fieldEp, const Field3d& fieldB,
                                  const double dt) {
    RECORD_TIMER;
    const double alpha = dt * (particles.charge() / particles.mass());
    const Domain& domain = particles.get_domain();
    require_gather_grid(fieldEp, domain.grid);
    require_gather_grid(fieldB, domain.grid);
    const CellCoordMapper coords(domain.cell_size());
    CellArray<ParticleBin>& cells = particles.cells();
    const int local_cells = static_cast<int>(cells.local_size());

#pragma omp parallel for schedule(dynamic, 32)
    for (int lc = 0; lc < local_cells; ++lc) {
        ParticleBin& bin = cells.data()[lc];
        const int n = static_cast<int>(bin.size());
        if (n == 0) {
            continue;
        }
        // For sparse cells, direct Yee gather avoids loading a 90-value L1 brick.
        if (n < kBrickThreshold) {
            for (int i = 0; i < n; ++i) {
                const Vector3R coord = domain.to_cell_coordinates(bin.coord(i));
                const Stencil3D<2> no = make_point_stencil<ShapeType::Linear>(coord);
                const Stencil3D<2> sh = make_point_stencil<ShapeType::Linear>(coord, Vector3R::Constant(0.5));
                bin.set_velocity(i, borisPusher::updated_velocity(bin.velocity(i), alpha, interpolateE(fieldEp, no, sh),
                                                                  interpolateB(fieldB, no, sh)));
            }
            continue;
        }
        const Vector3I gc = cells.global_coords(lc);
        push_bin_octant_simd(bin, gc.x(), gc.y(), gc.z(), coords, fieldEp, fieldB, alpha);
    }
}

template <ShapeType ST>
void predict_velocity(ParticlesArray& particles, const Field3d& fieldEp, const Field3d& fieldB, const double dt) {
    RECORD_TIMER;
    if (particles.is_neutral()) {
        return;
    }
    static_assert(ST == ShapeType::Linear, "Predict velocity supports Linear shape only");
    predict_velocity_impl_linear(particles, fieldEp, fieldB, dt);
}

template void predict_velocity<ShapeType::Linear>(ParticlesArray& particles, const Field3d& fieldEp,
                                                  const Field3d& fieldB, const double dt);

Vector3R calc_JE_component(const Field3d& fieldE, const Field3d& fieldJ, const Grid& grid,
                           const FieldBoundaryConditions& bc) {
    RECORD_TIMER;
    Vector3R potE = Vector3R(0, 0, 0);
    const IndexRange range = bc.active_range(grid);
    for (int i = range.start.x(); i < range.end.x(); ++i) {
        for (int j = range.start.y(); j < range.end.y(); ++j) {
            for (int k = range.start.z(); k < range.end.z(); ++k) {
                potE.x() += fieldJ(i, j, k, 0) * fieldE(i, j, k, 0);
                potE.y() += fieldJ(i, j, k, 1) * fieldE(i, j, k, 1);
                potE.z() += fieldJ(i, j, k, 2) * fieldE(i, j, k, 2);
            }
        }
    }
    return potE;
}

}   // namespace algorithmsECSIM
