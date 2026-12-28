#include "algorithms_ecsim.h"

#include "coupling/field_bricks.h"
#include "coupling/gather.h"
#include "particles/boris_pusher.h"

namespace algorithmsECSIM {
namespace {

constexpr int kPushBatchSize = 16;
constexpr int kBrickThreshold = 8;

struct alignas(64) PushOctantBatch {
    alignas(64) double fx[kPushBatchSize], fy[kPushBatchSize], fz[kPushBatchSize];
    alignas(64) double fx05[kPushBatchSize], fy05[kPushBatchSize], fz05[kPushBatchSize];
    alignas(64) double vx[kPushBatchSize], vy[kPushBatchSize], vz[kPushBatchSize];
    int slot[kPushBatchSize];
    int count = 0;
};

inline double trilinear8(double x0, double x1, double y0, double y1, double z0, double z1, const double c[8]) noexcept {
    return x0 * (y0 * (z0 * c[0] + z1 * c[1]) + y1 * (z0 * c[2] + z1 * c[3])) +
           x1 * (y0 * (z0 * c[4] + z1 * c[5]) + y1 * (z0 * c[6] + z1 * c[7]));
}

// Vectorized linear Yee gather + Boris velocity push for particles sharing one octant.
// Evaluates the exact same formula as borisPusher::updated_velocity without gathers.
template <int N>
void flush_push_batch(const PushOctantBatch& b, int count, int ox, int oy, int oz,
                      const coupling::LinearElectricBrick& e_brick, const coupling::MagneticBrick& b_brick,
                      double alpha, double* __restrict__ pvx, double* __restrict__ pvy,
                      double* __restrict__ pvz) noexcept {
    const int n = (N > 0) ? N : count;
    double ex8[8], ey8[8], ez8[8], bx8[8], by8[8], bz8[8];
    e_brick.extract_octant(ox, oy, oz, ex8, ey8, ez8);
    b_brick.extract_octant(ox, oy, oz, bx8, by8, bz8);

    alignas(64) double ovx[kPushBatchSize], ovy[kPushBatchSize], ovz[kPushBatchSize];
#pragma omp simd
    for (int l = 0; l < n; ++l) {
        const double sx1 = b.fx[l], sx0 = 1.0 - sx1;
        const double sy1 = b.fy[l], sy0 = 1.0 - sy1;
        const double sz1 = b.fz[l], sz0 = 1.0 - sz1;
        const double sx05_1 = b.fx05[l], sx05_0 = 1.0 - sx05_1;
        const double sy05_1 = b.fy05[l], sy05_0 = 1.0 - sy05_1;
        const double sz05_1 = b.fz05[l], sz05_0 = 1.0 - sz05_1;

        const double ax = alpha * trilinear8(sx05_0, sx05_1, sy0, sy1, sz0, sz1, ex8);
        const double ay = alpha * trilinear8(sx0, sx1, sy05_0, sy05_1, sz0, sz1, ey8);
        const double az = alpha * trilinear8(sx0, sx1, sy0, sy1, sz05_0, sz05_1, ez8);
        const double rx = -alpha * trilinear8(sx0, sx1, sy05_0, sy05_1, sz05_0, sz05_1, bx8);
        const double ry = -alpha * trilinear8(sx05_0, sx05_1, sy0, sy1, sz05_0, sz05_1, by8);
        const double rz = -alpha * trilinear8(sx05_0, sx05_1, sy05_0, sy05_1, sz0, sz1, bz8);

        const double wx = b.vx[l] + 0.5 * ax, wy = b.vy[l] + 0.5 * ay, wz = b.vz[l] + 0.5 * az;
        const double tx = ry * wz - rz * wy, ty = rz * wx - rx * wz, tz = rx * wy - ry * wx;
        const double btx = ry * tz - rz * ty, bty = rz * tx - rx * tz, btz = rx * ty - ry * tx;
        const double inv = 1.0 / (1.0 + 0.25 * (rx * rx + ry * ry + rz * rz));
        ovx[l] = b.vx[l] + ax + (tx + 0.5 * btx) * inv;
        ovy[l] = b.vy[l] + ay + (ty + 0.5 * bty) * inv;
        ovz[l] = b.vz[l] + az + (tz + 0.5 * btz) * inv;
    }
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
    const double* __restrict__ px = bin.x();
    const double* __restrict__ py = bin.y();
    const double* __restrict__ pz = bin.z();
    double* __restrict__ pvx = bin.vx();
    double* __restrict__ pvy = bin.vy();
    double* __restrict__ pvz = bin.vz();

    PushOctantBatch batches[8];
    const int n = static_cast<int>(bin.size());
    for (int i = 0; i < n; ++i) {
        double ux, uy, uz;
        coords.to_cell(px[i], py[i], pz[i], ux, uy, uz);
        const double sx = ux - 0.5, sy = uy - 0.5, sz = uz - 0.5;
        const int ox = sx < ox_d ? 0 : 1, oy = sy < oy_d ? 0 : 1, oz = sz < oz_d ? 0 : 1;
        PushOctantBatch& b = batches[(ox * 2 + oy) * 2 + oz];
        const int slot = b.count++;
        b.fx[slot] = ux - ox_d;
        b.fy[slot] = uy - oy_d;
        b.fz[slot] = uz - oz_d;
        b.fx05[slot] = sx - (ox_d - (1 - ox));
        b.fy05[slot] = sy - (oy_d - (1 - oy));
        b.fz05[slot] = sz - (oz_d - (1 - oz));
        b.vx[slot] = pvx[i];
        b.vy[slot] = pvy[i];
        b.vz[slot] = pvz[i];
        b.slot[slot] = i;
        if (b.count == kPushBatchSize) {
            flush_push_batch<kPushBatchSize>(b, kPushBatchSize, ox, oy, oz, e_brick, b_brick, alpha, pvx, pvy, pvz);
            b.count = 0;
        }
    }
    for (int oct = 0; oct < 8; ++oct) {
        if (batches[oct].count > 0) {
            flush_push_batch<0>(batches[oct], batches[oct].count, (oct >> 2) & 1, (oct >> 1) & 1, oct & 1, e_brick,
                                b_brick, alpha, pvx, pvy, pvz);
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
        int ix = 0, iy = 0, iz = 0;
        cells.global_coords(lc, ix, iy, iz);
        push_bin_octant_simd(bin, ix, iy, iz, coords, fieldEp, fieldB, alpha);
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
