#include "response_kernels.h"

#include "coupling/stencil.h"
#include "runtime/profiler.h"

namespace ecsim_response {
namespace {
constexpr int kBatchSize = 16;

struct alignas(64) CellBrickB {
    double bx[2][3][3];
    double by[3][2][3];
    double bz[3][3][2];

    template <bool Interior>
    void load_impl(const Field3d& fieldB, const Vector3I& b, const Vector3I& e, int ix, int iy, int iz) noexcept {
        const int x0 = ix - 1;
        const int y0 = iy - 1;
        const int z0 = iz - 1;
        auto sample = [&](int gx, int gy, int gz, int comp) noexcept -> double {
            if constexpr (!Interior) {
                if (gx < b.x() || gy < b.y() || gz < b.z() || gx >= e.x() || gy >= e.y() || gz >= e.z()) {
                    return 0.0;
                }
            }
            return fieldB(gx, gy, gz, comp);
        };
        for (int a = 0; a < 2; ++a) {
            for (int bb = 0; bb < 3; ++bb) {
                for (int c = 0; c < 3; ++c) {
                    bx[a][bb][c] = sample(ix + a, y0 + bb, z0 + c, 0);
                }
            }
        }
        for (int a = 0; a < 3; ++a) {
            for (int bb = 0; bb < 2; ++bb) {
                for (int c = 0; c < 3; ++c) {
                    by[a][bb][c] = sample(x0 + a, iy + bb, z0 + c, 1);
                }
            }
        }
        for (int a = 0; a < 3; ++a) {
            for (int bb = 0; bb < 3; ++bb) {
                for (int c = 0; c < 2; ++c) {
                    bz[a][bb][c] = sample(x0 + a, y0 + bb, iz + c, 2);
                }
            }
        }
    }

    void load(const Field3d& fieldB, int ix, int iy, int iz) noexcept {
        const Vector3I b = fieldB.storage_begin();
        const Vector3I e = fieldB.storage_end();
        const int x0 = ix - 1;
        const int y0 = iy - 1;
        const int z0 = iz - 1;
        if (x0 >= b.x() && y0 >= b.y() && z0 >= b.z() && x0 + 3 <= e.x() && y0 + 3 <= e.y() && z0 + 3 <= e.z())
            [[likely]] {
            load_impl<true>(fieldB, b, e, ix, iy, iz);
        } else {
            load_impl<false>(fieldB, b, e, ix, iy, iz);
        }
    }
};

struct alignas(64) OctantBatch {
    alignas(64) double fx[kBatchSize];
    alignas(64) double fy[kBatchSize];
    alignas(64) double fz[kBatchSize];
    alignas(64) double fx05[kBatchSize];
    alignas(64) double fy05[kBatchSize];
    alignas(64) double fz05[kBatchSize];
    alignas(64) double vx[kBatchSize];
    alignas(64) double vy[kBatchSize];
    alignas(64) double vz[kBatchSize];
    int count = 0;
};

template <int N>
void flush_octant_batch(const OctantBatch& batch, int count, int kindX, int kindY, int kindZ, const CellBrickB& brick,
                        double charge, double mass, double mpw, double dt, Block& currentBlock,
                        PredictedCurrent* current) noexcept {
    const int n = (N > 0) ? N : count;

    const int ox = 1 - kindX;
    const int oy = 1 - kindY;
    const int oz = 1 - kindZ;

    double bx8[8], by8[8], bz8[8];
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            for (int k = 0; k < 2; ++k) {
                const int idx = (i * 2 + j) * 2 + k;
                bx8[idx] = brick.bx[i][oy + j][oz + k];
                by8[idx] = brick.by[ox + i][j][oz + k];
                bz8[idx] = brick.bz[ox + i][oy + j][k];
            }
        }
    }

    const double q_m = charge / mass;
    const double half_dt_qm = 0.5 * dt * q_m;
    const double qw = mpw * charge;
    const double l_scale = 0.25 * dt * dt * q_m;

    alignas(64) double matB[9][kBatchSize];
    alignas(64) double pred[3][kBatchSize];
    // Transposed layout: S_row[c][l][0..7] holds the 8 contiguous node weights of particle l,
    // allowing register-resident AVX2/AVX-512 FMA accumulation with zero horizontal reductions.
    alignas(64) double S_row[3][kBatchSize][8];

    const double* __restrict__ fx = batch.fx;
    const double* __restrict__ fy = batch.fy;
    const double* __restrict__ fz = batch.fz;
    const double* __restrict__ fx05 = batch.fx05;
    const double* __restrict__ fy05 = batch.fy05;
    const double* __restrict__ fz05 = batch.fz05;
    const double* __restrict__ vx = batch.vx;
    const double* __restrict__ vy = batch.vy;
    const double* __restrict__ vz = batch.vz;

#pragma omp simd
    for (int l = 0; l < n; ++l) {
        const double sx1 = fx[l], sx0 = 1.0 - sx1;
        const double sy1 = fy[l], sy0 = 1.0 - sy1;
        const double sz1 = fz[l], sz0 = 1.0 - sz1;
        const double sx05_1 = fx05[l], sx05_0 = 1.0 - sx05_1;
        const double sy05_1 = fy05[l], sy05_0 = 1.0 - sy05_1;
        const double sz05_1 = fz05[l], sz05_0 = 1.0 - sz05_1;

        const double bx_val =
            sx0 * (sy05_0 * (sz05_0 * bx8[0] + sz05_1 * bx8[1]) + sy05_1 * (sz05_0 * bx8[2] + sz05_1 * bx8[3])) +
            sx1 * (sy05_0 * (sz05_0 * bx8[4] + sz05_1 * bx8[5]) + sy05_1 * (sz05_0 * bx8[6] + sz05_1 * bx8[7]));
        const double by_val =
            sx05_0 * (sy0 * (sz05_0 * by8[0] + sz05_1 * by8[1]) + sy1 * (sz05_0 * by8[2] + sz05_1 * by8[3])) +
            sx05_1 * (sy0 * (sz05_0 * by8[4] + sz05_1 * by8[5]) + sy1 * (sz05_0 * by8[6] + sz05_1 * by8[7]));
        const double bz_val =
            sx05_0 * (sy05_0 * (sz0 * bz8[0] + sz1 * bz8[1]) + sy05_1 * (sz0 * bz8[2] + sz1 * bz8[3])) +
            sx05_1 * (sy05_0 * (sz0 * bz8[4] + sz1 * bz8[5]) + sy05_1 * (sz0 * bz8[6] + sz1 * bz8[7]));

        const double bx = half_dt_qm * bx_val;
        const double by = half_dt_qm * by_val;
        const double bz = half_dt_qm * bz_val;
        const double betaI = qw / (1.0 + bx * bx + by * by + bz * bz);
        const double betaL = l_scale * betaI;

        const double m00 = 1.0 + bx * bx;
        const double m01 = +bz + bx * by;
        const double m02 = -by + bx * bz;
        const double m10 = -bz + by * bx;
        const double m11 = 1.0 + by * by;
        const double m12 = +bx + by * bz;
        const double m20 = +by + bz * bx;
        const double m21 = -bx + bz * by;
        const double m22 = 1.0 + bz * bz;

        matB[0][l] = betaL * m00;
        matB[1][l] = betaL * m01;
        matB[2][l] = betaL * m02;
        matB[3][l] = betaL * m10;
        matB[4][l] = betaL * m11;
        matB[5][l] = betaL * m12;
        matB[6][l] = betaL * m20;
        matB[7][l] = betaL * m21;
        matB[8][l] = betaL * m22;

        if (current) {
            pred[0][l] = betaI * (m00 * vx[l] + m01 * vy[l] + m02 * vz[l]);
            pred[1][l] = betaI * (m10 * vx[l] + m11 * vy[l] + m12 * vz[l]);
            pred[2][l] = betaI * (m20 * vx[l] + m21 * vy[l] + m22 * vz[l]);
        }

        const double yz0 = sy0 * sz0;
        const double yz1 = sy0 * sz1;
        const double yz2 = sy1 * sz0;
        const double yz3 = sy1 * sz1;
        S_row[0][l][0] = sx05_0 * yz0;
        S_row[0][l][1] = sx05_0 * yz1;
        S_row[0][l][2] = sx05_0 * yz2;
        S_row[0][l][3] = sx05_0 * yz3;
        S_row[0][l][4] = sx05_1 * yz0;
        S_row[0][l][5] = sx05_1 * yz1;
        S_row[0][l][6] = sx05_1 * yz2;
        S_row[0][l][7] = sx05_1 * yz3;

        const double y05z0 = sy05_0 * sz0;
        const double y05z1 = sy05_0 * sz1;
        const double y05z2 = sy05_1 * sz0;
        const double y05z3 = sy05_1 * sz1;
        S_row[1][l][0] = sx0 * y05z0;
        S_row[1][l][1] = sx0 * y05z1;
        S_row[1][l][2] = sx0 * y05z2;
        S_row[1][l][3] = sx0 * y05z3;
        S_row[1][l][4] = sx1 * y05z0;
        S_row[1][l][5] = sx1 * y05z1;
        S_row[1][l][6] = sx1 * y05z2;
        S_row[1][l][7] = sx1 * y05z3;

        const double yz05_0 = sy0 * sz05_0;
        const double yz05_1 = sy0 * sz05_1;
        const double yz05_2 = sy1 * sz05_0;
        const double yz05_3 = sy1 * sz05_1;
        S_row[2][l][0] = sx0 * yz05_0;
        S_row[2][l][1] = sx0 * yz05_1;
        S_row[2][l][2] = sx0 * yz05_2;
        S_row[2][l][3] = sx0 * yz05_3;
        S_row[2][l][4] = sx1 * yz05_0;
        S_row[2][l][5] = sx1 * yz05_1;
        S_row[2][l][6] = sx1 * yz05_2;
        S_row[2][l][7] = sx1 * yz05_3;
    }

    if (current) {
        alignas(64) double cur0[8]{};
        alignas(64) double cur1[8]{};
        alignas(64) double cur2[8]{};
        for (int l = 0; l < n; ++l) {
            const double p0 = pred[0][l];
            const double p1 = pred[1][l];
            const double p2 = pred[2][l];
#pragma omp simd
            for (int ix = 0; ix < 8; ++ix) {
                cur0[ix] += p0 * S_row[0][l][ix];
                cur1[ix] += p1 * S_row[1][l][ix];
                cur2[ix] += p2 * S_row[2][l][ix];
            }
        }
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                for (int k = 0; k < 2; ++k) {
                    const int ix = (i * 2 + j) * 2 + k;
                    (*current)(ox + i, 1 + j, 1 + k, 0) += cur0[ix];
                    (*current)(1 + i, oy + j, 1 + k, 1) += cur1[ix];
                    (*current)(1 + i, 1 + j, oz + k, 2) += cur2[ix];
                }
            }
        }
    }

    static const auto kIdxTable = []() {
        std::array<std::array<std::array<int, 8>, 3>, 8> table{};
        for (int kind = 0; kind < 8; ++kind) {
            const int lox = 1 - ((kind >> 2) & 1);
            const int loy = 1 - ((kind >> 1) & 1);
            const int loz = 1 - (kind & 1);
            for (int i = 0; i < 2; ++i) {
                for (int j = 0; j < 2; ++j) {
                    for (int k = 0; k < 2; ++k) {
                        const int ix = (i * 2 + j) * 2 + k;
                        table[kind][0][ix] = BlockDims::indX(lox + i, j, k);
                        table[kind][1][ix] = BlockDims::indY(i, loy + j, k);
                        table[kind][2][ix] = BlockDims::indZ(i, j, loz + k);
                    }
                }
            }
        }
        return table;
    }();
    const int octant_kind = (kindX * 2 + kindY) * 2 + kindZ;
    const std::array<std::array<int, 8>, 3>& idxAll = kIdxTable[octant_kind];

    // 4-row x 8-col register-blocked AVX2 FMA outer products: 8 YMM accumulators
    // keep Zen3/SKX dual-FMA pipelines saturated with zero horizontal reductions.
    for (int c1 = 0; c1 < 3; ++c1) {
        for (int c2 = 0; c2 < 3; ++c2) {
            const int pair = c1 * 3 + c2;
            const double* __restrict__ m = matB[pair];
            const int contiguous = 8 >> c2;
            for (int i0 = 0; i0 < 8; i0 += 4) {
                alignas(64) double a0[8]{}, a1[8]{}, a2[8]{}, a3[8]{};
                for (int l = 0; l < n; ++l) {
                    const double ml = m[l];
                    const double* __restrict__ s1 = S_row[c1][l] + i0;
                    const double w0 = s1[0] * ml;
                    const double w1 = s1[1] * ml;
                    const double w2 = s1[2] * ml;
                    const double w3 = s1[3] * ml;
                    const double* __restrict__ s2 = S_row[c2][l];
#pragma omp simd
                    for (int j = 0; j < 8; ++j) {
                        const double v = s2[j];
                        a0[j] += w0 * v;
                        a1[j] += w1 * v;
                        a2[j] += w2 * v;
                        a3[j] += w3 * v;
                    }
                }
                const double* acc[4] = {a0, a1, a2, a3};
                for (int r = 0; r < 4; ++r) {
                    const int row_idx = idxAll[c1][i0 + r];
                    for (int j = 0; j < 8; j += contiguous) {
                        double* __restrict__ dst = &currentBlock(row_idx, idxAll[c2][j], pair);
#pragma omp simd
                        for (int k = 0; k < contiguous; ++k) {
                            dst[k] += acc[r][j + k];
                        }
                    }
                }
            }
        }
    }
}
}   // namespace

void accumulate_bin_response(const ParticleBin& bin, const Domain& domain, const Vector3I& storage_cell, double charge,
                             double mass, double mpw, const Field3d& fieldB, double dt, Block& block,
                             PredictedCurrent* current) {
    const int npart = static_cast<int>(bin.size());
    if (npart == 0) {
        return;
    }

    CellBrickB brick;
    brick.load(fieldB, storage_cell.x(), storage_cell.y(), storage_cell.z());

    const Vector3I cell_origin(storage_cell.x() - GHOST_CELLS, storage_cell.y() - GHOST_CELLS,
                               storage_cell.z() - GHOST_CELLS);
    const double ox = static_cast<double>(cell_origin.x());
    const double oy = static_cast<double>(cell_origin.y());
    const double oz = static_cast<double>(cell_origin.z());
    const CellCoordMapper coords(domain.cell_size());

    const double* __restrict__ px = bin.x();
    const double* __restrict__ py = bin.y();
    const double* __restrict__ pz = bin.z();
    const double* __restrict__ pvx = bin.vx();
    const double* __restrict__ pvy = bin.vy();
    const double* __restrict__ pvz = bin.vz();

    OctantBatch batches[8];

    for (int i = 0; i < npart; ++i) {
        double ux, uy, uz;
        coords.to_cell(px[i], py[i], pz[i], ux, uy, uz);
        assert(checked_floor_index(Vector3R(ux, uy, uz)) == cell_origin);

        const double sx = ux - 0.5;
        const double sy = uy - 0.5;
        const double sz = uz - 0.5;
        const int kx = sx < ox ? 1 : 0;
        const int ky = sy < oy ? 1 : 0;
        const int kz = sz < oz ? 1 : 0;
        const int kind = (kx * 2 + ky) * 2 + kz;

        OctantBatch& b = batches[kind];
        const int slot = b.count++;
        b.fx[slot] = ux - ox;
        b.fy[slot] = uy - oy;
        b.fz[slot] = uz - oz;
        b.fx05[slot] = sx - (ox - kx);
        b.fy05[slot] = sy - (oy - ky);
        b.fz05[slot] = sz - (oz - kz);
        if (current) {
            b.vx[slot] = pvx[i];
            b.vy[slot] = pvy[i];
            b.vz[slot] = pvz[i];
        }

        if (b.count == kBatchSize) {
            flush_octant_batch<kBatchSize>(b, kBatchSize, kx, ky, kz, brick, charge, mass, mpw, dt, block, current);
            b.count = 0;
        }
    }

    for (int kind = 0; kind < 8; ++kind) {
        const int rem = batches[kind].count;
        if (rem > 0) {
            const int kx = (kind >> 2) & 1;
            const int ky = (kind >> 1) & 1;
            const int kz = kind & 1;
            flush_octant_batch<0>(batches[kind], rem, kx, ky, kz, brick, charge, mass, mpw, dt, block, current);
        }
    }
}

}   // namespace ecsim_response
