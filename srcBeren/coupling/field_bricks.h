#pragma once

// Yee nodes (cell units): Bx=(i, j+1/2, k+1/2), By=(i+1/2, j, k+1/2), Bz=(i+1/2, j+1/2, k);
//                         Ex=(i+1/2, j, k),     Ey=(i, j+1/2, k),     Ez=(i, j, k+1/2).
// Particle: (ix+fx, iy+fy, iz+fz), f in [0,1). Octant o = (f >= 0.5).
// Across-axis local coordinate: f + 1/2 - o in [0,1); along-axis weights: (1-f, f).
// Quadratic weights q[4]: exactly 3 nonzero at q[o..o+2]; the unused entry MUST be zero.
// extract_octant: idx = (i*2+j)*2+k (x-major) -- movers and response kernels use Octant::index().
// Outside storage: zero-filled fallback (halos normally make this unreachable).

#include "core/vector3.h"
#include "utils/containers.h"

namespace coupling {

// Cell sub-octant: 0 if the particle is below the cell midpoint along that axis, 1 otherwise.
struct Octant {
    static constexpr Octant of(double fx, double fy, double fz) noexcept {
        return {fx >= 0.5 ? 1 : 0, fy >= 0.5 ? 1 : 0, fz >= 0.5 ? 1 : 0};
    }

    static constexpr Octant from_index(int idx) noexcept {
        return {(idx >> 2) & 1, (idx >> 1) & 1, idx & 1};
    }

    constexpr int index() const noexcept {
        return (x * 2 + y) * 2 + z;
    }

    int x = 0;
    int y = 0;
    int z = 0;
};

namespace detail {
template <int NX, int NY, int NZ, bool Interior>
inline void load_subbrick(const Field3d& field, const Vector3I& b, const Vector3I& e, int x0, int y0, int z0, int comp,
                          double (&dst)[NX][NY][NZ]) noexcept {
    for (int a = 0; a < NX; ++a) {
        const int gx = x0 + a;
        for (int bb = 0; bb < NY; ++bb) {
            const int gy = y0 + bb;
            for (int c = 0; c < NZ; ++c) {
                const int gz = z0 + c;
                if constexpr (!Interior) {
                    if (gx < b.x() || gy < b.y() || gz < b.z() || gx >= e.x() || gy >= e.y() || gz >= e.z()) {
                        dst[a][bb][c] = 0.0;
                        continue;
                    }
                }
                dst[a][bb][c] = field(gx, gy, gz, comp);
            }
        }
    }
}

inline bool brick_fits_interior(const Vector3I& b, const Vector3I& e, int ix, int iy, int iz, int width) noexcept {
    return ix - 1 >= b.x() && iy - 1 >= b.y() && iz - 1 >= b.z() && ix - 1 + width <= e.x() &&
           iy - 1 + width <= e.y() && iz - 1 + width <= e.z();
}

inline double dot2(const double* w, const double* row) noexcept {
    return w[0] * row[0] + w[1] * row[1];
}
}   // namespace detail

// L1-resident magnetic field brick for one storage cell (ix, iy, iz).
// Shared between ECSIM response assembly, ECSIM velocity push, and ECSIM-Corr push.
struct alignas(64) MagneticBrick {
    template <bool Interior>
    void load_impl(const Field3d& fieldB, const Vector3I& b, const Vector3I& e, int ix, int iy, int iz) noexcept {
        detail::load_subbrick<2, 3, 3, Interior>(fieldB, b, e, ix, iy - 1, iz - 1, 0, bx);
        detail::load_subbrick<3, 2, 3, Interior>(fieldB, b, e, ix - 1, iy, iz - 1, 1, by);
        detail::load_subbrick<3, 3, 2, Interior>(fieldB, b, e, ix - 1, iy - 1, iz, 2, bz);
    }

    void load(const Field3d& fieldB, int ix, int iy, int iz) noexcept {
        const Vector3I b = fieldB.storage_begin();
        const Vector3I e = fieldB.storage_end();
        if (detail::brick_fits_interior(b, e, ix, iy, iz, 3)) [[likely]] {
            load_impl<true>(fieldB, b, e, ix, iy, iz);
        } else {
            load_impl<false>(fieldB, b, e, ix, iy, iz);
        }
    }

    inline Vector3R gather(double fx, double fy, double fz, int ox, int oy, int oz) const noexcept {
        const double lx1 = fx + 0.5 - ox;
        const double lx0 = 1.0 - lx1;
        const double ly1 = fy + 0.5 - oy;
        const double ly0 = 1.0 - ly1;
        const double lz1 = fz + 0.5 - oz;
        const double lz[2] = {1.0 - lz1, lz1};
        const double nx0 = 1.0 - fx;
        const double ny0 = 1.0 - fy;
        const double nz[2] = {1.0 - fz, fz};

        const double bx0 = ly0 * detail::dot2(lz, &bx[0][oy][oz]) + ly1 * detail::dot2(lz, &bx[0][oy + 1][oz]);
        const double bx1 = ly0 * detail::dot2(lz, &bx[1][oy][oz]) + ly1 * detail::dot2(lz, &bx[1][oy + 1][oz]);
        const double by0 = ny0 * detail::dot2(lz, &by[ox][0][oz]) + fy * detail::dot2(lz, &by[ox][1][oz]);
        const double by1 = ny0 * detail::dot2(lz, &by[ox + 1][0][oz]) + fy * detail::dot2(lz, &by[ox + 1][1][oz]);
        const double bz0 = ly0 * detail::dot2(nz, &bz[ox][oy][0]) + ly1 * detail::dot2(nz, &bz[ox][oy + 1][0]);
        const double bz1 = ly0 * detail::dot2(nz, &bz[ox + 1][oy][0]) + ly1 * detail::dot2(nz, &bz[ox + 1][oy + 1][0]);
        return Vector3R(nx0 * bx0 + fx * bx1, lx0 * by0 + lx1 * by1, lx0 * bz0 + lx1 * bz1);
    }

    inline Vector3R gather(double fx, double fy, double fz) const noexcept {
        return gather(fx, fy, fz, fx >= 0.5 ? 1 : 0, fy >= 0.5 ? 1 : 0, fz >= 0.5 ? 1 : 0);
    }

    inline void extract_octant(int ox, int oy, int oz, double bx8[8], double by8[8], double bz8[8]) const noexcept {
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                for (int k = 0; k < 2; ++k) {
                    const int idx = (i * 2 + j) * 2 + k;
                    bx8[idx] = bx[i][oy + j][oz + k];
                    by8[idx] = by[ox + i][j][oz + k];
                    bz8[idx] = bz[ox + i][oy + j][k];
                }
            }
        }
    }

    alignas(64) double bx[2][3][3];
    alignas(64) double by[3][2][3];
    alignas(64) double bz[3][3][2];
};

// L1-resident linear electric field brick for one storage cell (ix, iy, iz).
struct alignas(64) LinearElectricBrick {
    template <bool Interior>
    void load_impl(const Field3d& fieldE, const Vector3I& b, const Vector3I& e, int ix, int iy, int iz) noexcept {
        detail::load_subbrick<3, 2, 2, Interior>(fieldE, b, e, ix - 1, iy, iz, 0, ex);
        detail::load_subbrick<2, 3, 2, Interior>(fieldE, b, e, ix, iy - 1, iz, 1, ey);
        detail::load_subbrick<2, 2, 3, Interior>(fieldE, b, e, ix, iy, iz - 1, 2, ez);
    }

    void load(const Field3d& fieldE, int ix, int iy, int iz) noexcept {
        const Vector3I b = fieldE.storage_begin();
        const Vector3I e = fieldE.storage_end();
        if (detail::brick_fits_interior(b, e, ix, iy, iz, 3)) [[likely]] {
            load_impl<true>(fieldE, b, e, ix, iy, iz);
        } else {
            load_impl<false>(fieldE, b, e, ix, iy, iz);
        }
    }

    inline Vector3R gather(double fx, double fy, double fz, int ox, int oy, int oz) const noexcept {
        const double lx1 = fx + 0.5 - ox;
        const double lx0 = 1.0 - lx1;
        const double ly1 = fy + 0.5 - oy;
        const double ly0 = 1.0 - ly1;
        const double lz1 = fz + 0.5 - oz;
        const double lz[2] = {1.0 - lz1, lz1};
        const double nx0 = 1.0 - fx;
        const double ny0 = 1.0 - fy;
        const double nz[2] = {1.0 - fz, fz};

        const double ex0 = ny0 * detail::dot2(nz, &ex[ox][0][0]) + fy * detail::dot2(nz, &ex[ox][1][0]);
        const double ex1 = ny0 * detail::dot2(nz, &ex[ox + 1][0][0]) + fy * detail::dot2(nz, &ex[ox + 1][1][0]);
        const double ey0 = ly0 * detail::dot2(nz, &ey[0][oy][0]) + ly1 * detail::dot2(nz, &ey[0][oy + 1][0]);
        const double ey1 = ly0 * detail::dot2(nz, &ey[1][oy][0]) + ly1 * detail::dot2(nz, &ey[1][oy + 1][0]);
        const double ez0 = ny0 * detail::dot2(lz, &ez[0][0][oz]) + fy * detail::dot2(lz, &ez[0][1][oz]);
        const double ez1 = ny0 * detail::dot2(lz, &ez[1][0][oz]) + fy * detail::dot2(lz, &ez[1][1][oz]);
        return Vector3R(lx0 * ex0 + lx1 * ex1, nx0 * ey0 + fx * ey1, nx0 * ez0 + fx * ez1);
    }

    inline Vector3R gather(double fx, double fy, double fz) const noexcept {
        return gather(fx, fy, fz, fx >= 0.5 ? 1 : 0, fy >= 0.5 ? 1 : 0, fz >= 0.5 ? 1 : 0);
    }

    inline void extract_octant(int ox, int oy, int oz, double ex8[8], double ey8[8], double ez8[8]) const noexcept {
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                for (int k = 0; k < 2; ++k) {
                    const int idx = (i * 2 + j) * 2 + k;
                    ex8[idx] = ex[ox + i][j][k];
                    ey8[idx] = ey[i][oy + j][k];
                    ez8[idx] = ez[i][j][oz + k];
                }
            }
        }
    }

    alignas(64) double ex[3][2][2];
    alignas(64) double ey[2][3][2];
    alignas(64) double ez[2][2][3];
};

// L1-resident quadratic-across / linear-along electric field brick for ECSIM-Corr.
struct alignas(64) QuadraticElectricBrick {
    template <bool Interior>
    void load_impl(const Field3d& fieldE, const Vector3I& b, const Vector3I& e, int ix, int iy, int iz) noexcept {
        detail::load_subbrick<3, 4, 4, Interior>(fieldE, b, e, ix - 1, iy - 1, iz - 1, 0, ex);
        detail::load_subbrick<4, 3, 4, Interior>(fieldE, b, e, ix - 1, iy - 1, iz - 1, 1, ey);
        detail::load_subbrick<4, 4, 3, Interior>(fieldE, b, e, ix - 1, iy - 1, iz - 1, 2, ez);
    }

    void load(const Field3d& fieldE, int ix, int iy, int iz) noexcept {
        const Vector3I b = fieldE.storage_begin();
        const Vector3I e = fieldE.storage_end();
        if (detail::brick_fits_interior(b, e, ix, iy, iz, 4)) [[likely]] {
            load_impl<true>(fieldE, b, e, ix, iy, iz);
        } else {
            load_impl<false>(fieldE, b, e, ix, iy, iz);
        }
    }

    // Octant-reduced quadratic-electric gather (2x3x3 per component, identical to full stencil).
    inline Vector3R gather(double fx, double fy, double fz, const double qx[4], const double qy[4], const double qz[4],
                           int ox, int oy, int oz) const noexcept {
        const double lx1 = fx + 0.5 - ox;
        const double lx0 = 1.0 - lx1;
        const double ly1 = fy + 0.5 - oy;
        const double ly0 = 1.0 - ly1;
        const double lz1 = fz + 0.5 - oz;
        const double lz[2] = {1.0 - lz1, lz1};
        const double qx0 = qx[ox];
        const double qx1 = qx[ox + 1];
        const double qx2 = qx[ox + 2];
        const double qy0 = qy[oy];
        const double qy1 = qy[oy + 1];
        const double qy2 = qy[oy + 2];
        const double* qz_w = qz + oz;

        auto d3z = [qz_w](const double* r) noexcept -> double {
            return qz_w[0] * r[0] + qz_w[1] * r[1] + qz_w[2] * r[2];
        };
        auto d2z = [&lz](const double* r) noexcept -> double { return detail::dot2(lz, r); };

        const double ex0 = qy0 * d3z(&ex[ox][oy][oz]) + qy1 * d3z(&ex[ox][oy + 1][oz]) + qy2 * d3z(&ex[ox][oy + 2][oz]);
        const double ex1 =
            qy0 * d3z(&ex[ox + 1][oy][oz]) + qy1 * d3z(&ex[ox + 1][oy + 1][oz]) + qy2 * d3z(&ex[ox + 1][oy + 2][oz]);
        const double ey0 = ly0 * d3z(&ey[ox][oy][oz]) + ly1 * d3z(&ey[ox][oy + 1][oz]);
        const double ey1 = ly0 * d3z(&ey[ox + 1][oy][oz]) + ly1 * d3z(&ey[ox + 1][oy + 1][oz]);
        const double ey2 = ly0 * d3z(&ey[ox + 2][oy][oz]) + ly1 * d3z(&ey[ox + 2][oy + 1][oz]);
        const double ez0 = qy0 * d2z(&ez[ox][oy][oz]) + qy1 * d2z(&ez[ox][oy + 1][oz]) + qy2 * d2z(&ez[ox][oy + 2][oz]);
        const double ez1 =
            qy0 * d2z(&ez[ox + 1][oy][oz]) + qy1 * d2z(&ez[ox + 1][oy + 1][oz]) + qy2 * d2z(&ez[ox + 1][oy + 2][oz]);
        const double ez2 =
            qy0 * d2z(&ez[ox + 2][oy][oz]) + qy1 * d2z(&ez[ox + 2][oy + 1][oz]) + qy2 * d2z(&ez[ox + 2][oy + 2][oz]);
        return Vector3R(lx0 * ex0 + lx1 * ex1, qx0 * ey0 + qx1 * ey1 + qx2 * ey2, qx0 * ez0 + qx1 * ez1 + qx2 * ez2);
    }

    alignas(64) double ex[3][4][4];
    alignas(64) double ey[4][3][4];
    alignas(64) double ez[4][4][3];
};

// Combined L1 brick for quadratic E + linear B (ECSIM-Corr).
struct alignas(64) CellFieldBrickQuad {
    void load(const Field3d& fieldE, const Field3d& fieldB, int ix, int iy, int iz) noexcept {
        E.load(fieldE, ix, iy, iz);
        B.load(fieldB, ix, iy, iz);
    }

    inline void gather(double fx, double fy, double fz, const double qx[4], const double qy[4], const double qz[4],
                       Vector3R& E_out, Vector3R& B_out) const noexcept {
        const int ox = fx >= 0.5 ? 1 : 0;
        const int oy = fy >= 0.5 ? 1 : 0;
        const int oz = fz >= 0.5 ? 1 : 0;
        E_out = E.gather(fx, fy, fz, qx, qy, qz, ox, oy, oz);
        B_out = B.gather(fx, fy, fz, ox, oy, oz);
    }

    QuadraticElectricBrick E;
    MagneticBrick B;
};

}   // namespace coupling
