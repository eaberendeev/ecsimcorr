#pragma once
#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>

#include "coupling/stencil.h"
#include "grid/domain.h"
#include "include/config.h"
#include "particles/Particle.h"
#include "particles/particle_bin.h"
#include "particles/particle_path.h"
#include "runtime/profiler.h"
#include "utils/containers.h"

// Плоский буфер для тока jx/jy/jz; индексируем по (n,m,k)
template <int SMAX>
struct CurrentBuffer {
    static_assert(SMAX > 0, "SMAX must be positive");
    alignas(64) std::array<double, 3 * SMAX * SMAX * SMAX> data_;

    static inline constexpr int idx(int n, int m, int k, int dim) noexcept {
        return (n * (SMAX * SMAX) + m * SMAX + k) * 3 + dim;
    }

    const double& operator()(int n, int m, int k, int dim) const {
        return data_[idx(n, m, k, dim)];
    }

    double& operator()(int n, int m, int k, int dim) {
        return data_[idx(n, m, k, dim)];
    }

    const double& operator()(int n, int m, int k, Axis axis) const {
        return (*this)(n, m, k, static_cast<int>(axis));
    }

    double& operator()(int n, int m, int k, Axis axis) {
        return (*this)(n, m, k, static_cast<int>(axis));
    }

    CurrentBuffer& operator+=(const CurrentBuffer& other) noexcept {
        for (size_t i = 0; i < data_.size(); ++i) {
            data_[i] += other.data_[i];
        }
        return *this;
    }

    inline void zero() noexcept {
        data_.fill(0.0);
    }
};

// Component-separated 4-node Esirkepov accumulator: stride-1 along the fastest
// axis so AVX2/AVX-512 accumulates 4 k-lanes per FMA, and only active edges
// (3x4x4, 4x3x4, 4x4x3) are stored and flushed.
struct alignas(64) CellCurrent4 {
    alignas(64) double jx[3][4][4];
    alignas(64) double jy[4][3][4];
    alignas(64) double jz[4][4][3];

    inline void zero() noexcept {
        std::memset(this, 0, sizeof(*this));
    }
};

// Buffer nodes [lo, hi) along each axis that lie in `field`'s allocated box
// [box_begin, box_end). For global fields this equals [0, sizes).
template <int SMAX>
inline void buffer_nodes_in_storage(const Vector3I& box_begin, const Vector3I& box_end, const Vector3I& storage_origin,
                                    Vector3I& lo, Vector3I& hi) noexcept {
    for (int a = 0; a < 3; ++a) {
        lo[a] = std::max(0, box_begin[a] - storage_origin[a]);
        hi[a] = std::min(SMAX, box_end[a] - storage_origin[a]);
    }
}

// Перенос локального буфера в поле fieldJ (атомарно)
template <int SMAX>
inline void flush_current_buffer(Field3d& fieldJ, const CurrentBuffer<SMAX>& buf,
                                 const Vector3I& storage_origin) noexcept {
    assert(fieldJ.nd() == 3);
    Vector3I lo;
    Vector3I hi;
    buffer_nodes_in_storage<SMAX>(fieldJ.origin(), fieldJ.alloc_end(), storage_origin, lo, hi);
    for (int n = lo.x(); n < hi.x(); ++n) {
        const int ix = storage_origin.x() + n;
        for (int m = lo.y(); m < hi.y(); ++m) {
            const int iy = storage_origin.y() + m;
            for (int k = lo.z(); k < hi.z(); ++k) {
                const int iz = storage_origin.z() + k;
#pragma omp atomic update
                fieldJ(ix, iy, iz, Axis::X) += buf(n, m, k, Axis::X);
#pragma omp atomic update
                fieldJ(ix, iy, iz, Axis::Y) += buf(n, m, k, Axis::Y);
#pragma omp atomic update
                fieldJ(ix, iy, iz, Axis::Z) += buf(n, m, k, Axis::Z);
            }
        }
    }
}

// Adds the buffer to fieldJ without atomics, for a caller that owns the nodes
// (cells of one CellTiles color). Nodes outside storage are skipped.
template <int SMAX>
inline void add_current_buffer(Field3d& fieldJ, const CurrentBuffer<SMAX>& buf,
                               const Vector3I& storage_origin) noexcept {
    assert(fieldJ.nd() == 3);
    Vector3I lo;
    Vector3I hi;
    buffer_nodes_in_storage<SMAX>(fieldJ.origin(), fieldJ.alloc_end(), storage_origin, lo, hi);
    for (int n = lo.x(); n < hi.x(); ++n) {
        const int ix = storage_origin.x() + n;
        for (int m = lo.y(); m < hi.y(); ++m) {
            const int iy = storage_origin.y() + m;
            for (int k = lo.z(); k < hi.z(); ++k) {
                const int iz = storage_origin.z() + k;
                fieldJ(ix, iy, iz, Axis::X) += buf(n, m, k, Axis::X);
                fieldJ(ix, iy, iz, Axis::Y) += buf(n, m, k, Axis::Y);
                fieldJ(ix, iy, iz, Axis::Z) += buf(n, m, k, Axis::Z);
            }
        }
    }
}

// A trajectory buffer can reach past allocated storage across a periodic seam:
// on an unsplit periodic axis those nodes wrap to their periodic owner; on a
// split local field, FieldHalo allocates extra wrap cells so no wrap occurs.
template <int SMAX>
inline void flush_current_buffer(Field3d& fieldJ, const CurrentBuffer<SMAX>& buf, const Vector3I& storage_origin,
                                 const Grid& grid, const std::array<bool, 3>& periodic) noexcept {
    assert(fieldJ.nd() == 3);
    const Vector3I orig = fieldJ.origin();
    const Vector3I aend = fieldJ.alloc_end();
    std::array<std::array<int, SMAX>, 3> nodes;
    bool wraps = false;
    for (int axis = 0; axis < 3; ++axis) {
        for (int offset = 0; offset < SMAX; ++offset) {
            const int node = storage_origin[axis] + offset;
            const bool wrapped = periodic[axis] && (node < orig[axis] || node >= aend[axis]);
            nodes[axis][offset] = grid.node_owner(node, axis, wrapped);
            wraps = wraps || wrapped;
        }
    }
    if (!wraps) {
        flush_current_buffer(fieldJ, buf, storage_origin);
        return;
    }
    for (int n = 0; n < SMAX; ++n) {
        const int ix = nodes[0][n];
        for (int m = 0; m < SMAX; ++m) {
            const int iy = nodes[1][m];
            for (int k = 0; k < SMAX; ++k) {
                const int iz = nodes[2][k];
                if (fieldJ.local_contains(ix, iy, iz)) {
#pragma omp atomic update
                    fieldJ(ix, iy, iz, Axis::X) += buf(n, m, k, Axis::X);
#pragma omp atomic update
                    fieldJ(ix, iy, iz, Axis::Y) += buf(n, m, k, Axis::Y);
#pragma omp atomic update
                    fieldJ(ix, iy, iz, Axis::Z) += buf(n, m, k, Axis::Z);
                }
            }
        }
    }
}

inline void flush_cell_current4(Field3d& fieldJ, const CellCurrent4& buf, const Vector3I& storage_origin,
                                const Grid& grid, const std::array<bool, 3>& periodic) noexcept {
    assert(fieldJ.nd() == 3);
    const Vector3I orig = fieldJ.origin();
    const Vector3I aend = fieldJ.alloc_end();
    std::array<std::array<int, 4>, 3> nodes;
    bool wraps = false;
    for (int axis = 0; axis < 3; ++axis) {
        for (int offset = 0; offset < 4; ++offset) {
            const int node = storage_origin[axis] + offset;
            const bool wrapped = periodic[axis] && (node < orig[axis] || node >= aend[axis]);
            nodes[axis][offset] = grid.node_owner(node, axis, wrapped);
            wraps = wraps || wrapped;
        }
    }
    if (!wraps) {
        Vector3I lo;
        Vector3I hi;
        buffer_nodes_in_storage<4>(orig, aend, storage_origin, lo, hi);
        const int nx_hi = std::min(3, hi.x());
        for (int n = lo.x(); n < nx_hi; ++n) {
            const int ix = storage_origin.x() + n;
            for (int m = lo.y(); m < hi.y(); ++m) {
                const int iy = storage_origin.y() + m;
                for (int k = lo.z(); k < hi.z(); ++k) {
#pragma omp atomic update
                    fieldJ(ix, iy, storage_origin.z() + k, Axis::X) += buf.jx[n][m][k];
                }
            }
        }
        const int ny_hi = std::min(3, hi.y());
        for (int n = lo.x(); n < hi.x(); ++n) {
            const int ix = storage_origin.x() + n;
            for (int m = lo.y(); m < ny_hi; ++m) {
                const int iy = storage_origin.y() + m;
                for (int k = lo.z(); k < hi.z(); ++k) {
#pragma omp atomic update
                    fieldJ(ix, iy, storage_origin.z() + k, Axis::Y) += buf.jy[n][m][k];
                }
            }
        }
        const int nz_hi = std::min(3, hi.z());
        for (int n = lo.x(); n < hi.x(); ++n) {
            const int ix = storage_origin.x() + n;
            for (int m = lo.y(); m < hi.y(); ++m) {
                const int iy = storage_origin.y() + m;
                for (int k = lo.z(); k < nz_hi; ++k) {
#pragma omp atomic update
                    fieldJ(ix, iy, storage_origin.z() + k, Axis::Z) += buf.jz[n][m][k];
                }
            }
        }
        return;
    }
    for (int n = 0; n < 4; ++n) {
        const int ix = nodes[0][n];
        if (ix < orig.x() || ix >= aend.x()) {
            continue;
        }
        for (int m = 0; m < 4; ++m) {
            const int iy = nodes[1][m];
            if (iy < orig.y() || iy >= aend.y()) {
                continue;
            }
            for (int k = 0; k < 4; ++k) {
                const int iz = nodes[2][k];
                if (iz < orig.z() || iz >= aend.z()) {
                    continue;
                }
                if (n < 3) {
#pragma omp atomic update
                    fieldJ(ix, iy, iz, Axis::X) += buf.jx[n][m][k];
                }
                if (m < 3) {
#pragma omp atomic update
                    fieldJ(ix, iy, iz, Axis::Y) += buf.jy[n][m][k];
                }
                if (k < 3) {
#pragma omp atomic update
                    fieldJ(ix, iy, iz, Axis::Z) += buf.jz[n][m][k];
                }
            }
        }
    }
}

// Endpoint weights must share logical nodes so their difference is the local
// charge change. The buffer is rooted at that same origin.
template <int ShapeSize>
inline void decompose_esirkepov_current_reference(const Stencil3D<ShapeSize>& start, const Stencil3D<ShapeSize>& end,
                                                  const double qx, const double qy, const double qz,
                                                  CurrentBuffer<ShapeSize>& curBuf) {
    assert(start.origin == end.origin);
    constexpr Axis X = Axis::X;
    constexpr Axis Y = Axis::Y;
    constexpr Axis Z = Axis::Z;

    curBuf.zero();

    for (int n = 0; n < ShapeSize; ++n) {
        double dsx = end(n, X) - start(n, X);
        for (int m = 0; m < ShapeSize; ++m) {
            double dsy = end(m, Y) - start(m, Y);
            for (int k = 0; k < ShapeSize; ++k) {
                double dsz = end(k, Z) - start(k, Z);

                double w_jx = (end(m, Y) * (2 * end(k, Z) + start(k, Z)) + start(m, Y) * (2 * start(k, Z) + end(k, Z)));
                double w_jy = (end(n, X) * (2 * end(k, Z) + start(k, Z)) + start(n, X) * (2 * start(k, Z) + end(k, Z)));
                double w_jz = (end(m, Y) * (2 * end(n, X) + start(n, X)) + start(m, Y) * (2 * start(n, X) + end(n, X)));

                if (n == 0) {
                    curBuf(n, m, k, X) = -qx * dsx * w_jx;
                }
                if (n > 0 && n < ShapeSize - 1) {
                    curBuf(n, m, k, X) = curBuf(n - 1, m, k, X) - qx * dsx * w_jx;
                }
                if (m == 0) {
                    curBuf(n, m, k, Y) = -qy * dsy * w_jy;
                }
                if (m > 0 && m < ShapeSize - 1) {
                    curBuf(n, m, k, Y) = curBuf(n, m - 1, k, Y) - qy * dsy * w_jy;
                }
                if (k == 0) {
                    curBuf(n, m, k, Z) = -qz * dsz * w_jz;
                }
                if (k > 0 && k < ShapeSize - 1) {
                    curBuf(n, m, k, Z) = curBuf(n, m, k - 1, Z) - qz * dsz * w_jz;
                }
            }
        }
    }
}

template <int ShapeSize>
inline void decompose_esirkepov_current(const Stencil3D<ShapeSize>& start, const Stencil3D<ShapeSize>& end,
                                        const double qx, const double qy, const double qz,
                                        CurrentBuffer<ShapeSize>& curBuf) {
    assert(start.origin == end.origin);
    constexpr Axis X = Axis::X;
    constexpr Axis Y = Axis::Y;
    constexpr Axis Z = Axis::Z;

    double prefix[3][ShapeSize - 1];
    const double scale[] = {qx, qy, qz};
    for (int a = 0; a < 3; ++a) {
        const Axis axis = static_cast<Axis>(a);
        double sum = 0.0;
        for (int i = 0; i < ShapeSize - 1; ++i) {
            sum -= scale[a] * (end(i, axis) - start(i, axis));
            prefix[a][i] = sum;
        }
    }

    double wx[ShapeSize][ShapeSize];
    double wy[ShapeSize][ShapeSize];
    double wz[ShapeSize][ShapeSize];
    for (int i = 0; i < ShapeSize; ++i) {
        for (int j = 0; j < ShapeSize; ++j) {
            wx[i][j] = end(i, Y) * (2.0 * end(j, Z) + start(j, Z)) + start(i, Y) * (2.0 * start(j, Z) + end(j, Z));
            wy[i][j] = end(i, X) * (2.0 * end(j, Z) + start(j, Z)) + start(i, X) * (2.0 * start(j, Z) + end(j, Z));
            wz[i][j] = end(i, X) * (2.0 * end(j, Y) + start(j, Y)) + start(i, X) * (2.0 * start(j, Y) + end(j, Y));
        }
    }

    for (int n = 0; n < ShapeSize; ++n) {
        for (int m = 0; m < ShapeSize; ++m) {
#pragma omp simd
            for (int k = 0; k < ShapeSize; ++k) {
                if (n < ShapeSize - 1) {
                    curBuf(n, m, k, X) += prefix[0][n] * wx[m][k];
                }
                if (m < ShapeSize - 1) {
                    curBuf(n, m, k, Y) += prefix[1][m] * wy[n][k];
                }
                if (k < ShapeSize - 1) {
                    curBuf(n, m, k, Z) += prefix[2][k] * wz[n][m];
                }
            }
        }
    }
}

// Fast stride-1 Esirkepov accumulation into CellCurrent4 for 4-node stencils.
inline void decompose_esirkepov_4(const double sx0[4], const double sy0[4], const double sz0[4], const double sx1[4],
                                  const double sy1[4], const double sz1[4], const double qx, const double qy,
                                  const double qz, CellCurrent4& cur) noexcept {
    const double px0 = -qx * (sx1[0] - sx0[0]);
    const double px1 = px0 - qx * (sx1[1] - sx0[1]);
    const double px2 = px1 - qx * (sx1[2] - sx0[2]);
    const double py0 = -qy * (sy1[0] - sy0[0]);
    const double py1 = py0 - qy * (sy1[1] - sy0[1]);
    const double py2 = py1 - qy * (sy1[2] - sy0[2]);
    const double pz0 = -qz * (sz1[0] - sz0[0]);
    const double pz1 = pz0 - qz * (sz1[1] - sz0[1]);
    const double pz2 = pz1 - qz * (sz1[2] - sz0[2]);

    const double px[3] = {px0, px1, px2};
    const double py[3] = {py0, py1, py2};
    const double pz[3] = {pz0, pz1, pz2};

    alignas(32) double z_a[4], z_b[4];
    for (int k = 0; k < 4; ++k) {
        z_a[k] = 2.0 * sz1[k] + sz0[k];
        z_b[k] = 2.0 * sz0[k] + sz1[k];
    }

    for (int m = 0; m < 4; ++m) {
        const double ym1 = sy1[m];
        const double ym0 = sy0[m];
        alignas(32) double w[4];
#pragma omp simd
        for (int k = 0; k < 4; ++k) {
            w[k] = ym1 * z_a[k] + ym0 * z_b[k];
        }
        for (int n = 0; n < 3; ++n) {
            const double p = px[n];
#pragma omp simd
            for (int k = 0; k < 4; ++k) {
                cur.jx[n][m][k] += p * w[k];
            }
        }
    }

    for (int n = 0; n < 4; ++n) {
        const double xn1 = sx1[n];
        const double xn0 = sx0[n];
        alignas(32) double w[4];
#pragma omp simd
        for (int k = 0; k < 4; ++k) {
            w[k] = xn1 * z_a[k] + xn0 * z_b[k];
        }
        for (int m = 0; m < 3; ++m) {
            const double p = py[m];
#pragma omp simd
            for (int k = 0; k < 4; ++k) {
                cur.jy[n][m][k] += p * w[k];
            }
        }
    }

    for (int n = 0; n < 4; ++n) {
        const double xa = 2.0 * sx1[n] + sx0[n];
        const double xb = 2.0 * sx0[n] + sx1[n];
        for (int m = 0; m < 4; ++m) {
            const double w = sy1[m] * xa + sy0[m] * xb;
            cur.jz[n][m][0] += pz[0] * w;
            cur.jz[n][m][1] += pz[1] * w;
            cur.jz[n][m][2] += pz[2] * w;
        }
    }
}

inline void decompose_esirkepov_4(const Stencil3D<4>& start, const Stencil3D<4>& end, const double qx, const double qy,
                                  const double qz, CellCurrent4& cur) noexcept {
    decompose_esirkepov_4(&start.weights[0], &start.weights[4], &start.weights[8], &end.weights[0], &end.weights[4],
                          &end.weights[8], qx, qy, qz, cur);
}

// Branchless Shape2 weights on [cell-1, cell, cell+1, cell+2] for frac = coord - cell in [0, 1].
inline void shape2_cell_weights(double frac, double w[4]) noexcept {
    const double wl0 = std::max(0.5 - frac, 0.0);
    const double wl2 = std::max(frac - 0.5, 0.0);
    const double t1 = 1.5 - frac;
    w[0] = 0.5 * wl0 * wl0;
    w[3] = 0.5 * wl2 * wl2;
    w[1] = 0.5 * t1 * t1 - 1.5 * wl0 * wl0;
    w[2] = 1.0 - w[0] - w[1] - w[3];
}

// Branchless Shape2 weights on [origin, origin+1, origin+2, origin+3] for u = coord - origin in [0.5, 2.5].
inline void shape2_envelope_weights(double u, double w[4]) noexcept {
    const double o0 = std::max(1.5 - u, 0.0);
    const double o3 = std::max(u - 1.5, 0.0);
    const double d1 = std::abs(u - 1.0);
    const double o1 = std::max(1.5 - d1, 0.0);
    const double i1 = std::max(0.5 - d1, 0.0);
    w[0] = 0.5 * o0 * o0;
    w[3] = 0.5 * o3 * o3;
    w[1] = 0.5 * o1 * o1 - 1.5 * i1 * i1;
    w[2] = 1.0 - w[0] - w[1] - w[3];
}

// Deposit one straight segment with |to[d] - from[d]| <= 1 in cell units.
template <ShapeFunction ShapeFn, int Size, typename Deposit>
void deposit_segment_with_local_stencil(const Vector3R& from_world, const Vector3R& to, const Domain& domain,
                                        const Deposit& deposit) {
    const Vector3R from = domain.to_cell_coordinates(from_world);
    const Vector3I origin = trajectory_stencil_origin<ShapeFn>(from, to);
    static_assert(Size == 4, "trajectory deposition uses a common four-node envelope");
    const Stencil3D<Size> first = make_stencil_at<ShapeFn, Size>(from, origin);
    const Stencil3D<Size> last = make_stencil_at<ShapeFn, Size>(to, origin);
    assert(stencil_support_fits<ShapeFn>(first, from));
    assert(stencil_support_fits<ShapeFn>(last, to));
    deposit(first, last, false);
}

// Absorption tail beyond the cylinder in pieces of at most one cell per axis,
// each on its own four-node stencil, with the timestep normalization of the path.
template <ShapeFunction ShapeFn, int Size, typename Deposit>
void deposit_absorption_tail(const Vector3R& from_world, const Vector3R& to_world, const Domain& domain,
                             const Deposit& deposit) {
    const Vector3R span = domain.to_cell_coordinates(to_world - from_world);
    const double longest = span.abs_max();
    const int pieces = std::max(1, static_cast<int>(std::ceil(longest)));
    Vector3R piece_start = from_world;
    for (int piece = 1; piece <= pieces; ++piece) {
        const Vector3R piece_end =
            piece == pieces ? to_world : from_world + (to_world - from_world) * (double(piece) / pieces);
        deposit_segment_with_local_stencil<ShapeFn, Size>(piece_start, domain.to_cell_coordinates(piece_end), domain,
                                                          deposit);
        piece_start = piece_end;
    }
}

// Keep the cell buffer for the common case. If an endpoint's shape leaves
// that stencil, rebase only that trajectory and scatter its local buffer.
// Both legs of a reflected path retain the full timestep normalization:
// charge differences cancel at the wall hit.
template <ShapeFunction ShapeFn, int Size, typename Deposit>
inline void visit_current_path(const Stencil3D<Size>& start_shape, const Vector3R& start, const Particle& trial,
                               const Domain& domain, const PathPolicy& policy, const Deposit& deposit, int cell_id = -1,
                               int slot_idx = -1) {
    static_assert(Size == 4, "trajectory deposition uses a common four-node envelope");
    ParticleCurrentPath path{trial.coord, trial.coord, {}, false, false};
    if (!domain.contains(trial.coord)) {
        if (policy.events) {
            policy.events->mark_outside();
        }
        if (policy.active()) {
            path = current_particle_path(start, trial, domain, policy, shape_support_radius<ShapeFn>());
        }
    }
    if (policy.events && path.crossing.clipped) {
        policy.events->record(cell_id, slot_idx, {path.crossing.fate, path.crossing.face});
    }
    const Vector3R turn = domain.to_cell_coordinates(path.turn);
    const bool turn_fits = stencil_support_fits<ShapeFn>(start_shape, turn);
    Stencil3D<Size> turn_shape;
    if (turn_fits) {
        turn_shape = make_stencil_at<ShapeFn, Size>(turn, start_shape.origin);
        deposit(start_shape, turn_shape, true);
    } else {
        deposit_segment_with_local_stencil<ShapeFn, Size>(start, turn, domain, deposit);
    }
    if (path.reflected) {
        const Vector3R end = domain.to_cell_coordinates(path.end);
        if (turn_fits && stencil_support_fits<ShapeFn>(start_shape, end)) {
            const Stencil3D<Size> end_shape = make_stencil_at<ShapeFn, Size>(end, start_shape.origin);
            deposit(turn_shape, end_shape, true);
        } else {
            deposit_segment_with_local_stencil<ShapeFn, Size>(path.turn, end, domain, deposit);
        }
    } else if (path.tail) {
        deposit_absorption_tail<ShapeFn, Size>(path.turn, path.end, domain, deposit);
    }
}

// True when a cell's 4-node deposition envelope [cell-1, cell+2] lies strictly inside
// the physical domain (box and optional cylinder), so any endpoint that fits inside the
// cell's 4-node envelope is guaranteed to be inside the domain without per-particle checks.
inline bool cell_envelope_strictly_inside(const Domain& domain, const Vector3I& point_origin) noexcept {
    const Vector3R h = domain.cell_size();
    const Vector3R lo((point_origin.x() - 0.5) * h.x(), (point_origin.y() - 0.5) * h.y(),
                      (point_origin.z() - 0.5) * h.z());
    const Vector3R hi((point_origin.x() + 1.5) * h.x(), (point_origin.y() + 1.5) * h.y(),
                      (point_origin.z() + 1.5) * h.z());
    if (lo.x() < domain.geom.box_min.x() || hi.x() >= domain.geom.box_max.x() || lo.y() < domain.geom.box_min.y() ||
        hi.y() >= domain.geom.box_max.y() || lo.z() < domain.geom.box_min.z() || hi.z() >= domain.geom.box_max.z()) {
        return false;
    }
    if (!domain.geom.use_cylinder) {
        return true;
    }
    for (double x : {lo.x(), hi.x()}) {
        for (double y : {lo.y(), hi.y()}) {
            if (!domain.geom.in_cylinder(Vector3R(x, y, lo.z()))) {
                return false;
            }
        }
    }
    return true;
}

template <ShapeFunction ShapeFn, int ShapeSize>
inline void move_and_calc_current_impl_reference(CellArray<ParticleBin>& particlesData, const Domain& domain,
                                                 double charge, double mpw, const double dt, Field3d& fieldJ,
                                                 const PathPolicy& policy = PathPolicy::none()) {
    RECORD_TIMER;

    constexpr int SMAX = 2 * ShapeSize;
    static_assert(SMAX == 4, "trajectory deposition uses a common four-node envelope");

    const double qx = charge * domain.cell_size().x() / (6 * dt) * mpw;
    const double qy = charge * domain.cell_size().y() / (6 * dt) * mpw;
    const double qz = charge * domain.cell_size().z() / (6 * dt) * mpw;

    const int local_cells = static_cast<int>(particlesData.local_size());
#pragma omp parallel for schedule(dynamic, 64)
    for (int lc = 0; lc < local_cells; ++lc) {
        ParticleBin& particles = particlesData.data()[lc];
        if (particles.empty()) {
            continue;
        }
        const int pk = particlesData.global_index(lc);

        const Vector3I cell_origin = deposition_origin(domain.to_cell_coordinates(particles.front().coord));
        Stencil3D<SMAX> start_shape;
        CurrentBuffer<SMAX> curBuf, cellBuf;
        cellBuf.zero();
        curBuf.zero();

        const int npart = static_cast<int>(particles.size());
        for (int idx = 0; idx < npart; ++idx) {
            Particle particle = particles.get(idx);
            const Vector3R start = particle.coord;
            const Vector3R coord = domain.to_cell_coordinates(start);
            assert(deposition_origin(coord) == cell_origin);
            start_shape = make_stencil_at<ShapeFn, SMAX>(coord, cell_origin);
            particle.move(dt);
            particles.set_coord(idx, particle.coord);

            visit_current_path<ShapeFn>(
                start_shape, start, particle, domain, policy,
                [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool cell_local) {
                    decompose_esirkepov_current_reference(a, b, qx, qy, qz, curBuf);
                    if (cell_local) {
                        cellBuf += curBuf;
                    } else {
                        flush_current_buffer(fieldJ, curBuf, to_storage_index(a.origin), domain.grid, policy.periodic);
                    }
                },
                pk, idx);
        }
        flush_current_buffer(fieldJ, cellBuf, to_storage_index(cell_origin), domain.grid, policy.periodic);
    }
}

template <ShapeFunction ShapeFn, int ShapeSize>
inline void move_and_calc_current_impl(CellArray<ParticleBin>& particlesData, const Domain& domain, double charge,
                                       double mpw, const double dt, Field3d& fieldJ,
                                       const PathPolicy& policy = PathPolicy::none()) {
    RECORD_TIMER;

    constexpr int SMAX = 2 * ShapeSize;
    static_assert(SMAX == 4, "trajectory deposition uses a common four-node envelope");

    const Vector3R h = domain.cell_size();
    const double inv_hx = 1.0 / h.x();
    const double inv_hy = 1.0 / h.y();
    const double inv_hz = 1.0 / h.z();
    const auto is_pow2 = [](double v) noexcept {
        int exp = 0;
        return v > 0.0 && std::frexp(v, &exp) == 0.5;
    };
    const bool exact_inv = is_pow2(h.x()) && is_pow2(h.y()) && is_pow2(h.z());

    const double qx = charge * h.x() / (6 * dt) * mpw;
    const double qy = charge * h.y() / (6 * dt) * mpw;
    const double qz = charge * h.z() / (6 * dt) * mpw;

    const int local_cells = particlesData.local_size();

#pragma omp parallel
    {
        timer::FlatTimer timer("OMP section");

#pragma omp for schedule(dynamic, 32)
        for (int lc = 0; lc < local_cells; ++lc) {
            ParticleBin& bin = particlesData.data()[lc];
            const int npart = static_cast<int>(bin.size());
            if (npart == 0) {
                continue;
            }
            int i, j, k;
            particlesData.global_coords(lc, i, j, k);
            const int cell_id = domain.sind(i, j, k);
            const Vector3I point_origin(i - GHOST_CELLS, j - GHOST_CELLS, k - GHOST_CELLS);
            const Vector3I cell_origin = deposition_origin(point_origin);
            const bool strictly_inside = cell_envelope_strictly_inside(domain, point_origin);

            CellCurrent4 cellBuf;
            cellBuf.zero();

            double* __restrict__ px = bin.x();
            double* __restrict__ py = bin.y();
            double* __restrict__ pz = bin.z();
            const double* __restrict__ pvx = bin.vx();
            const double* __restrict__ pvy = bin.vy();
            const double* __restrict__ pvz = bin.vz();

            const double ox = static_cast<double>(cell_origin.x());
            const double oy = static_cast<double>(cell_origin.y());
            const double oz = static_cast<double>(cell_origin.z());
            const double px0_d = static_cast<double>(point_origin.x());
            const double py0_d = static_cast<double>(point_origin.y());
            const double pz0_d = static_cast<double>(point_origin.z());

            const auto to_cell = [&](double cx, double cy, double cz, double& ux, double& uy, double& uz) noexcept {
                if (exact_inv) {
                    ux = cx * inv_hx;
                    uy = cy * inv_hy;
                    uz = cz * inv_hz;
                } else {
                    ux = cx / h.x();
                    uy = cy / h.y();
                    uz = cz / h.z();
                }
            };

            if constexpr (ShapeFn == Shape2) {
                for (int idx = 0; idx < npart; ++idx) {
                    const double sx_w = px[idx];
                    const double sy_w = py[idx];
                    const double sz_w = pz[idx];
                    const double ex_w = sx_w + pvx[idx] * dt;
                    const double ey_w = sy_w + pvy[idx] * dt;
                    const double ez_w = sz_w + pvz[idx] * dt;
                    px[idx] = ex_w;
                    py[idx] = ey_w;
                    pz[idx] = ez_w;

                    double u0x, u0y, u0z, u1x, u1y, u1z;
                    to_cell(sx_w, sy_w, sz_w, u0x, u0y, u0z);
                    to_cell(ex_w, ey_w, ez_w, u1x, u1y, u1z);
                    const double e_ox = u1x - ox;
                    const double e_oy = u1y - oy;
                    const double e_oz = u1z - oz;

                    // Fast interior path: endpoint fits inside the cell's 4-node envelope
                    // and cannot cross any physical boundary.
                    const bool fits =
                        (e_ox >= 0.5 && e_ox <= 2.5 && e_oy >= 0.5 && e_oy <= 2.5 && e_oz >= 0.5 && e_oz <= 2.5);
                    if (fits && (strictly_inside || domain.contains(Vector3R(ex_w, ey_w, ez_w)))) [[likely]] {
                        double wx0[4], wy0[4], wz0[4], wx1[4], wy1[4], wz1[4];
                        shape2_cell_weights(u0x - px0_d, wx0);
                        shape2_cell_weights(u0y - py0_d, wy0);
                        shape2_cell_weights(u0z - pz0_d, wz0);
                        shape2_envelope_weights(e_ox, wx1);
                        shape2_envelope_weights(e_oy, wy1);
                        shape2_envelope_weights(e_oz, wz1);
                        decompose_esirkepov_4(wx0, wy0, wz0, wx1, wy1, wz1, qx, qy, qz, cellBuf);
                    } else {
                        const Vector3R start(sx_w, sy_w, sz_w);
                        const Particle trial(ex_w, ey_w, ez_w, pvx[idx], pvy[idx], pvz[idx]);
                        const Stencil3D<SMAX> start_shape =
                            make_stencil_at<ShapeFn, SMAX>(Vector3R(u0x, u0y, u0z), cell_origin);
                        visit_current_path<ShapeFn>(
                            start_shape, start, trial, domain, policy,
                            [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool cell_local) {
                                if (cell_local) {
                                    decompose_esirkepov_4(a, b, qx, qy, qz, cellBuf);
                                } else {
                                    CurrentBuffer<SMAX> scratch;
                                    scratch.zero();
                                    decompose_esirkepov_current(a, b, qx, qy, qz, scratch);
                                    flush_current_buffer(fieldJ, scratch, to_storage_index(a.origin), domain.grid,
                                                         policy.periodic);
                                }
                            },
                            cell_id, idx);
                    }
                }
            } else {
                for (int idx = 0; idx < npart; ++idx) {
                    const Vector3R start(px[idx], py[idx], pz[idx]);
                    const Vector3R vel(pvx[idx], pvy[idx], pvz[idx]);
                    const Vector3R end_w = start + vel * dt;
                    px[idx] = end_w.x();
                    py[idx] = end_w.y();
                    pz[idx] = end_w.z();
                    const Particle trial(end_w, vel);
                    const Stencil3D<SMAX> start_shape =
                        make_stencil_at<ShapeFn, SMAX>(domain.to_cell_coordinates(start), cell_origin);
                    visit_current_path<ShapeFn>(
                        start_shape, start, trial, domain, policy,
                        [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool cell_local) {
                            if (cell_local) {
                                decompose_esirkepov_4(a, b, qx, qy, qz, cellBuf);
                            } else {
                                CurrentBuffer<SMAX> scratch;
                                scratch.zero();
                                decompose_esirkepov_current(a, b, qx, qy, qz, scratch);
                                flush_current_buffer(fieldJ, scratch, to_storage_index(a.origin), domain.grid,
                                                     policy.periodic);
                            }
                        },
                        cell_id, idx);
                }
            }
            flush_cell_current4(fieldJ, cellBuf, to_storage_index(cell_origin), domain.grid, policy.periodic);
        }
    }
}

template <ShapeType ST = SHAPE>
inline void move_and_calc_current(CellArray<ParticleBin>& particlesData, const Domain& domain, double charge,
                                  double mpw, const double dt, Field3d& fieldJ,
                                  const PathPolicy& policy = PathPolicy::none()) {
    RECORD_TIMER;

    move_and_calc_current_impl<ShapeKernel<ST>::weight, ShapeKernel<ST>::deposit_half_width>(
        particlesData, domain, charge, mpw, dt, fieldJ, policy);
}

template <ShapeType ST = SHAPE>
inline void move_and_calc_current_reference(CellArray<ParticleBin>& particlesData, const Domain& domain, double charge,
                                            double mpw, const double dt, Field3d& fieldJ,
                                            const PathPolicy& policy = PathPolicy::none()) {
    RECORD_TIMER;
    move_and_calc_current_impl_reference<ShapeKernel<ST>::weight, ShapeKernel<ST>::deposit_half_width>(
        particlesData, domain, charge, mpw, dt, fieldJ, policy);
}
