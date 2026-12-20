#pragma once

#include <algorithm>
#include <array>
#include <stdexcept>

#include "coupling/gather.h"
#include "fields/field_boundaries.h"
#include "guiding_center.h"

namespace corr_drift {

// Quadratic B-spline stencil on Yee faces for B gather, exact analytical
// derivatives dB/dr, and adjoint magnetization deposition.
// Each axis stores both unshifted (node) and half-shifted (cell center)
// storage indices, weights S2, and physical derivatives dS2/dr.
struct MagneticAxis {
    int count = 3;
    std::array<std::array<int, 3>, 2> index{};
    std::array<std::array<double, 3>, 2> weight{};
    std::array<std::array<double, 3>, 2> derivative{};
};

struct MagneticPoint {
    std::array<MagneticAxis, 3> axis;
};

struct StrengthPair {
    Vector3R start;
    Vector3R end;
};

// Effective direction satisfying b_hat . (end - start) == |end| - |start|
// identically to all orders in the magnetic field rotation.
inline Vector3R betatron_direction(const Vector3R& start_b, const Vector3R& end_b) {
    const double low = std::sqrt(start_b.squaredNorm());
    const double high = std::sqrt(end_b.squaredNorm());
    return (start_b + end_b) / (low + high);
}

class Guide {
    static constexpr int max_knot_steps = 8;

    const Domain& domain_;
    const FieldBoundaryConditions& boundaries_;
    const Field3d& field_;
    const Field3d* start_field_ = nullptr;
    const Field3d* end_field_ = nullptr;
    std::array<bool, 3> periodic_{};
    Vector3I size_;
    std::array<int, 3> stride_{};
    Vector3R constant_;
    bool uniform_ = true;
    std::array<bool, 3> axis_constant_{true, true, true};

    bool field_constant_along(const Field3d& field, int axis) const {
        if (periodic_[axis] && domain_.num_cells(axis) == 1) {
            return true;
        }
        const IndexRange range = boundaries_.active_range(domain_.grid);
        for (int i = range.start.x(); i < range.end.x(); ++i) {
            for (int j = range.start.y(); j < range.end.y(); ++j) {
                for (int k = range.start.z(); k < range.end.z(); ++k) {
                    const int x0 = axis == 0 ? range.start.x() : i;
                    const int y0 = axis == 1 ? range.start.y() : j;
                    const int z0 = axis == 2 ? range.start.z() : k;
                    for (int c = 0; c < 3; ++c) {
                        if (field(i, j, k, c) != field(x0, y0, z0, c)) {
                            return false;
                        }
                    }
                }
            }
        }
        return true;
    }

    int map_read_index(int raw_storage, int axis) const {
        if (periodic_[axis]) {
            return domain_.grid.periodic_node_owner(raw_storage, axis);
        }
        return std::clamp(raw_storage, 0, size_[axis] - 1);
    }

    MagneticAxis build_axis(double coord, int axis, bool collapse, bool clamp_nonperiodic) const {
        MagneticAxis a;
        if (collapse) {
            a.count = 1;
            const int idx = periodic_[axis] ? GHOST_CELLS : 0;
            for (int shift = 0; shift < 2; ++shift) {
                a.index[shift][0] = idx;
                a.weight[shift][0] = 1.0;
                a.derivative[shift][0] = 0.0;
            }
            return a;
        }
        a.count = 3;
        const double inv_h = 1.0 / domain_.cell_size(axis);
        for (int shift = 0; shift < 2; ++shift) {
            const double u = coord - (shift == 1 ? 0.5 : 0.0);
            const int center = checked_floor_index(u + 0.5);
            const double d = u - center;
            for (int m = 0; m < 3; ++m) {
                const int raw = center - 1 + m + GHOST_CELLS;
                if (periodic_[axis]) {
                    a.index[shift][m] = domain_.grid.periodic_node_owner(raw, axis);
                } else {
                    a.index[shift][m] = clamp_nonperiodic ? std::clamp(raw, 0, size_[axis] - 1) : raw;
                }
            }
            a.weight[shift][0] = 0.5 * (0.5 - d) * (0.5 - d);
            a.weight[shift][1] = 0.75 - d * d;
            a.weight[shift][2] = 0.5 * (0.5 + d) * (0.5 + d);
            a.derivative[shift][0] = (d - 0.5) * inv_h;
            a.derivative[shift][1] = (-2.0 * d) * inv_h;
            a.derivative[shift][2] = (0.5 + d) * inv_h;
        }
        return a;
    }

    // Safe quadratic electric gather handling wall-crossing midpoints and
    // Newton trial positions on both periodic and non-periodic axes.
    Vector3R gather_electric(const Field3d& electric, const Vector3R& x) const {
        const Vector3I origin = checked_floor_index(x);
        const Stencil3D<2> half =
            make_linear_stencil_at(x, linear_half_shifted_origin(x, origin), Vector3R::Constant(0.5));
        const Stencil3D<4> quadratic = make_deposition_stencil<Shape2>(x);
        const Vector3I n = domain_.num_cells();
        if (x.x() >= 0.0 && x.x() < n.x() && x.y() >= 0.0 && x.y() < n.y() && x.z() >= 0.0 && x.z() < n.z()) {
            return gather_quadratic_electric(electric, quadratic, half);
        }

        Vector3R result(0.0, 0.0, 0.0);
        const auto gather_comp = [&](int comp, int nx, int ny, int nz) -> double {
            const Vector3I sh_storage = to_storage_index(half.origin);
            double sum = 0.0;
            for (int ix = 0; ix < nx; ++ix) {
                int sx = sh_storage.x() + ix;
                if (periodic_[0]) {
                    sx = domain_.grid.periodic_node_owner(sx, 0);
                } else if (sx < 0 || sx >= size_.x()) {
                    continue;
                }
                const double wx = comp == 0 ? quadratic_electric_weight<true>(quadratic, half, Axis::X, ix)
                                            : quadratic_electric_weight<false>(quadratic, half, Axis::X, ix);
                double plane = 0.0;
                for (int iy = 0; iy < ny; ++iy) {
                    int sy = sh_storage.y() + iy;
                    if (periodic_[1]) {
                        sy = domain_.grid.periodic_node_owner(sy, 1);
                    } else if (sy < 0 || sy >= size_.y()) {
                        continue;
                    }
                    const double wy = comp == 1 ? quadratic_electric_weight<true>(quadratic, half, Axis::Y, iy)
                                                : quadratic_electric_weight<false>(quadratic, half, Axis::Y, iy);
                    double row = 0.0;
                    for (int iz = 0; iz < nz; ++iz) {
                        int sz = sh_storage.z() + iz;
                        if (periodic_[2]) {
                            sz = domain_.grid.periodic_node_owner(sz, 2);
                        } else if (sz < 0 || sz >= size_.z()) {
                            continue;
                        }
                        const double wz = comp == 2 ? quadratic_electric_weight<true>(quadratic, half, Axis::Z, iz)
                                                    : quadratic_electric_weight<false>(quadratic, half, Axis::Z, iz);
                        row += wz * electric(sx, sy, sz, comp);
                    }
                    plane += wy * row;
                }
                sum += wx * plane;
            }
            return sum;
        };
        result.x() = gather_comp(0, 2, 3, 3);
        result.y() = gather_comp(1, 3, 2, 3);
        result.z() = gather_comp(2, 3, 3, 2);
        return result;
    }

    Vector3R evaluate_magnetic(const Field3d& source, const MagneticPoint& s) const {
        Vector3R result(0.0, 0.0, 0.0);
        const double* data = source.data().data();
        const int sx_s = stride_[0];
        const int sy_s = stride_[1];
        const int sz_s = stride_[2];
        const int nx = s.axis[0].count;
        const int ny = s.axis[1].count;
        const int nz = s.axis[2].count;
        for (int c = 0; c < 3; ++c) {
            const int sx = c == 0 ? 0 : 1;
            const int sy = c == 1 ? 0 : 1;
            const int sz = c == 2 ? 0 : 1;
            const std::array<int, 3>& ix = s.axis[0].index[sx];
            const std::array<int, 3>& iy = s.axis[1].index[sy];
            const std::array<int, 3>& iz = s.axis[2].index[sz];
            const std::array<double, 3>& wx = s.axis[0].weight[sx];
            const std::array<double, 3>& wy = s.axis[1].weight[sy];
            const std::array<double, 3>& wz = s.axis[2].weight[sz];
            double sum = 0.0;
            for (int i = 0; i < nx; ++i) {
                const int base_i = ix[i] * sx_s + c;
                double plane = 0.0;
                for (int j = 0; j < ny; ++j) {
                    const int base_ij = base_i + iy[j] * sy_s;
                    double row = 0.0;
                    for (int k = 0; k < nz; ++k) {
                        row += wz[k] * data[base_ij + iz[k] * sz_s];
                    }
                    plane += wy[j] * row;
                }
                sum += wx[i] * plane;
            }
            result[c] = sum;
        }
        check(result);
        return result;
    }

    // Evaluate B and all three physical derivatives dB/dx, dB/dy, dB/dz from
    // one C^1 quadratic Yee-face stencil.
    void evaluate_magnetic_and_derivatives(const Field3d& source, const MagneticPoint& s, Vector3R& magnetic_out,
                                           std::array<Vector3R, 3>& derivatives_out) const {
        magnetic_out = Vector3R(0.0, 0.0, 0.0);
        for (int a = 0; a < 3; ++a) {
            derivatives_out[a] = Vector3R(0.0, 0.0, 0.0);
        }
        const double* data = source.data().data();
        const int sx_s = stride_[0];
        const int sy_s = stride_[1];
        const int sz_s = stride_[2];
        const int nx = s.axis[0].count;
        const int ny = s.axis[1].count;
        const int nz = s.axis[2].count;
        for (int c = 0; c < 3; ++c) {
            const int sx = c == 0 ? 0 : 1;
            const int sy = c == 1 ? 0 : 1;
            const int sz = c == 2 ? 0 : 1;
            const std::array<int, 3>& ix = s.axis[0].index[sx];
            const std::array<int, 3>& iy = s.axis[1].index[sy];
            const std::array<int, 3>& iz = s.axis[2].index[sz];
            const std::array<double, 3>& wx = s.axis[0].weight[sx];
            const std::array<double, 3>& wy = s.axis[1].weight[sy];
            const std::array<double, 3>& wz = s.axis[2].weight[sz];
            const std::array<double, 3>& dwx = s.axis[0].derivative[sx];
            const std::array<double, 3>& dwy = s.axis[1].derivative[sy];
            const std::array<double, 3>& dwz = s.axis[2].derivative[sz];
            double val = 0.0;
            double dx = 0.0;
            double dy = 0.0;
            double dz = 0.0;
            for (int i = 0; i < nx; ++i) {
                const int base_i = ix[i] * sx_s + c;
                double plane_val = 0.0;
                double plane_dy = 0.0;
                double plane_dz = 0.0;
                for (int j = 0; j < ny; ++j) {
                    const int base_ij = base_i + iy[j] * sy_s;
                    double row_val = 0.0;
                    double row_dz = 0.0;
                    for (int k = 0; k < nz; ++k) {
                        const double sample_b = data[base_ij + iz[k] * sz_s];
                        row_val += wz[k] * sample_b;
                        row_dz += dwz[k] * sample_b;
                    }
                    plane_val += wy[j] * row_val;
                    plane_dy += dwy[j] * row_val;
                    plane_dz += wy[j] * row_dz;
                }
                val += wx[i] * plane_val;
                dx += dwx[i] * plane_val;
                dy += wx[i] * plane_dy;
                dz += wx[i] * plane_dz;
            }
            magnetic_out[c] = val;
            derivatives_out[0][c] = dx;
            derivatives_out[1][c] = dy;
            derivatives_out[2][c] = dz;
        }
        check(magnetic_out);
    }

    // Cancellation-free secant (|B(to)| - |B(from)|) / delta along one axis,
    // fusing start and end field evaluations when time-varying. When `p_to_out`
    // is provided, evaluates the endpoint B pair on the same stencil pass so
    // callers avoid reading the 3D slice twice for each Itoh-Abe edge.
    double edge_secant(double from_coord, const MagneticPoint& from_pt, int axis, double delta,
                       const StrengthPair& p_from, const StrengthPair* p_to_in,
                       StrengthPair* p_to_out = nullptr) const {
        const double h = domain_.cell_size(axis);
        const double inv_h = 1.0 / h;
        const double du = delta * inv_h;
        if (!std::isfinite(du) || std::abs(du) > max_knot_steps) {
            throw std::runtime_error("DriftKinetic trial displacement exceeds knot bound, reduce Dt");
        }
        const int a1 = (axis + 1) % 3;
        const int a2 = (axis + 2) % 3;
        const int n1 = from_pt.axis[a1].count;
        const int n2 = from_pt.axis[a2].count;
        const int sa = stride_[axis];
        const int s1_stride = stride_[a1];
        const int s2_stride = stride_[a2];
        const bool two_levels = start_field_ && end_field_;
        const double* data_start = two_levels ? start_field_->data().data() : field_.data().data();
        const double* data_end = two_levels ? end_field_->data().data() : nullptr;
        Vector3R d_start(0.0, 0.0, 0.0);
        Vector3R d_end(0.0, 0.0, 0.0);
        Vector3R to_start(0.0, 0.0, 0.0);
        Vector3R to_end(0.0, 0.0, 0.0);
        for (int c = 0; c < 3; ++c) {
            const int s_axis = c == axis ? 0 : 1;
            const int s1 = c == a1 ? 0 : 1;
            const int s2 = c == a2 ? 0 : 1;
            const std::array<int, 3>& idx1 = from_pt.axis[a1].index[s1];
            const std::array<int, 3>& idx2 = from_pt.axis[a2].index[s2];
            const std::array<double, 3>& w1 = from_pt.axis[a1].weight[s1];
            const std::array<double, 3>& w2 = from_pt.axis[a2].weight[s2];
            const double u0 = from_coord - (s_axis == 1 ? 0.5 : 0.0);
            const double u1 = u0 + du;
            const int c0 = checked_floor_index(u0 + 0.5);
            const int c1 = checked_floor_index(u1 + 0.5);
            if (std::abs(c1 - c0) > max_knot_steps) {
                throw std::runtime_error("DriftKinetic trial displacement exceeds knot bound, reduce Dt");
            }
            const auto add_piece = [&](int center, double d_mid, double theta, bool eval_end) {
                const std::array<double, 3> dw{theta * (d_mid - 0.5) * inv_h, theta * (-2.0 * d_mid) * inv_h,
                                               theta * (0.5 + d_mid) * inv_h};
                std::array<double, 3> w_end{};
                if (eval_end) {
                    const double d1 = u1 - center;
                    w_end[0] = 0.5 * (0.5 - d1) * (0.5 - d1);
                    w_end[1] = 0.75 - d1 * d1;
                    w_end[2] = 0.5 * (0.5 + d1) * (0.5 + d1);
                }
                std::array<int, 3> idx_a;
                for (int m = 0; m < 3; ++m) {
                    idx_a[m] = map_read_index(center - 1 + m + GHOST_CELLS, axis);
                }
                double sum_start = 0.0;
                double sum_end = 0.0;
                double val_start = 0.0;
                double val_end = 0.0;
                for (int m = 0; m < 3; ++m) {
                    const int base_m = idx_a[m] * sa + c;
                    double plane_start = 0.0;
                    double plane_end = 0.0;
                    for (int j = 0; j < n1; ++j) {
                        const int base_mj = base_m + idx1[j] * s1_stride;
                        double row_start = 0.0;
                        double row_end = 0.0;
                        if (two_levels) {
                            for (int k = 0; k < n2; ++k) {
                                const int flat = base_mj + idx2[k] * s2_stride;
                                row_start += w2[k] * data_start[flat];
                                row_end += w2[k] * data_end[flat];
                            }
                            plane_start += w1[j] * row_start;
                            plane_end += w1[j] * row_end;
                        } else {
                            for (int k = 0; k < n2; ++k) {
                                row_start += w2[k] * data_start[base_mj + idx2[k] * s2_stride];
                            }
                            plane_start += w1[j] * row_start;
                        }
                    }
                    sum_start += dw[m] * plane_start;
                    if (eval_end) {
                        val_start += w_end[m] * plane_start;
                    }
                    if (two_levels) {
                        sum_end += dw[m] * plane_end;
                        if (eval_end) {
                            val_end += w_end[m] * plane_end;
                        }
                    }
                }
                d_start[c] += sum_start;
                if (eval_end) {
                    to_start[c] = val_start;
                }
                if (two_levels) {
                    d_end[c] += sum_end;
                    if (eval_end) {
                        to_end[c] = val_end;
                    }
                }
            };
            if (c0 == c1) {
                add_piece(c0, 0.5 * (u0 + u1) - c0, 1.0, p_to_out != nullptr);
            } else {
                const int dir = c1 > c0 ? 1 : -1;
                double pos = u0;
                for (int center = c0;; center += dir) {
                    const bool is_last = center == c1;
                    const double next_pos = is_last ? u1 : center + 0.5 * dir;
                    const double theta = (next_pos - pos) / du;
                    add_piece(center, 0.5 * (pos + next_pos) - center, theta, is_last && p_to_out != nullptr);
                    pos = next_pos;
                    if (is_last) {
                        break;
                    }
                }
            }
        }
        StrengthPair p_to;
        if (p_to_out != nullptr) {
            check(to_start);
            if (two_levels) {
                check(to_end);
                p_to = {to_start, to_end};
            } else {
                p_to = {to_start, to_start};
            }
            *p_to_out = p_to;
        } else {
            p_to = *p_to_in;
        }
        if (two_levels) {
            return 0.5 * (betatron_direction(p_from.start, p_to.start).dot(d_start) +
                          betatron_direction(p_from.end, p_to.end).dot(d_end));
        }
        return betatron_direction(p_from.start, p_to.start).dot(d_start);
    }

   public:
    Guide(const Domain& domain, const FieldBoundaryConditions& boundaries, const Field3d& field,
          const Field3d* start_field = nullptr, const Field3d* end_field = nullptr)
        : domain_(domain),
          boundaries_(boundaries),
          field_(field),
          start_field_(start_field),
          end_field_(end_field),
          periodic_{boundaries.is_periodic(0), boundaries.is_periodic(1), boundaries.is_periodic(2)},
          size_(domain.size()),
          stride_{domain.size().y() * domain.size().z() * 3, domain.size().z() * 3, 3},
          constant_{field(GHOST_CELLS, GHOST_CELLS, GHOST_CELLS, 0), field(GHOST_CELLS, GHOST_CELLS, GHOST_CELLS, 1),
                    field(GHOST_CELLS, GHOST_CELLS, GHOST_CELLS, 2)} {
        if ((start_field_ == nullptr) != (end_field_ == nullptr)) {
            throw std::invalid_argument("Guide requires both start_field and end_field or neither");
        }
        for (int axis = 0; axis < 3; ++axis) {
            axis_constant_[axis] = field_constant_along(field_, axis);
            if (axis_constant_[axis] && start_field_) {
                axis_constant_[axis] = field_constant_along(*start_field_, axis);
            }
            if (axis_constant_[axis] && end_field_) {
                axis_constant_[axis] = field_constant_along(*end_field_, axis);
            }
        }
        uniform_ = !start_field_ && !end_field_ && axis_constant_[0] && axis_constant_[1] && axis_constant_[2];
        if (uniform_) {
            check(constant_);
        }
    }

    const std::array<bool, 3>& periodic() const noexcept {
        return periodic_;
    }

    const Field3d& field() const noexcept {
        return field_;
    }

    // Stencil for reading B: collapses axes along which B is constant.
    MagneticPoint magnetic_point_at(const Vector3R& r) const {
        MagneticPoint s;
        for (int axis = 0; axis < 3; ++axis) {
            s.axis[axis] = build_axis(r[axis], axis, axis_constant_[axis], true);
        }
        return s;
    }

    MagneticPoint magnetic_point(const Vector3R& position) const {
        return magnetic_point_at(cell_coordinate(position));
    }

    // Stencil for depositing M: only collapses 1-cell periodic axes so M
    // retains full spatial variation even when B is uniform along an axis.
    // Non-periodic indices are left unclamped so deposit_moment skips nodes
    // outside storage rather than piling weight onto boundary ghost layers.
    MagneticPoint deposit_point(const Vector3R& position) const {
        const Vector3R r = cell_coordinate(position);
        MagneticPoint s;
        for (int axis = 0; axis < 3; ++axis) {
            const bool collapse = periodic_[axis] && domain_.num_cells(axis) <= 1;
            s.axis[axis] = build_axis(r[axis], axis, collapse, false);
        }
        return s;
    }

    StrengthPair evaluate_pair(const MagneticPoint& s) const {
        if (uniform_) {
            return {constant_, constant_};
        }
        if (!start_field_ || !end_field_) {
            const Vector3R value = evaluate_magnetic(field_, s);
            return {value, value};
        }
        Vector3R start_b(0.0, 0.0, 0.0);
        Vector3R end_b(0.0, 0.0, 0.0);
        const double* data_s = start_field_->data().data();
        const double* data_e = end_field_->data().data();
        const int sx_s = stride_[0];
        const int sy_s = stride_[1];
        const int sz_s = stride_[2];
        const int nx = s.axis[0].count;
        const int ny = s.axis[1].count;
        const int nz = s.axis[2].count;
        for (int c = 0; c < 3; ++c) {
            const int sx = c == 0 ? 0 : 1;
            const int sy = c == 1 ? 0 : 1;
            const int sz = c == 2 ? 0 : 1;
            const std::array<int, 3>& ix = s.axis[0].index[sx];
            const std::array<int, 3>& iy = s.axis[1].index[sy];
            const std::array<int, 3>& iz = s.axis[2].index[sz];
            const std::array<double, 3>& wx = s.axis[0].weight[sx];
            const std::array<double, 3>& wy = s.axis[1].weight[sy];
            const std::array<double, 3>& wz = s.axis[2].weight[sz];
            double sum_s = 0.0;
            double sum_e = 0.0;
            for (int i = 0; i < nx; ++i) {
                const int base_i = ix[i] * sx_s + c;
                double plane_s = 0.0;
                double plane_e = 0.0;
                for (int j = 0; j < ny; ++j) {
                    const int base_ij = base_i + iy[j] * sy_s;
                    double row_s = 0.0;
                    double row_e = 0.0;
                    for (int k = 0; k < nz; ++k) {
                        const int flat = base_ij + iz[k] * sz_s;
                        row_s += wz[k] * data_s[flat];
                        row_e += wz[k] * data_e[flat];
                    }
                    plane_s += wy[j] * row_s;
                    plane_e += wy[j] * row_e;
                }
                sum_s += wx[i] * plane_s;
                sum_e += wx[i] * plane_e;
            }
            start_b[c] = sum_s;
            end_b[c] = sum_e;
        }
        check(start_b);
        check(end_b);
        return {start_b, end_b};
    }

    static void check(const Vector3R& value) {
        const double square = value.squaredNorm();
        if (!(square > 0) || !std::isfinite(square)) {
            throw std::runtime_error("DriftKinetic requires finite nonzero total magnetic field");
        }
    }

    Vector3R magnetic(const Vector3R& position) const {
        if (uniform_) {
            return constant_;
        }
        return evaluate_magnetic(field_, magnetic_point(position));
    }

    Fields sample(const Field3d& electric, const Vector3R& position) const {
        const Vector3R x = cell_coordinate(position);
        Fields result{gather_electric(electric, x), constant_, {}, {}};
        if (uniform_) {
            return result;
        }
        const MagneticPoint s = magnetic_point_at(x);
        std::array<Vector3R, 3> dB;
        evaluate_magnetic_and_derivatives(field_, s, result.magnetic, dB);
        const double strength = std::sqrt(result.magnetic.squaredNorm());
        const Vector3R b = result.magnetic / strength;
        for (int axis = 0; axis < 3; ++axis) {
            if (axis_constant_[axis]) {
                continue;
            }
            Vector3R unit{};
            unit[axis] = 1.0;
            const double grad_b = b.dot(dB[axis]);
            result.grad_strength[axis] = grad_b;
            const Vector3R db_unit = (dB[axis] - grad_b * b) / strength;
            result.curl_direction += unit.cross(db_unit);
        }
        return result;
    }

    // Symmetric Itoh-Abe discrete gradient of the C^1 quadratic |B| along
    // `displacement`, evaluated via cancellation-free piecewise-quadratic
    // secants so grad_strength . displacement == delta|B|_spatial to machine
    // precision for all displacements with zero cross-axis leakage.
    Fields sample_step(const Field3d& electric, const Vector3R& start, const Vector3R& displacement,
                       const Vector3R& start_r, const MagneticPoint& pt000, const StrengthPair& p000) const {
        Fields result = sample(electric, start + 0.5 * displacement);
        if (uniform_) {
            return result;
        }
        if (displacement.squaredNorm() == 0.0) {
            if (start_field_ && end_field_) {
                Vector3R b0;
                Vector3R b1;
                std::array<Vector3R, 3> dB0;
                std::array<Vector3R, 3> dB1;
                evaluate_magnetic_and_derivatives(*start_field_, pt000, b0, dB0);
                evaluate_magnetic_and_derivatives(*end_field_, pt000, b1, dB1);
                const Vector3R dir0 = b0 / std::sqrt(b0.squaredNorm());
                const Vector3R dir1 = b1 / std::sqrt(b1.squaredNorm());
                for (int axis = 0; axis < 3; ++axis) {
                    if (!axis_constant_[axis]) {
                        result.grad_strength[axis] = 0.5 * (dir0.dot(dB0[axis]) + dir1.dot(dB1[axis]));
                    }
                }
            }
            return result;
        }
        // Average the x-y-z and z-y-x coordinate paths. Each edge returns
        // the next corner field together with its secant. Reuse the common
        // endpoint on the reverse traversal.
        const int varying = std::count(axis_constant_.begin(), axis_constant_.end(), false);
        if (varying == 0) {
            return result;
        }
        if (varying == 1) {
            const int axis = std::find(axis_constant_.begin(), axis_constant_.end(), false) - axis_constant_.begin();
            StrengthPair endpoint;
            result.grad_strength[axis] =
                edge_secant(start_r[axis], pt000, axis, displacement[axis], p000, nullptr, &endpoint);
            return result;
        }
        const MagneticPoint end = magnetic_point(start + displacement);
        StrengthPair endpoint;
        for (int direction : {1, -1}) {
            MagneticPoint corner = pt000;
            StrengthPair field = p000;
            int remaining = varying;
            for (int i = 0; i < 3; ++i) {
                const int axis = direction > 0 ? i : 2 - i;
                if (axis_constant_[axis]) {
                    continue;
                }
                const bool last = --remaining == 0;
                const bool reuse = last && direction < 0;
                StrengthPair next;
                const double slope = edge_secant(start_r[axis], corner, axis, displacement[axis], field,
                                                 reuse ? &endpoint : nullptr, reuse ? nullptr : &next);
                if (direction > 0) {
                    result.grad_strength[axis] = slope;
                } else {
                    result.grad_strength[axis] = 0.5 * (result.grad_strength[axis] + slope);
                }
                if (!last) {
                    corner.axis[axis] = end.axis[axis];
                    field = next;
                } else if (!reuse) {
                    endpoint = next;
                }
            }
        }
        return result;
    }

    Vector3R cell_coordinate(const Vector3R& position) const {
        return domain_.to_cell_coordinates(domain_.contains(position) ? position
                                                                      : boundaries_.wrap_periodic(position, domain_));
    }
};

}   // namespace corr_drift
