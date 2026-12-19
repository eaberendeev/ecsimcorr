#pragma once

#include <algorithm>
#include <array>
#include <exception>
#include <numeric>

#include "coupling/current.h"
#include "coupling/gather.h"
#include "guiding_center.h"
#include "simulation/boundary_conditions.h"

namespace corr_drift {

// Quadratic B-spline stencil on periodic Yee faces for B gather, exact
// analytical derivatives dB/dr, and adjoint magnetization deposition.
// Each axis stores both unshifted (node) and half-shifted (cell center)
// owner indices, weights S2, and physical derivatives dS2/dr.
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

// |to| - |from| without catastrophic cancellation when the fields are close.
inline double strength_difference(const Vector3R& from, const Vector3R& to) {
    const double low = std::sqrt(from.squaredNorm());
    const double high = std::sqrt(to.squaredNorm());
    return (to + from).dot(to - from) / (high + low);
}

// Effective direction satisfying b_hat . (end - start) == |end| - |start|
// identically to all orders in the magnetic field rotation.
inline Vector3R betatron_direction(const Vector3R& start_b, const Vector3R& end_b) {
    const double low = std::sqrt(start_b.squaredNorm());
    const double high = std::sqrt(end_b.squaredNorm());
    return (start_b + end_b) / (low + high);
}

class Guide {
    const Domain& domain_;
    const FieldBoundaryConditions& boundaries_;
    const Field3d& field_;
    const Field3d* start_field_ = nullptr;
    const Field3d* end_field_ = nullptr;
    Vector3R constant_;
    bool uniform_ = true;
    std::array<bool, 3> axis_constant_{true, true, true};

    bool field_constant_along(const Field3d& field, int axis) const {
        const Vector3I n = domain_.num_cells();
        if (n[axis] <= 1)
            return true;
        for (int i = 0; i < n.x(); ++i)
            for (int j = 0; j < n.y(); ++j)
                for (int k = 0; k < n.z(); ++k) {
                    const int x0 = axis == 0 ? GHOST_CELLS : i + GHOST_CELLS;
                    const int y0 = axis == 1 ? GHOST_CELLS : j + GHOST_CELLS;
                    const int z0 = axis == 2 ? GHOST_CELLS : k + GHOST_CELLS;
                    for (int c = 0; c < 3; ++c)
                        if (field(i + GHOST_CELLS, j + GHOST_CELLS, k + GHOST_CELLS, c) != field(x0, y0, z0, c))
                            return false;
                }
        return true;
    }

    Vector3R cell_coordinate(const Vector3R& position) const {
        return domain_.to_cell_coordinates(domain_.contains(position) ? position
                                                                      : boundaries_.wrap_periodic(position, domain_));
    }

    MagneticAxis build_axis(double coord, int axis, bool collapse) const {
        MagneticAxis a;
        if (collapse) {
            a.count = 1;
            for (int shift = 0; shift < 2; ++shift) {
                a.index[shift][0] = GHOST_CELLS;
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
            for (int m = 0; m < 3; ++m)
                a.index[shift][m] = domain_.grid.periodic_node_owner(center - 1 + m + GHOST_CELLS, axis);
            a.weight[shift][0] = 0.5 * (0.5 - d) * (0.5 - d);
            a.weight[shift][1] = 0.75 - d * d;
            a.weight[shift][2] = 0.5 * (0.5 + d) * (0.5 + d);
            a.derivative[shift][0] = (d - 0.5) * inv_h;
            a.derivative[shift][1] = (-2.0 * d) * inv_h;
            a.derivative[shift][2] = (0.5 + d) * inv_h;
        }
        return a;
    }

    static Vector3R evaluate_magnetic(const Field3d& source, const MagneticPoint& s) {
        Vector3R result(0.0, 0.0, 0.0);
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
                double plane = 0.0;
                for (int j = 0; j < ny; ++j) {
                    double row = 0.0;
                    for (int k = 0; k < nz; ++k) row += wz[k] * source(ix[i], iy[j], iz[k], c);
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
    static void evaluate_magnetic_and_derivatives(const Field3d& source, const MagneticPoint& s, Vector3R& magnetic_out,
                                                  std::array<Vector3R, 3>& derivatives_out) {
        magnetic_out = Vector3R(0.0, 0.0, 0.0);
        for (int a = 0; a < 3; ++a) derivatives_out[a] = Vector3R(0.0, 0.0, 0.0);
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
                double plane_val = 0.0;
                double plane_dy = 0.0;
                double plane_dz = 0.0;
                for (int j = 0; j < ny; ++j) {
                    double row_val = 0.0;
                    double row_dz = 0.0;
                    for (int k = 0; k < nz; ++k) {
                        const double sample_b = source(ix[i], iy[j], iz[k], c);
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
    // fusing start and end field evaluations when time-varying.
    double edge_secant(double from_coord, const MagneticPoint& from_pt, int axis, double delta,
                       const StrengthPair& p_from, const StrengthPair& p_to) const {
        const double h = domain_.cell_size(axis);
        const double inv_h = 1.0 / h;
        const double du = delta * inv_h;
        const int a1 = (axis + 1) % 3;
        const int a2 = (axis + 2) % 3;
        const int n1 = from_pt.axis[a1].count;
        const int n2 = from_pt.axis[a2].count;
        const bool two_levels = start_field_ && end_field_;
        Vector3R d_start(0.0, 0.0, 0.0);
        Vector3R d_end(0.0, 0.0, 0.0);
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
            const auto add_piece = [&](int center, double d_mid, double theta) {
                const std::array<double, 3> dw{theta * (d_mid - 0.5) * inv_h, theta * (-2.0 * d_mid) * inv_h,
                                               theta * (0.5 + d_mid) * inv_h};
                std::array<int, 3> idx_a;
                for (int m = 0; m < 3; ++m)
                    idx_a[m] = domain_.grid.periodic_node_owner(center - 1 + m + GHOST_CELLS, axis);
                double sum_start = 0.0;
                double sum_end = 0.0;
                for (int m = 0; m < 3; ++m) {
                    double plane_start = 0.0;
                    double plane_end = 0.0;
                    for (int j = 0; j < n1; ++j) {
                        double row_start = 0.0;
                        double row_end = 0.0;
                        for (int k = 0; k < n2; ++k) {
                            Vector3I p;
                            p[axis] = idx_a[m];
                            p[a1] = idx1[j];
                            p[a2] = idx2[k];
                            if (two_levels) {
                                row_start += w2[k] * (*start_field_)(p.x(), p.y(), p.z(), c);
                                row_end += w2[k] * (*end_field_)(p.x(), p.y(), p.z(), c);
                            } else {
                                row_start += w2[k] * field_(p.x(), p.y(), p.z(), c);
                            }
                        }
                        plane_start += w1[j] * row_start;
                        if (two_levels)
                            plane_end += w1[j] * row_end;
                    }
                    sum_start += dw[m] * plane_start;
                    if (two_levels)
                        sum_end += dw[m] * plane_end;
                }
                d_start[c] += sum_start;
                if (two_levels)
                    d_end[c] += sum_end;
            };
            if (c0 == c1) {
                add_piece(c0, 0.5 * (u0 + u1) - c0, 1.0);
            } else {
                const int dir = c1 > c0 ? 1 : -1;
                double pos = u0;
                for (int center = c0;; center += dir) {
                    const double next_pos = center == c1 ? u1 : center + 0.5 * dir;
                    const double theta = (next_pos - pos) / du;
                    add_piece(center, 0.5 * (pos + next_pos) - center, theta);
                    pos = next_pos;
                    if (center == c1)
                        break;
                }
            }
        }
        if (two_levels)
            return 0.5 * (betatron_direction(p_from.start, p_to.start).dot(d_start) +
                          betatron_direction(p_from.end, p_to.end).dot(d_end));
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
          constant_{field(GHOST_CELLS, GHOST_CELLS, GHOST_CELLS, 0), field(GHOST_CELLS, GHOST_CELLS, GHOST_CELLS, 1),
                    field(GHOST_CELLS, GHOST_CELLS, GHOST_CELLS, 2)} {
        for (int axis = 0; axis < 3; ++axis) {
            axis_constant_[axis] = field_constant_along(field_, axis);
            if (axis_constant_[axis] && start_field_)
                axis_constant_[axis] = field_constant_along(*start_field_, axis);
            if (axis_constant_[axis] && end_field_)
                axis_constant_[axis] = field_constant_along(*end_field_, axis);
        }
        uniform_ = !start_field_ && !end_field_ && axis_constant_[0] && axis_constant_[1] && axis_constant_[2];
        if (uniform_)
            check(constant_);
    }

    // Stencil for reading B: collapses axes along which B is constant.
    MagneticPoint magnetic_point(const Vector3R& position) const {
        const Vector3R r = cell_coordinate(position);
        MagneticPoint s;
        for (int axis = 0; axis < 3; ++axis) s.axis[axis] = build_axis(r[axis], axis, axis_constant_[axis]);
        return s;
    }

    // Stencil for depositing M: only collapses 1-cell periodic axes so M
    // retains full spatial variation even when B is uniform along an axis.
    MagneticPoint deposit_point(const Vector3R& position) const {
        const Vector3R r = cell_coordinate(position);
        MagneticPoint s;
        for (int axis = 0; axis < 3; ++axis) s.axis[axis] = build_axis(r[axis], axis, domain_.num_cells(axis) <= 1);
        return s;
    }

    StrengthPair evaluate_pair(const MagneticPoint& s) const {
        if (uniform_)
            return {constant_, constant_};
        if (!start_field_ || !end_field_) {
            const Vector3R value = evaluate_magnetic(field_, s);
            return {value, value};
        }
        Vector3R start_b(0.0, 0.0, 0.0);
        Vector3R end_b(0.0, 0.0, 0.0);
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
                double plane_s = 0.0;
                double plane_e = 0.0;
                for (int j = 0; j < ny; ++j) {
                    double row_s = 0.0;
                    double row_e = 0.0;
                    for (int k = 0; k < nz; ++k) {
                        row_s += wz[k] * (*start_field_)(ix[i], iy[j], iz[k], c);
                        row_e += wz[k] * (*end_field_)(ix[i], iy[j], iz[k], c);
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
        if (!(square > 0) || !std::isfinite(square))
            throw std::runtime_error("DriftKinetic requires finite nonzero total magnetic field");
    }

    Vector3R magnetic(const Vector3R& position) const {
        if (uniform_)
            return constant_;
        return evaluate_magnetic(field_, magnetic_point(position));
    }

    Fields sample(const Field3d& electric, const Vector3R& position) const {
        const Vector3R x = cell_coordinate(position);
        const Vector3I origin = checked_floor_index(x);
        const Stencil3D<2> half =
            make_linear_stencil_at(x, linear_half_shifted_origin(x, origin), Vector3R::Constant(0.5));
        const Stencil3D<4> quadratic = make_deposition_stencil<Shape2>(x);
        Fields result{gather_quadratic_electric(electric, quadratic, half), constant_, {}, {}};
        if (uniform_)
            return result;
        const MagneticPoint s = magnetic_point(position);
        std::array<Vector3R, 3> dB;
        evaluate_magnetic_and_derivatives(field_, s, result.magnetic, dB);
        const double strength = std::sqrt(result.magnetic.squaredNorm());
        const Vector3R b = result.magnetic / strength;
        for (int axis = 0; axis < 3; ++axis) {
            if (axis_constant_[axis])
                continue;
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
        if (uniform_)
            return result;
        const Vector3R end = start + displacement;
        const Vector3R end_r = cell_coordinate(end);
        MagneticPoint pt111;
        for (int axis = 0; axis < 3; ++axis) pt111.axis[axis] = build_axis(end_r[axis], axis, axis_constant_[axis]);
        const StrengthPair p111 = evaluate_pair(pt111);

        const bool var_x = !axis_constant_[0];
        const bool var_y = !axis_constant_[1];
        const bool var_z = !axis_constant_[2];

        // Build intermediate corner stencils by combining 1D axis slices of pt000 and pt111.
        MagneticPoint pt100 = pt000;
        if (var_x)
            pt100.axis[0] = pt111.axis[0];
        MagneticPoint pt110 = pt111;
        if (var_z)
            pt110.axis[2] = pt000.axis[2];
        MagneticPoint pt001 = pt000;
        if (var_z)
            pt001.axis[2] = pt111.axis[2];
        MagneticPoint pt011 = pt111;
        if (var_x)
            pt011.axis[0] = pt000.axis[0];

        const StrengthPair p100 = var_x && displacement.x() != 0.0 ? evaluate_pair(pt100) : p000;
        const StrengthPair p110 = var_z && displacement.z() != 0.0 ? evaluate_pair(pt110) : p111;
        const StrengthPair p001 = var_z && displacement.z() != 0.0 ? evaluate_pair(pt001) : p000;
        const StrengthPair p011 = var_x && displacement.x() != 0.0 ? evaluate_pair(pt011) : p111;

        if (var_x) {
            if (!var_y && !var_z)
                result.grad_strength.x() = edge_secant(start_r.x(), pt000, 0, displacement.x(), p000, p111);
            else
                result.grad_strength.x() = 0.5 * (edge_secant(start_r.x(), pt000, 0, displacement.x(), p000, p100) +
                                                  edge_secant(start_r.x(), pt011, 0, displacement.x(), p011, p111));
        }
        if (var_y) {
            if (!var_x && !var_z)
                result.grad_strength.y() = edge_secant(start_r.y(), pt000, 1, displacement.y(), p000, p111);
            else
                result.grad_strength.y() = 0.5 * (edge_secant(start_r.y(), pt100, 1, displacement.y(), p100, p110) +
                                                  edge_secant(start_r.y(), pt001, 1, displacement.y(), p001, p011));
        }
        if (var_z) {
            if (!var_x && !var_y)
                result.grad_strength.z() = edge_secant(start_r.z(), pt000, 2, displacement.z(), p000, p111);
            else
                result.grad_strength.z() = 0.5 * (edge_secant(start_r.z(), pt110, 2, displacement.z(), p110, p111) +
                                                  edge_secant(start_r.z(), pt000, 2, displacement.z(), p000, p001));
        }
        return result;
    }

    Vector3R wrapped_cell_coordinate(const Vector3R& position) const {
        return cell_coordinate(position);
    }
};

// M = -sum mpw mu b_hat S2_B, the exact transpose of quadratic face gather.
inline void deposit_moment(Field3d& moment, const MagneticPoint& s, const Vector3R& value) {
    const int nx = s.axis[0].count;
    const int ny = s.axis[1].count;
    const int nz = s.axis[2].count;
    for (int c = 0; c < 3; ++c) {
        if (value[c] == 0.0)
            continue;
        const int sx = c == 0 ? 0 : 1;
        const int sy = c == 1 ? 0 : 1;
        const int sz = c == 2 ? 0 : 1;
        const std::array<int, 3>& ix = s.axis[0].index[sx];
        const std::array<int, 3>& iy = s.axis[1].index[sy];
        const std::array<int, 3>& iz = s.axis[2].index[sz];
        const std::array<double, 3>& wx = s.axis[0].weight[sx];
        const std::array<double, 3>& wy = s.axis[1].weight[sy];
        const std::array<double, 3>& wz = s.axis[2].weight[sz];
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < ny; ++j)
                for (int k = 0; k < nz; ++k) {
                    const double contribution = value[c] * wx[i] * wy[j] * wz[k];
#pragma omp atomic update
                    moment(ix[i], iy[j], iz[k], c) += contribution;
                }
    }
}

// An orbit may reject the step. Propagate its error only after the
// OpenMP barrier, without throwing across a work-sharing region.
template <typename Operation>
void for_cells(const ParticlesArray& sp, const Operation& operation) {
    std::exception_ptr failure;
#pragma omp parallel for schedule(dynamic, 8)
    for (int cell = 0; cell < sp.size(); ++cell) {
        if (sp(cell).empty())
            continue;
        try {
            operation(cell);
        } catch (...) {
#pragma omp critical(corr_orbit_failure)
            {
                if (!failure)
                    failure = std::current_exception();
            }
        }
    }
    if (failure)
        std::rethrow_exception(failure);
}

inline void deposit_paths(ParticlesArray& sp, const Guide& guide, const Field3d& electric, double dt,
                          const PathPolicy& policy, Field3d* moment, Paths& paths, bool first_pass) {
    const Domain& domain = sp.get_domain();
    const Vector3R scale = (sp.charge() * sp.mpw() / (6 * dt)) * domain.cell_size();
    constexpr ShapeFunction shape = ShapeKernel<SHAPE_CH>::weight;
    sp.currentOnGrid.setZero();
    if (moment)
        moment->setZero();
    if (first_pass) {
        paths.first.resize(sp.size() + 1);
        paths.first[0] = 0;
        for (int cell = 0; cell < sp.size(); ++cell) paths.first[cell + 1] = paths.first[cell] + sp(cell).size();
        paths.endpoints.resize(paths.first.back());
    }
    for_cells(sp, [&](int cell) {
        const std::vector<Particle>& particles = sp(cell);
        const Vector3I origin = deposition_origin(domain.to_cell_coordinates(particles.front().coord));
        CurrentBuffer<4> buffer;
        buffer.zero();
        size_t index = paths.first[cell];
        for (const Particle& p : particles) {
            // Project p.velocity in the start-of-step total magnetic field B^n,
            // matching the frame used by finish_paths on the previous step.
            const Vector3R start_r = guide.wrapped_cell_coordinate(p.coord);
            const MagneticPoint start_pt = guide.magnetic_point(p.coord);
            const StrengthPair start_pair = guide.evaluate_pair(start_pt);
            const double strength = std::sqrt(start_pair.start.squaredNorm());
            const Vector3R b = start_pair.start / strength;
            const double u = p.velocity.dot(b);
            const double mu = 0.5 * sp.mass() * (p.velocity - u * b).squaredNorm() / strength;
            // The input particle stays at n throughout the field passes.
            // Start the next fixed-point solve at the previous trial endpoint.
            Endpoint& cached = paths.endpoints[index++];
            const Orbit guess = first_pass ? Orbit{{}, u} : Orbit{cached.position - p.coord, cached.parallel};
            const auto sample = [&](const Vector3R& start_pos, const Vector3R& displacement) {
                return guide.sample_step(electric, start_pos, displacement, start_r, start_pt, start_pair);
            };
            const Orbit orbit = push(p.coord, u, mu, sp.charge(), sp.mass(), dt, sample, &guess);
            for (int axis = 0; axis < 3; ++axis)
                if (!(std::abs(orbit.displacement[axis]) < domain.cell_size(axis)))
                    throw std::runtime_error("DriftKinetic displacement reaches one cell, reduce Dt");
            Particle end = p;
            end.coord += orbit.displacement;
            const Stencil3D<4> start = make_stencil_at<shape, 4>(domain.to_cell_coordinates(p.coord), origin);
            visit_current_path<shape>(
                start, p.coord, end, domain, policy, [&](const Stencil3D<4>& a, const Stencil3D<4>& z, bool local) {
                    if (local) {
                        decompose_esirkepov_current(a, z, scale.x(), scale.y(), scale.z(), buffer);
                    } else {
                        CurrentBuffer<4> scratch;
                        scratch.zero();
                        decompose_esirkepov_current(a, z, scale.x(), scale.y(), scale.z(), scratch);
                        flush_current_buffer(sp.currentOnGrid, scratch, to_storage_index(a.origin), domain.grid,
                                             policy.periodic);
                    }
                });
            if (moment && mu > 0.0) {
                // Endpoint-averaged magnetization with exact betatron direction
                // b_hat . (B^{n+1} - B^n) = |B^{n+1}| - |B^n| matches the temporal
                // half of delta(mu |B|) to all orders in delta B.
                const MagneticPoint end_pt = guide.magnetic_point(end.coord);
                const StrengthPair end_pair = guide.evaluate_pair(end_pt);
                const Vector3R dir0 = betatron_direction(start_pair.start, start_pair.end);
                const Vector3R dir1 = betatron_direction(end_pair.start, end_pair.end);
                const double half_moment = -0.5 * sp.mpw() * mu;
                deposit_moment(*moment, guide.deposit_point(p.coord), half_moment * dir0);
                deposit_moment(*moment, guide.deposit_point(end.coord), half_moment * dir1);
            }
            cached = {end.coord, orbit.parallel, mu};
        }
        flush_current_buffer(sp.currentOnGrid, buffer, to_storage_index(origin), domain.grid, policy.periodic);
    });
}

inline void finish_paths(ParticlesArray& sp, Paths& paths, const Guide& final_guide, double work) {
    // Cell reductions avoid a critical section per particle and give
    // reproducible sums across thread counts.
    paths.parallel_energy.assign(sp.size(), 0.);
    paths.energy_change.assign(sp.size(), 0.);
    double total_energy_scale = 0.0;
    for_cells(sp, [&](int cell) {
        double kinetic = 0;
        double delta = 0;
        size_t index = paths.first[cell];
        for (const Particle& p : sp(cell)) {
            const Endpoint& end = paths.endpoints[index++];
            const double energy = 0.5 * sp.mass() * end.parallel * end.parallel;
            kinetic += energy;
            delta += energy + end.mu * final_guide.magnetic(end.position).norm() -
                     0.5 * sp.mass() * p.velocity.squaredNorm();
        }
        paths.parallel_energy[cell] = sp.mpw() * kinetic;
        paths.energy_change[cell] = sp.mpw() * delta;
    });
    for (int cell = 0; cell < sp.size(); ++cell)
        for (const Particle& p : sp(cell)) total_energy_scale += 0.5 * sp.mpw() * sp.mass() * p.velocity.squaredNorm();
    const double energy = std::accumulate(paths.parallel_energy.begin(), paths.parallel_energy.end(), 0.);
    const double defect = work - std::accumulate(paths.energy_change.begin(), paths.energy_change.end(), 0.);
    double lambda = 1;
    if (energy > 0)
        lambda = std::sqrt(1 + defect / energy);
    else if (std::abs(defect) > 1e-13 * std::max(1.0, total_energy_scale) || !std::isfinite(defect))
        throw std::runtime_error("DriftKinetic has no parallel energy for correction");
    if (!std::isfinite(lambda) || lambda <= 0)
        throw std::runtime_error("DriftKinetic invalid parallel energy correction, reduce Dt");
    for_cells(sp, [&](int cell) {
        size_t index = paths.first[cell];
        for (Particle& p : sp(cell)) {
            const Endpoint& end = paths.endpoints[index++];
            const Vector3R field = final_guide.magnetic(end.position);
            const double strength = std::sqrt(field.squaredNorm());
            const Vector3R b = field / strength;
            if (end.mu > 0.0) {
                // Only the magnitude encodes mu. The transverse direction is arbitrary,
                // but must stay orthogonal to b to preserve u = p.velocity.dot(b).
                Vector3R axis = p.velocity - p.velocity.dot(b) * b;
                const double v2 = p.velocity.squaredNorm();
                if (axis.squaredNorm() <= 1e-12 * v2 || axis.squaredNorm() <= 1e-28)
                    axis = b.cross(std::abs(b.x()) < 0.8 ? Vector3R(1, 0, 0) : Vector3R(0, 1, 0));
                axis -= axis.dot(b) * b;
                p.velocity = (lambda * end.parallel) * b +
                             std::sqrt(2 * end.mu * strength / (sp.mass() * axis.squaredNorm())) * axis;
            } else {
                p.velocity = (lambda * end.parallel) * b;
            }
            p.coord = end.position;
        }
    });
}
}   // namespace corr_drift
