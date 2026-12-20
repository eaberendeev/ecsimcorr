#include "assert_contract.h"
#include "coupling/current.h"
#include "coupling/gather.h"
#include "raw_gather_reference.h"
#include "test_case.h"

namespace {
// Absolute roundoff bound for the small tensor sums (field magnitudes below 100).
constexpr double tolerance = 1e-13;

void vector_near(const Vector3R& actual, const Vector3R& expected, const std::string& name) {
    for (int d = 0; d < 3; ++d) {
        check::near(actual[d], expected[d], tolerance, name + " component " + std::to_string(d));
    }
}

template <ShapeType ST>
void shape_moments() {
    // Coordinates are in cell units. Reproduce a constant and a linear function
    // on both integer and half-integer nodes, including the origin crossings.
    for (double x : {-1.500001, -1.5, -1.499999, -0.500001, -0.5, -0.499999, -0.000001, 0.0, 0.000001, 0.499999, 0.5,
                     0.500001, 2.37}) {
        for (double shift : {0.0, 0.5}) {
            const Vector3R position(x, x + 0.17, x - 0.23);
            const auto stencil = make_point_stencil<ST>(position, Vector3R::Constant(shift));
            constexpr int N = ST == ShapeType::Linear ? 2 : 3;
            const auto fixed =
                make_stencil_at<ShapeKernel<ST>::weight, N>(position, stencil.origin, Vector3R::Constant(shift));
            for (int axis = 0; axis < 3; ++axis) {
                double sum = 0, moment = 0;
                for (int n = 0; n < N; ++n) {
                    const double w = stencil(n, static_cast<Axis>(axis));
                    check::require(w >= 0 && std::isfinite(w), "finite nonnegative weight");
                    sum += w;
                    moment += (stencil.node(n, static_cast<Axis>(axis)) + shift) * w;
                    check::near(fixed(n, static_cast<Axis>(axis)), w, 0, "given-origin factory applies shift");
                }
                check::near(sum, 1, tolerance, "partition of unity");
                check::near(moment, position[axis], tolerance, "first spatial moment");
            }
        }
    }
    // An explicit wider origin must be used as supplied, with the shift applied
    // once. Expected weights below follow the polynomial definition directly.
    const auto wide = make_stencil_at<ShapeKernel<ST>::weight, 4>(Vector3R(0.25, 0.5, 0.75), Vector3I::Constant(-1));
    for (Axis axis : {Axis::X, Axis::Y, Axis::Z}) {
        double sum = 0;
        for (int local = 0; local < 4; ++local) {
            sum += wide(local, axis);
        }
        check::near(sum, 1, tolerance, "four-node stencil preserves unity");
    }
    const auto fixed = make_stencil_at<ShapeKernel<ST>::weight, 4>(Vector3R::Constant(0.75), Vector3I::Constant(-1),
                                                                   Vector3R::Constant(0.5));
    check::require(fixed.origin == Vector3I::Constant(-1), "explicit logical origin is preserved");
    const std::array<double, 4> expected = ST == ShapeType::Linear ? std::array<double, 4>{0, 0.75, 0.25, 0}
                                                                   : std::array<double, 4>{0.03125, 0.6875, 0.28125, 0};
    for (int axis = 0; axis < 3; ++axis) {
        for (int n = 0; n < 4; ++n) {
            check::near(fixed(n, static_cast<Axis>(axis)), expected[n], tolerance, "given-origin polynomial weights");
        }
    }
}

double affine(const Vector3R& p, int component) {
    return 0.7 + component * 1.1 + (component + 1) * p.x() - 0.3 * p.y() + 0.2 * p.z();
}

// Independent Yee locations: E has half an interval in its component direction;
// B has half an interval in the other two directions.
Vector3R yee_position(const Grid& grid, Vector3I node, int component, bool magnetic) {
    Vector3R p;
    for (int a = 0; a < 3; ++a) {
        p[a] = (node[a] + ((magnetic ? a != component : a == component) ? 0.5 : 0.0)) * grid.cell_size(a);
    }
    return p;
}

template <ShapeType ST>
void gather_fields() {
    constexpr int ghost = GHOST_CELLS;
    {
        const Grid grid(Vector3R(0.5, 1.25, 2), Vector3I(5, 6, 7));
        Field3d electric(grid.size(), 3), magnetic(grid.size(), 3);
        for (bool constant : {true, false}) {
            for (int i = -ghost; i <= 5 + ghost; ++i) {
                for (int j = -ghost; j <= 6 + ghost; ++j) {
                    for (int k = -ghost; k <= 7 + ghost; ++k) {
                        const auto raw = to_storage_index({i, j, k});
                        for (int d = 0; d < 3; ++d) {
                            electric(raw.x(), raw.y(), raw.z(), d) =
                                constant ? d + 2.0 : affine(yee_position(grid, {i, j, k}, d, false), d);
                            magnetic(raw.x(), raw.y(), raw.z(), d) =
                                constant ? d + 2.0 : affine(yee_position(grid, {i, j, k}, d, true), d);
                        }
                    }
                }
            }
            for (const Vector3R coord : {Vector3R(0.0, 0.0, 0.0), Vector3R(0.5, 0.5, 0.5), Vector3R(1.13, 2.72, 3.41),
                                         Vector3R(4.9, 5.8, 6.7), Vector3R(-0.2, 0.1, -0.1)}) {
                if (ghost == 1 && coord.x() < 0) {
                    continue;
                }
                const auto no = make_point_stencil<ST>(coord);
                const auto sh = make_point_stencil<ST>(coord, Vector3R::Constant(0.5));
                Vector3R expected;
                const Vector3R physical(coord.x() * 0.5, coord.y() * 1.25, coord.z() * 2);
                for (int d = 0; d < 3; ++d) {
                    expected[d] = constant ? d + 2.0 : affine(physical, d);
                }
                vector_near(interpolateE(electric, no, sh), expected, "electric affine reproduction");
                vector_near(interpolateB(magnetic, no, sh), expected, "magnetic affine reproduction");
                if constexpr (ST == ShapeType::Quadratic) {
                    const Stencil3D<2> half = make_linear_stencil_at(
                        coord, linear_half_shifted_origin(coord, checked_floor_index(coord)), Vector3R::Constant(0.5));
                    vector_near(gather_quadratic_electric(electric, make_deposition_stencil<Shape2>(coord), half),
                                expected, "compatible electric affine reproduction");
                }
            }
        }
    }
}

template <ShapeType ST>
void point_current_work() {
    constexpr int ghost = GHOST_CELLS;
    constexpr int N = ST == ShapeType::Linear ? 2 : 3;
    {
        const Grid grid(Vector3R(0.5, 1.25, 2), Vector3I(5, 6, 7));
        Field3d field(grid.size(), 3), current(grid.size(), 3);
        for (int i = 0; i < grid.size().x(); ++i) {
            for (int j = 0; j < grid.size().y(); ++j) {
                for (int k = 0; k < grid.size().z(); ++k) {
                    for (int d = 0; d < 3; ++d) {
                        field(i, j, k, d) = std::sin(0.3 * i - 0.4 * j + 0.17 * k + d);
                    }
                }
            }
        }
        for (const Vector3R coord : {Vector3R(0.0, 0.0, 0.0), Vector3R(0.5, 0.5, 0.5), Vector3R(1.13, 2.72, 3.41),
                                     Vector3R(5, 6, 7), Vector3R(-0.2, 0.1, -0.1)}) {
            if (ghost == 1 && coord.x() < 0) {
                continue;
            }
            current.setZero();
            const auto no = make_point_stencil<ST>(coord);
            const auto sh = make_point_stencil<ST>(coord, Vector3R::Constant(0.5));
            Vector3I origin;
            for (int a = 0; a < 3; ++a) {
                origin[a] = std::min(no.origin[a], sh.origin[a]);
            }
            CurrentBuffer<N + 1> buffer;
            buffer.zero();
            const Vector3R value(0.7, -1.2, 2.3);
            // Accumulating twice also checks that deposition adds to the buffer.
            decompose_point_current(no, sh, value * 0.25, buffer, origin);
            decompose_point_current(no, sh, value * 0.75, buffer, origin);
            flush_current_buffer(current, buffer, to_storage_index(origin));
            Vector3R total(0.0, 0.0, 0.0);
            double grid_work = 0;
            for (int i = 0; i < grid.size().x(); ++i) {
                for (int j = 0; j < grid.size().y(); ++j) {
                    for (int k = 0; k < grid.size().z(); ++k) {
                        for (int d = 0; d < 3; ++d) {
                            total[d] += current(i, j, k, d);
                            grid_work += current(i, j, k, d) * field(i, j, k, d);
                        }
                    }
                }
            }
            vector_near(total, value, "total deposited current");
            const auto gathered = interpolateE(field, no, sh);
            double particle_work = 0;
            for (int d = 0; d < 3; ++d) {
                particle_work += value[d] * gathered[d];
            }
            check::near(grid_work, particle_work, tolerance, "gather/scatter work equality");
            if constexpr (ST == ShapeType::Quadratic) {
                // The compatible point current is the adjoint of the Corr force gather.
                const Stencil3D<4> shape = make_deposition_stencil<Shape2>(coord);
                const Stencil3D<2> half = make_linear_stencil_at(
                    coord, linear_half_shifted_origin(coord, checked_floor_index(coord)), Vector3R::Constant(0.5));
                CurrentBuffer<4> compatible;
                compatible.zero();
                decompose_quadratic_point_current(shape, half, value, compatible);
                current.setZero();
                flush_current_buffer(current, compatible, to_storage_index(shape.origin));
                double compatible_work = 0;
                for (int i = 0; i < grid.size().x(); ++i) {
                    for (int j = 0; j < grid.size().y(); ++j) {
                        for (int k = 0; k < grid.size().z(); ++k) {
                            for (int d = 0; d < 3; ++d) {
                                compatible_work += current(i, j, k, d) * field(i, j, k, d);
                            }
                        }
                    }
                }
                check::near(compatible_work, value.dot(gather_quadratic_electric(field, shape, half)), tolerance,
                            "compatible point current is the adjoint of the compatible gather");
            }
        }
    }
}

void invalid_stencil_coordinates_are_rejected() {
    const int minimum = std::numeric_limits<int>::min(), maximum = std::numeric_limits<int>::max();
    check::equal(checked_floor_index(double(maximum - 1), 1), maximum, "positive offset reaches the upper bound");
    check::equal(checked_floor_index(double(minimum + 1), -1), minimum, "negative offset reaches the lower bound");
    check::equal(checked_floor_index(-1.0, minimum + 1), minimum, "large negative offset stays representable");
    check::equal(checked_floor_index(-1.0, maximum), maximum - 1, "large positive offset stays representable");
    check::assertion_fails([&] { checked_floor_index(double(maximum) + 1, -1); });
    check::assertion_fails([&] { checked_floor_index(double(minimum) - 1, 1); });
    check::assertion_fails([&] { checked_floor_index(double(minimum), -1); });
    check::assertion_fails([&] { checked_floor_index(double(maximum), 1); });
    for (double invalid : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(), 1e300}) {
        check::assertion_fails([&] { make_point_stencil<ShapeType::Linear>(Vector3R(invalid, 0, 0)); });
    }
    check::assertion_fails(
        [] { make_stencil_at<Shape, 4>(Vector3R(0.0, 0.0, 0.0), Vector3I(std::numeric_limits<int>::max(), 0, 0)); });
}

template <ShapeFunction ShapeFn>
void deposition_envelopes_contain_support() {
    constexpr double radius = ShapeFn == Shape2 ? 1.5 : 1.0;
    Stencil3D<4> stencil;
    stencil.origin = Vector3I(-2, 3, 1);
    for (int axis = 0; axis < 3; ++axis) {
        Vector3R point(-1, 4, 2);
        const double lower = stencil.origin[axis] + radius - 1;
        const double upper = stencil.origin[axis] + 4 - radius;
        for (double boundary : {lower, upper}) {
            point[axis] = boundary;
            check::require(stencil_support_fits<ShapeFn>(stencil, point), "zero outer weights fit at boundary");
        }
        point[axis] = std::nextafter(lower, -INFINITY);
        check::require(!stencil_support_fits<ShapeFn>(stencil, point), "nonzero lower support cannot be clipped");
        point[axis] = std::nextafter(upper, INFINITY);
        check::require(!stencil_support_fits<ShapeFn>(stencil, point), "nonzero upper support cannot be clipped");
    }
    for (double start : {-1.75, -0.5, -0.01, 0.0, 0.5, 1.75}) {
        for (double step : {-1.0, -0.25, 0.0, 0.25, 1.0}) {
            const Vector3R from = Vector3R::Constant(start);
            Vector3R to = Vector3R::Constant(start + step);
            const Vector3I origin = trajectory_stencil_origin<ShapeFn>(from, to);
            const Stencil3D<4> first = make_stencil_at<ShapeFn, 4>(from, origin);
            const Stencil3D<4> last = make_stencil_at<ShapeFn, 4>(to, origin);
            check::require(stencil_support_fits<ShapeFn>(first, from) && stencil_support_fits<ShapeFn>(last, to),
                           "trajectory envelope contains both complete endpoint supports");
            for (Axis axis : {Axis::X, Axis::Y, Axis::Z}) {
                double first_sum = 0, last_sum = 0;
                for (int n = 0; n < 4; ++n) {
                    first_sum += first(n, axis);
                    last_sum += last(n, axis);
                }
                check::near(first_sum, 1, 2e-15, "start support partition of unity");
                check::near(last_sum, 1, 2e-15, "end support partition of unity");
            }
        }
    }
}

void legacy_linear_agreement() {
    const Grid grid(Vector3R::Constant(1), Vector3I(5, 6, 7));
    Field3d field(grid.size(), 3);
    for (int i = 0; i < grid.size().x(); ++i) {
        for (int j = 0; j < grid.size().y(); ++j) {
            for (int k = 0; k < grid.size().z(); ++k) {
                for (int d = 0; d < 3; ++d) {
                    field(i, j, k, d) = std::cos(0.2 * i + 0.3 * j - 0.1 * k + d);
                }
            }
        }
    }
    for (const Vector3R coord :
         {Vector3R(0.0, 0.0, 0.0), Vector3R(0.5, 0.5, 0.5), Vector3R(1.13, 2.72, 3.41), Vector3R(4.9, 5.8, 6.7)}) {
        vector_near(interpolateE(field, make_point_stencil<ShapeType::Linear>(coord),
                                 make_point_stencil<ShapeType::Linear>(coord, Vector3R::Constant(0.5))),
                    raw_gather_reference::interpolateE_linear(field, coord), "legacy linear electric gather");
        vector_near(interpolateB(field, make_point_stencil<ShapeType::Linear>(coord),
                                 make_point_stencil<ShapeType::Linear>(coord, Vector3R::Constant(0.5))),
                    raw_gather_reference::interpolateB_linear(field, coord), "legacy linear magnetic gather");
    }
}
}   // namespace

int main() {
    return check::run([] {
        check::scenario("Linear deposition and trajectory support", deposition_envelopes_contain_support<Shape>);
        check::scenario("Quadratic deposition and trajectory support", deposition_envelopes_contain_support<Shape2>);
        check::scenario("Invalid stencil coordinates and integer overflow", invalid_stencil_coordinates_are_rejected);
        check::scenario("Linear shape preserves unity and first moment across shifted origin",
                        shape_moments<ShapeType::Linear>);
        check::scenario("Quadratic shape preserves unity and first moment across shifted origin",
                        shape_moments<ShapeType::Quadratic>);
        check::scenario("Linear gathers reproduce constant and affine Yee fields",
                        [] { gather_fields<ShapeType::Linear>(); });
        check::scenario("Quadratic gathers reproduce constant and affine Yee fields",
                        [] { gather_fields<ShapeType::Quadratic>(); });
        check::scenario("Linear current conserves sum and grid-particle work",
                        [] { point_current_work<ShapeType::Linear>(); });
        check::scenario("Quadratic current conserves sum and grid-particle work",
                        [] { point_current_work<ShapeType::Quadratic>(); });
        check::scenario("Logical Linear gather agrees with legacy gather", legacy_linear_agreement);
    });
}
