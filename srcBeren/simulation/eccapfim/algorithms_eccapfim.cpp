#include "algorithms_eccapfim.h"

#include <omp.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "coupling/esirkepov.h"
#include "coupling/stencil.h"
#include "runtime/profiler.h"

namespace algorithmsECCAPFIM {
void copy_periodic_nodes(Field3d& field, const Domain& domain, const BoundaryConditionHandler& bc) {
    const Vector3I size = domain.size();
    const int nd = field.nd();
    const int ghost = GHOST_CELLS;
    int64_t copied = 0;
    for (int axis = 0; axis < 3; ++axis) {
        if (!bc.is_periodic(axis))
            continue;
        const int period = domain.num_cells(axis);
        const int aliases = size[axis] - period;
        copied += static_cast<int64_t>(aliases) * (size.prod() / size[axis]) * nd;
    }
    RECORD_TIMER_PARAMS(2 * copied * static_cast<int64_t>(sizeof(double)), timer::MeasureUnit::byte);
    if (copied == 0)
        return;

    // Copy from the unique N^3 physical nodes along each periodic axis; never
    // add already folded sources and skip interior nodes that own themselves.
    if (bc.is_periodic(0)) {
        const int nx = size.x();
        const int period = domain.num_cells(0);
        std::vector<int> aliases;
        aliases.reserve(nx - period);
        for (int i = 0; i < nx; ++i)
            if (i < ghost || i >= ghost + period)
                aliases.push_back(i);
        const int count = static_cast<int>(aliases.size());
#pragma omp parallel for collapse(2) schedule(static)
        for (int idx = 0; idx < count; ++idx) {
            for (int j = 0; j < size.y(); ++j) {
                const int i = aliases[idx];
                const int owner = domain.grid.periodic_node_owner(i, 0);
                for (int k = 0; k < size.z(); ++k)
                    for (int c = 0; c < nd; ++c) field(i, j, k, c) = field(owner, j, k, c);
            }
        }
    }
    if (bc.is_periodic(1)) {
        const int ny = size.y();
        const int period = domain.num_cells(1);
        std::vector<int> aliases;
        aliases.reserve(ny - period);
        for (int j = 0; j < ny; ++j)
            if (j < ghost || j >= ghost + period)
                aliases.push_back(j);
        const int count = static_cast<int>(aliases.size());
#pragma omp parallel for collapse(2) schedule(static)
        for (int i = 0; i < size.x(); ++i) {
            for (int idx = 0; idx < count; ++idx) {
                const int j = aliases[idx];
                const int owner = domain.grid.periodic_node_owner(j, 1);
                for (int k = 0; k < size.z(); ++k)
                    for (int c = 0; c < nd; ++c) field(i, j, k, c) = field(i, owner, k, c);
            }
        }
    }
    if (bc.is_periodic(2)) {
        const int nz = size.z();
        const int period = domain.num_cells(2);
        std::vector<int> aliases;
        aliases.reserve(nz - period);
        for (int k = 0; k < nz; ++k)
            if (k < ghost || k >= ghost + period)
                aliases.push_back(k);
        const int count = static_cast<int>(aliases.size());
#pragma omp parallel for collapse(2) schedule(static)
        for (int i = 0; i < size.x(); ++i) {
            for (int j = 0; j < size.y(); ++j) {
                for (int idx = 0; idx < count; ++idx) {
                    const int k = aliases[idx];
                    const int owner = domain.grid.periodic_node_owner(k, 2);
                    for (int c = 0; c < nd; ++c) field(i, j, k, c) = field(i, j, owner, c);
                }
            }
        }
    }
}

namespace {
// Anderson acceleration (history 2) of the fixed point v_h = G(v_h) of one
// Crank-Nicolson orbit, G(v_h) = R(B)(v^n + alpha E) with the fields gathered
// along x^n -> x^n + tau v_h. With omega_c tau >> 1 the E x B displacement
// responds to the field gradient with a factor ~ tau |grad E| / B, and plain
// Picard iteration can stall or cycle when the orbit end sits on a cell
// plane, where the orbit weights have a kink. The fixed point (the CN orbit)
// is unchanged; only the iterates are combined.
class OrbitAnderson {
   public:
    // Next iterate from the current one `x` and its image `g` = G(x).
    Vector3R next(const Vector3R& x, const Vector3R& g) {
        const Vector3R f = g - x;
        Vector3R result = g;
        if (count_ == 1) {
            const Vector3R dF = f - f_[0];
            const Vector3R dG = g - g_[0];
            const double denominator = dF.dot(dF);
            if (denominator > 1e-300)
                result = g - (dF.dot(f) / denominator) * dG;
        } else if (count_ == 2) {
            // gamma = argmin |f - dF gamma| over the two previous differences.
            const Vector3R dF0 = f - f_[0];
            const Vector3R dF1 = f - f_[1];
            const double a00 = dF0.dot(dF0);
            const double a01 = dF0.dot(dF1);
            const double a11 = dF1.dot(dF1);
            const double b0 = dF0.dot(f);
            const double b1 = dF1.dot(f);
            const double det = a00 * a11 - a01 * a01;
            if (det > 1e-12 * a00 * a11 && det > 1e-300) {
                const double gamma0 = (b0 * a11 - b1 * a01) / det;
                const double gamma1 = (b1 * a00 - b0 * a01) / det;
                result = g - gamma0 * (g - g_[0]) - gamma1 * (g - g_[1]);
            } else if (a00 > 1e-300) {
                result = g - (b0 / a00) * (g - g_[0]);
            }
        }

        if (!std::isfinite(result.x()) || !std::isfinite(result.y()) || !std::isfinite(result.z()))
            result = g;

        // Keep the newest pair first.
        f_[1] = f_[0];
        g_[1] = g_[0];
        f_[0] = f;
        g_[0] = g;
        count_ = std::min(count_ + 1, 2);
        return result;
    }

   private:
    Vector3R f_[2];
    Vector3R g_[2];
    int count_ = 0;
};

struct PrecomputedIndices {
    PrecomputedIndices(const Vector3I& first, const Domain& domain, const BoundaryConditionHandler& bc) {
        for (int d = 0; d < 3; ++d) {
            for (int n = 0; n < 3; ++n) {
                ixs[d][n] = node_owner(first[d] + n, d, domain, bc);
            }
        }
    }

    int operator()(int i, int j) const {
        return ixs[i][j];
    }

    int ixs[3][3];
};

// Longest orbit, in cells per axis, that orbit_cuts splits. Longer trial
// orbits come only from a diverging iteration and are rejected before.
constexpr double kMaxOrbitCells = 1e5;

bool orbit_within_limit(const Vector3R& start, const Vector3R& end, const Domain& domain) {
    for (int d = 0; d < 3; ++d)
        if (!(std::abs(end[d] - start[d]) < kMaxOrbitCells * domain.cell_size(d)))
            return false;
    return true;
}

// Parameters t in [0, 1] of the orbit start -> end (cell coordinates) where it
// crosses a half-integer plane, with 0 and 1, sorted. The buffer is kept per
// thread: a particle loop allocates nothing.
const std::vector<double>& orbit_cuts(const Vector3R& start, const Vector3R& end) {
    thread_local std::vector<double> cuts;
    cuts.assign({0.0, 1.0});
    for (int d = 0; d < 3; ++d) {
        const double lo = std::min(start[d], end[d]);
        const double hi = std::max(start[d], end[d]);
        assert(hi - lo < kMaxOrbitCells);
        const double inverse = 1.0 / (end[d] - start[d]);
        for (double plane = std::floor(lo - 0.5) + 1.5; plane < hi; plane += 1) {
            const double t = (plane - start[d]) * inverse;
            if (t > 0 && t < 1)
                cuts.push_back(t);
        }
    }
    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    return cuts;
}

Vector3I fill_orbit_weights(const Vector3R& start, const Vector3R& end, CurrentBuffer<3>& weights) {
    const Vector3R midpoint = 0.5 * (start + end);
    Vector3I center;
    for (int d = 0; d < 3; ++d) center[d] = static_cast<int>(std::floor(midpoint[d] + 0.5));

    const Vector3I origin = center - Vector3I::Constant(1);
    const Stencil3D<3> start_shape = make_stencil_at<Shape2, 3>(start, origin);
    const Stencil3D<3> end_shape = make_stencil_at<Shape2, 3>(end, origin);
    const Stencil3D<2> midpoint_shape = make_stencil_at<Shape, 2>(midpoint - Vector3R::Constant(0.5), origin);

    // Esirkepov transverse factors with a linear longitudinal factor at the midpoint: quadratic charge -> edge current.
    // Across an axis a the factor pair is (end_a, 2 * end_b + start_b) + (start_a, 2 * start_b + end_b) / 6.

    weights.zero();

    double buf0[3];
    double buf1[3];
    double buf2[3];
    double buf3[3];

    for (int i = 0; i < 3; ++i) {
        buf0[i] = 2.0 * end_shape(i, Axis::Z) + start_shape(i, Axis::Z);
        buf1[i] = 2.0 * start_shape(i, Axis::Z) + end_shape(i, Axis::Z);
        buf2[i] = 2.0 * end_shape(i, Axis::Y) + start_shape(i, Axis::Y);
        buf3[i] = 2.0 * start_shape(i, Axis::Y) + end_shape(i, Axis::Y);
    }

    double midpoint_shapes_scaled[2][3];

    for (int i = 0; i < 2; ++i) {
        midpoint_shapes_scaled[i][0] = midpoint_shape(i, Axis::X) * (1.0 / 6.0);
        midpoint_shapes_scaled[i][1] = midpoint_shape(i, Axis::Y) * (1.0 / 6.0);
        midpoint_shapes_scaled[i][2] = midpoint_shape(i, Axis::Z) * (1.0 / 6.0);
    }

    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            const double tmp1 = end_shape(i, Axis::Y) * buf0[j] + start_shape(i, Axis::Y) * buf1[j];
            const double tmp2 = end_shape(i, Axis::X) * buf0[j] + start_shape(i, Axis::X) * buf1[j];
            const double tmp3 = end_shape(i, Axis::X) * buf2[j] + start_shape(i, Axis::X) * buf3[j];
            for (int k = 0; k < 2; ++k) {
                // Esirkepov transverse factors with a linear longitudinal
                // factor at the midpoint: quadratic charge -> edge current.
                weights(k, i, j, 0) = midpoint_shapes_scaled[k][0] * tmp1;
                weights(i, k, j, 1) = midpoint_shapes_scaled[k][1] * tmp2;
                weights(i, j, k, 2) = midpoint_shapes_scaled[k][2] * tmp3;
            }
        }
    }

    return start_shape.origin;
}

Vector3R gather_magnetic(const Field3d& field, const Vector3R& cell_coord, const Domain& domain,
                         const BoundaryConditionHandler& bc) {
    Vector3R result{0, 0, 0};
    for (int c = 0; c < 3; ++c) {
        const Vector3R shift = magnetic_shift(c);
        const Vector3R shifted = cell_coord - shift;
        Vector3I center;

        for (int d = 0; d < 3; ++d) {
            center[d] = static_cast<int>(std::floor(shifted[d] + 0.5));
        }

        const Stencil3D<3> shape = make_stencil_at<Shape2, 3>(shifted, center - Vector3I::Constant(1));
        const PrecomputedIndices ixs(shape.origin, domain, bc);

        double sum = 0.0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                const double w_xy = shape(i, Axis::X) * shape(j, Axis::Y);
                for (int k = 0; k < 3; ++k) {
                    const double w_xyz = w_xy * shape(k, Axis::Z);
                    sum += w_xyz * field(ixs(0, i), ixs(1, j), ixs(2, k), c);
                }
            }
        }
        result[c] += sum;
    }
    return result;
}

nlohmann::json vector_json(const Vector3R& v) {
    return nlohmann::json::array({v.x(), v.y(), v.z()});
}

nlohmann::json particle_json(const Particle& p) {
    return nlohmann::json{{"position", vector_json(p.coord)}, {"velocity", vector_json(p.velocity)}};
}
}   // namespace

OrbitFields gather_orbit(const Field3d& electric, const Field3d& magnetic, const Vector3R& start, const Vector3R& end,
                         const Domain& domain, const BoundaryConditionHandler& bc) {
    OrbitFields result;
    const Vector3R a = domain.to_cell_coordinates(start);
    const Vector3R b = domain.to_cell_coordinates(end);
    const Vector3R length = b - a;
    const std::vector<double>& cuts = orbit_cuts(a, b);

    CurrentBuffer<3> weights;

    for (size_t s = 1; s < cuts.size(); ++s) {
        const Vector3R r0 = a + cuts[s - 1] * length;
        const Vector3R mid = a + 0.5 * (cuts[s] + cuts[s - 1]) * length;
        const Vector3R rn = a + cuts[s] * length;
        const Vector3I first = fill_orbit_weights(r0, rn, weights);
        const double fraction = cuts[s] - cuts[s - 1];

        const PrecomputedIndices ixs(first, domain, bc);

        double sums[3]{};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                for (int k = 0; k < 3; ++k) {
                    const double* e = &electric(ixs(0, i), ixs(1, j), ixs(2, k), 0);
                    if (i < 2)
                        sums[0] += weights(i, j, k, 0) * e[0];
                    if (j < 2)
                        sums[1] += weights(i, j, k, 1) * e[1];
                    if (k < 2)
                        sums[2] += weights(i, j, k, 2) * e[2];
                }
            }
        }

        for (int i = 0; i < 3; ++i) {
            result.electric[i] += fraction * sums[i];
        }

        result.magnetic += fraction * gather_magnetic(magnetic, mid, domain, bc);
    }
    return result;
}

void deposit_orbit(Field3d& current, const Vector3R& start, const Vector3R& end, const Vector3R& velocity,
                   double charge_weight, const Domain& domain, const BoundaryConditionHandler& bc) {
    const Vector3R a = domain.to_cell_coordinates(start);
    const Vector3R b = domain.to_cell_coordinates(end);
    const Vector3R length = b - a;
    const std::vector<double>& cuts = orbit_cuts(a, b);
    CurrentBuffer<3> weights;

    for (size_t s = 1; s < cuts.size(); ++s) {
        const Vector3R r0 = a + cuts[s - 1] * length;
        const Vector3R rn = a + cuts[s] * length;
        const Vector3I first = fill_orbit_weights(r0, rn, weights);
        const Vector3R value = (charge_weight * (cuts[s] - cuts[s - 1])) * velocity;

        const PrecomputedIndices ixs(first, domain, bc);

        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                for (int k = 0; k < 3; ++k) {
                    for (int c = 0; c < 3; ++c) {
                        current(ixs(0, i), ixs(1, j), ixs(2, k), c) += value[c] * weights(i, j, k, c);
                    }
                }
            }
        }
    }
}

void deposit_charge(Field3d& density, const Vector3R& position, double charge_weight, const Domain& domain,
                    const BoundaryConditionHandler& bc) {
    const Vector3R r = domain.to_cell_coordinates(wrap_position(position, domain, bc));
    Vector3I center;
    for (int d = 0; d < 3; ++d) center[d] = static_cast<int>(std::floor(r[d] + 0.5));
    const Stencil3D<3> shape = make_stencil_at<Shape2, 3>(r, center - Vector3I::Constant(1));

    const PrecomputedIndices ixs(shape.origin, domain, bc);

    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) {
                const double value = charge_weight * shape(i, Axis::X) * shape(j, Axis::Y) * shape(k, Axis::Z);
#pragma omp atomic update
                density(ixs(0, i), ixs(1, j), ixs(2, k), 0) += value;
            }
}

double remove_absorbed_charge(Field3d& electric, const Field3d& free_mask, const IndexRange& range, const Vector3R& hit,
                              Face face, double charge_weight, const Domain& domain,
                              const BoundaryConditionHandler& bc) {
    Vector3R end = hit;
    if (face == Face::CYLINDER)
        end = cylinder_absorbed_path_end(domain, hit, shape_support_radius<Shape2>());
    else
        extend_absorbed_path_end(face, domain, end);
    // A cylinder that touches the box leaves no outside nodes beyond the box:
    // half a cell past a box face already takes the shape off the solved nodes.
    for (int d = 0; d < 3; ++d) {
        const double half_cell = 0.5 * domain.cell_size(d);
        end[d] = std::clamp(end[d], domain.geom.box_min[d] - half_cell, domain.geom.box_max[d] + half_cell);
    }

    const Vector3R tail = end - hit;
    if (tail.length() == 0)
        return 0;

    // dt J of the tail with the orbit weights of deposit_orbit. Past the wall a
    // piece stencil can reach one node beyond the stored ones; the shape weight
    // there is zero (and the field is not solved there), so it is skipped.
    const Vector3R a = domain.to_cell_coordinates(hit);
    const Vector3R b = domain.to_cell_coordinates(end);
    const Vector3R length = b - a;
    const std::vector<double>& cuts = orbit_cuts(a, b);
    CurrentBuffer<3> weights;
    double removed = 0;
    for (size_t s = 1; s < cuts.size(); ++s) {
        const Vector3I first = fill_orbit_weights(a + cuts[s - 1] * length, a + cuts[s] * length, weights);
        const Vector3R displacement = (charge_weight * (cuts[s] - cuts[s - 1])) * tail;
        int index[3][3];
        bool stored[3][3];
        bool counted[3][3];
        for (int d = 0; d < 3; ++d)
            for (int n = 0; n < 3; ++n) {
                const int node = first[d] + n;
                const bool periodic = bc.is_periodic(d);
                index[d][n] = periodic ? periodic_node(node, d, domain) : node + GHOST_CELLS;
                stored[d][n] = periodic || (index[d][n] >= 0 && index[d][n] < domain.size()[d]);
                counted[d][n] = index[d][n] >= range.start[d] && index[d][n] < range.end[d];
            }

        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    for (int c = 0; c < 3; ++c) {
                        const double weight = weights(i, j, k, c);
                        if (weight == 0 || !stored[0][i] || !stored[1][j] || !stored[2][k]) {
                            assert(weight == 0 || std::abs(weight) < 1e-12);
                            continue;
                        }
                        const int x = index[0][i];
                        const int y = index[1][j];
                        const int z = index[2][k];
                        if (free_mask(x, y, z, c) == 0)
                            continue;
                        const double before = electric(x, y, z, c);
                        electric(x, y, z, c) -= displacement[c] * weight;
                        if (counted[0][i] && counted[1][j] && counted[2][k])
                            removed += 0.5 * (before * before - electric(x, y, z, c) * electric(x, y, z, c));
                    }
    }
    return removed;
}

Particle advance_particle(const Particle& initial, const Field3d& electric, const Field3d& magnetic, Field3d& current,
                          double charge_mass, double charge_weight, double dt, const Domain& domain, double tolerance,
                          int max_iterations, const BoundaryConditionHandler& bc, const PathPolicy& policy,
                          OrbitBoundaryEvents* events, const Particle* guess) {
    assert(dt > 0 && std::isfinite(dt) && tolerance > 0 && std::isfinite(tolerance) && max_iterations >= 1);
    for (int d = 0; d < 3; ++d)
        if (!std::isfinite(initial.coord[d]) || !std::isfinite(initial.velocity[d]))
            throw std::runtime_error("ECCAPFIM: nonfinite initial particle");

    OrbitBoundaryEvents local_events;
    if (!events)
        events = &local_events;
    const int sticky_level = events->level;
    *events = {};
    events->level = sticky_level;
    const double max_substep = std::ldexp(dt, -sticky_level);
    Particle start = initial;
    Particle end = initial;
    double remaining = dt;
    int substeps = 0;

    struct Retry {
        double tau;
        double position_error;
        double wall_fraction;
        int iterations;
        bool position_converged;
    };

    std::array<Retry, 60> retries;
    int retry_count = 0;
    OrbitFields last_fields;

    const auto fail = [&](const std::string& reason, double tau) -> void {
        nlohmann::json history = nlohmann::json::array();
        for (int i = 0; i < retry_count; ++i) {
            const Retry& r = retries[i];
            history.push_back({{"tau", r.tau},
                               {"position_error", r.position_error},
                               {"wall_fraction", r.wall_fraction},
                               {"iterations", r.iterations},
                               {"position_converged", r.position_converged}});
        }

        throw ParticleSolveFailure({{"reason", reason},
                                    {"initial", particle_json(initial)},
                                    {"substep_start", particle_json(start)},
                                    {"trial_end", particle_json(end)},
                                    {"dt", dt},
                                    {"remaining", remaining},
                                    {"tau", tau},
                                    {"substeps", substeps},
                                    {"tolerance", tolerance},
                                    {"max_iterations", max_iterations},
                                    {"charge_mass", charge_mass},
                                    {"charge_weight", charge_weight},
                                    {"last_gather_E", vector_json(last_fields.electric)},
                                    {"last_gather_B", vector_json(last_fields.magnetic)},
                                    {"retries", history}});
    };
    while (remaining > 0) {
        if (++substeps > 10000)
            fail("substep_limit", remaining);
        retry_count = 0;
        double tau = std::min(remaining, max_substep);
        // Bracket the first wall hit between an interior endpoint (tau=0 at
        // first) and an exterior endpoint. Chord rescaling alone can stall
        // when the normal velocity approaches zero near a turning point.
        double wall_time_low = 0.0;
        double wall_time_high = 0.0;
        double lorentz_tau = tau;
        bool substep_halved = false;
        bool converged = false;
        BoundaryCrossing hit;
        // A particle exactly on the wall and moving out interacts at tau=0.
        Vector3R clipped;
        hit = shape_particle_path(start.coord, start.coord + tau * start.velocity, domain, policy, clipped);
        if (!(hit.clipped && hit.t_hit == 0)) {
            hit = {};
            for (int retry = 0; retry < 60 && !converged; ++retry) {
                Retry& trace = retries[retry];
                trace = {tau, -1, -1, 0, false};
                retry_count = retry + 1;
                end = start;
                end.coord += tau * start.velocity;
                if (guess && substeps == 1 && retry == 0 && tau == dt) {
                    // The guess was wrapped through periodic faces: restore the orbit image.
                    Vector3R displacement = guess->coord - start.coord;
                    for (int d = 0; d < 3; ++d)
                        if (bc.is_periodic(d)) {
                            const double length = domain.num_cells(d) * domain.cell_size(d);
                            displacement[d] -= length * std::round(displacement[d] / length);
                        }
                    if (std::isfinite(displacement.length()) && std::isfinite(guess->velocity.length())) {
                        end.coord = start.coord + displacement;
                        end.velocity = guess->velocity;
                    }
                }

                OrbitAnderson acceleration;
                for (int it = 0; it < max_iterations; ++it) {
                    // Trial orbits can cross a wall. Gather only up to that wall;
                    // shorten tau below and solve the Lorentz equation again.
                    shape_particle_path(start.coord, end.coord, domain, policy, clipped);
                    // A non-finite or runaway trial is not gathered: the solve
                    // fails and the substep is halved.
                    if (!orbit_within_limit(start.coord, clipped, domain))
                        break;
                    const OrbitFields fields = gather_orbit(electric, magnetic, start.coord, clipped, domain, bc);
                    last_fields = fields;
                    trace.iterations = it + 1;
                    // CN image v_h = G(trial orbit).
                    const Vector3R b = (0.5 * tau * charge_mass) * fields.magnetic;
                    const Vector3R w = start.velocity + (0.5 * tau * charge_mass) * fields.electric;
                    const Vector3R vh = (w + w.cross(b) + b * w.dot(b)) / (1 + b.dot(b));
                    const Vector3R next_position = start.coord + tau * vh;
                    const Vector3R next_velocity = 2.0 * vh - start.velocity;
                    const double error =
                        (next_position - end.coord).length() + tau * (next_velocity - end.velocity).length();
                    trace.position_error = error;
                    if (!std::isfinite(error))
                        fail("nonfinite_iterate", tau);
                    if (error <= tolerance * (1 + tau * vh.length())) {
                        end.coord = next_position;
                        end.velocity = next_velocity;
                        converged = true;
                        break;
                    }

                    const Vector3R trial = (end.coord - start.coord) / tau;
                    const Vector3R accelerated = acceleration.next(trial, vh);
                    end.coord = start.coord + tau * accelerated;
                    end.velocity = 2.0 * accelerated - start.velocity;
                }

                const BoundaryCrossing crossing = shape_particle_path(start.coord, end.coord, domain, policy, clipped);
                trace.position_converged = converged;
                trace.wall_fraction = crossing.clipped ? crossing.t_hit : -1;
                if (converged && crossing.clipped) {
                    if ((end.coord - clipped).length() <= tolerance * (1 + end.coord.length())) {
                        end.coord = clipped;
                        hit = crossing;
                    } else {
                        const bool first_wall_trial = wall_time_high == 0;
                        wall_time_high = tau;
                        // The chord estimate is exact for free flight. After
                        // that first estimate, bisection contracts the bracket
                        // even for a strongly decelerating impact.
                        tau = first_wall_trial ? tau * crossing.t_hit
                                               : wall_time_low + 0.5 * (wall_time_high - wall_time_low);
                        converged = false;
                        continue;
                    }
                }

                if (converged && !hit.clipped) {
                    // Roundoff may leave a wall-limited orbit just inside the
                    // box. Snap only an outward endpoint within orbit tolerance.
                    const Face low[] = {Face::XMIN, Face::YMIN, Face::ZMIN};
                    const Face high[] = {Face::XMAX, Face::YMAX, Face::ZMAX};
                    const Vector3R vh = 0.5 * (start.velocity + end.velocity);
                    for (int d = 0; d < 3; ++d) {
                        const Face face = vh[d] < 0 ? low[d] : high[d];
                        const double wall = vh[d] < 0 ? domain.geom.box_min[d] : domain.geom.box_max[d];
                        if (vh[d] != 0 && policy.clips(face) &&
                            std::abs(end.coord[d] - wall) <= tolerance * (1 + end.coord.length())) {
                            snap_path_end_to_plane(face, domain, end.coord);
                            hit = {true, face, 1.0, end.coord};
                            break;
                        }
                    }
                }

                if (converged && !hit.clipped && wall_time_high > 0) {
                    const double position_tolerance = tolerance * (1 + end.coord.length());
                    const double bracket = (wall_time_high - tau) * (0.5 * (start.velocity + end.velocity)).length();
                    if (bracket > position_tolerance) {
                        wall_time_low = tau;
                        tau = wall_time_low + 0.5 * (wall_time_high - wall_time_low);
                        converged = false;
                        continue;
                    }

                    // The bracket is within the orbit tolerance, yet the interior
                    // end is not on the wall: the implicit orbit jumps across it
                    // (a grazing orbit at the curved wall, or a gyrating orbit at
                    // a plate whose longer trials leave through the face near the
                    // start). An end within the tolerance of the cylinder is put
                    // on it radially, as the flat faces snap; any other interior
                    // orbit is kept as a substep and the next one starts from it.
                    if (domain.geom.use_cylinder && policy.clips(Face::CYLINDER)) {
                        const Vector3R& center = domain.geom.cyl_center;
                        const double dx = end.coord.x() - center.x();
                        const double dy = end.coord.y() - center.y();
                        const double radius = std::hypot(dx, dy);
                        if (radius > 0 && domain.geom.cyl_radius - radius <= position_tolerance) {
                            end.coord.x() = center.x() + dx * (domain.geom.cyl_radius / radius);
                            end.coord.y() = center.y() + dy * (domain.geom.cyl_radius / radius);
                            hit = {true, Face::CYLINDER, 1.0, end.coord};
                        }
                    }
                }

                if (converged)
                    break;

                hit = {};
                const bool wall_shortened = wall_time_high > 0.0;
                // A failed Lorentz solve changes the trial substep itself;
                // previous wall-time bounds no longer define this search.
                wall_time_low = 0.0;
                wall_time_high = 0.0;
                tau *= 0.5;
                lorentz_tau = wall_shortened ? 0.5 * lorentz_tau : tau;
                ++events->halvings;
                substep_halved = true;
            }

            if (!converged)
                fail("retry_limit", tau);
            // Only actual Lorentz-solve halvings on this substep raise the
            // sticky level; wall shortening and earlier substeps do not.
            if (substep_halved)
                events->level =
                    std::max(events->level, static_cast<int>(std::ceil(std::log2(dt / lorentz_tau) - 1e-12)));
            events->iterations += retries[retry_count - 1].iterations;
            if (!(tau > 0))
                fail("nonpositive_substep", tau);
            if (remaining - tau == remaining)
                fail("time_stagnation", tau);
            const Vector3R vh = 0.5 * (start.velocity + end.velocity);
            if (charge_weight != 0)
                deposit_orbit(current, start.coord, end.coord, vh, charge_weight * (tau / dt), domain, bc);
            remaining = tau >= remaining ? 0 : remaining - tau;
            start = end;
        }

        if (hit.clipped) {
            start.coord = wrap_position(hit.point, domain, bc);
            const ParticleFateResult fate = policy.classify ? policy.classify(start, hit.face)
                                                            : ParticleFateResult{ParticleFate::Removed, hit.face};
            if (fate.fate == ParticleFate::Removed) {
                events->removed = hit.face;
                return start;
            }

            if (fate.fate != ParticleFate::Reflected)
                throw std::runtime_error("ECCAPFIM: wall crossing has no particle fate");
            // Specular reflection does no work. Continue the remaining physical
            // time with a new implicit orbit and the same full-dt current scale.
            const int axis = (hit.face == Face::XMIN || hit.face == Face::XMAX)   ? 0
                             : (hit.face == Face::YMIN || hit.face == Face::YMAX) ? 1
                                                                                  : 2;
            start.velocity[axis] = -start.velocity[axis];
            ++events->reflected(hit.face);
        }

        start.coord = wrap_position(start.coord, domain, bc);
    }

    events->substeps = substeps;
    // The box of the particles is [box_min, box_max) on every axis, as
    // Geometry::contains has it: x = box_max is cell n, outside the grid,
    // while x = box_min is cell 0. A reflected orbit can end exactly on the
    // high wall; it is moved one ulp inward into cell n - 1.
    for (int d = 0; d < 3; ++d)
        if (!bc.is_periodic(d) && start.coord[d] == domain.geom.box_max[d])
            start.coord[d] = std::nextafter(start.coord[d], domain.geom.box_min[d]);
    return start;
}
}   // namespace algorithmsECCAPFIM
