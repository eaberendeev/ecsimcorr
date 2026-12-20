#include <Eigen/SparseLU>
#include <random>

#include "config/boundary_config.h"
#include "coupling/shape.h"
#include "simulation/eccapfim/algorithms_eccapfim.h"
#include "simulation/eccapfim/eccapfim_solvers.h"
#include "simulation/eccapfim/mass_system.h"
#include "simulation/simulation.h"
#include "test_support.h"

namespace {
constexpr int Z = static_cast<int>(Axis::Z);

BoundaryConditionHandler make_periodic_bc(const Domain& domain) {
    const nlohmann::json config = {
        {"Boundary_conditions",
         nlohmann::json::parse(
             R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])")}};
    return boundary_conditions_from_config(config, domain);
}

// Independent endpoint charge for the continuity check, evaluated directly
// from the quadratic shape at the 27 nodes surrounding the nearest node.
void deposit_charge(Field3d& density, const Vector3R& position, double charge, const Domain& domain,
                    const BoundaryConditionHandler& bc) {
    const Vector3R r = domain.to_cell_coordinates(bc.wrap_periodic(position, domain));
    const Vector3I center = checked_floor_index(r + Vector3R::Constant(0.5));
    for (int i = center.x() - 1; i <= center.x() + 1; ++i) {
        for (int j = center.y() - 1; j <= center.y() + 1; ++j) {
            for (int k = center.z() - 1; k <= center.z() + 1; ++k) {
                const int x = algorithmsECCAPFIM::node_owner(i, 0, domain, bc);
                const int y = algorithmsECCAPFIM::node_owner(j, 1, domain, bc);
                const int z = algorithmsECCAPFIM::node_owner(k, 2, domain, bc);
                density(x, y, z, 0) += charge * Shape2(r.x() - i) * Shape2(r.y() - j) * Shape2(r.z() - k);
            }
        }
    }
}

double physical_sum(const Field3d& field, const Domain& domain) {
    const int g = GHOST_CELLS;
    const Vector3I n = domain.num_cells();
    double result = 0;
    for (int i = g; i < g + n.x(); ++i) {
        for (int j = g; j < g + n.y(); ++j) {
            for (int k = g; k < g + n.z(); ++k) {
                for (int c = 0; c < field.nd(); ++c) {
                    result += field(i, j, k, c);
                }
            }
        }
    }
    return result;
}

void continuity(const Field3d& before, const Field3d& after, const Field3d& current, double dt, const Domain& domain,
                double tolerance) {
    const int g = GHOST_CELLS;
    const Vector3I n = domain.num_cells();
    for (int i = 0; i < n.x(); ++i) {
        for (int j = 0; j < n.y(); ++j) {
            for (int k = 0; k < n.z(); ++k) {
                const Vector3I node(i + g, j + g, k + g);
                double divergence = 0;
                for (int d = 0; d < 3; ++d) {
                    Vector3I prev = node;
                    prev[d] = algorithmsECCAPFIM::periodic_node(node[d] - g - 1, d, domain);
                    divergence +=
                        (current(node.x(), node.y(), node.z(), d) - current(prev.x(), prev.y(), prev.z(), d)) /
                        domain.cell_size(d);
                }

                check::near(
                    after(node.x(), node.y(), node.z(), 0) - before(node.x(), node.y(), node.z(), 0) + dt * divergence,
                    0, tolerance, "pointwise quadratic charge continuity");
            }
        }
    }
}

void orbit_invariants() {
    for (const int ghost : {GHOST_CELLS}) {
        Domain domain;
        domain.init({5, 6, 7}, {0.7, 1.1, 0.4});
        const BoundaryConditionHandler bc = make_periodic_bc(domain);
        Field3d electric(domain.size(), 3);
        Field3d magnetic(domain.size(), 3);
        magnetic.setZero();
        for (int p = 0; p < electric.capacity(); ++p) {
            electric[p] = std::sin(0.13 * p);
        }
        algorithmsECCAPFIM::copy_periodic_nodes(electric, domain, bc);
        // Zero orbit, negative coordinates, exact half-grid planes, reverse paths,
        // corner crossing and several whole periods. Different x/y/z strides matter.
        const std::vector<std::pair<Vector3R, Vector3R>> paths = {
            {{0.2, 0.3, 0.4}, {0.2, 0.3, 0.4}},       {{-0.35, 0.55, 0.2}, {0.35, -0.55, -0.2}},
            {{3.49, 6.59, 2.79}, {3.71, 6.72, 2.93}}, {{0.8, 1.2, 0.7}, {8.4, -7.5, 5.7}},
            {{8.4, -7.5, 5.7}, {0.8, 1.2, 0.7}},      {{0.7, 1.1, 0.4}, {0.7, 1.1, 1.0}}};
        for (const std::pair<Vector3R, Vector3R>& path : paths) {
            const Vector3R& start = path.first;
            const Vector3R& end = path.second;
            const double dt = 0.43;
            const double charge = -0.7;
            Field3d before(domain.size(), 1);
            Field3d after(domain.size(), 1);
            Field3d current(domain.size(), 3);
            before.setZero();
            after.setZero();
            current.setZero();
            deposit_charge(before, start, charge, domain, bc);
            deposit_charge(after, end, charge, domain, bc);
            const Vector3R velocity = (end - start) / dt;
            algorithmsECCAPFIM::deposit_orbit(current, start, end, velocity, charge, domain, bc);
            continuity(before, after, current, dt, domain, 2e-14);
            check::near(physical_sum(before, domain), charge, 2e-15, "charge normalization");
            const algorithmsECCAPFIM::OrbitFields gather =
                algorithmsECCAPFIM::gather_orbit(electric, magnetic, start, end, domain, bc);
            // Explicit physical range avoids counting the duplicated periodic nodes.
            IndexRange range;
            range.start = Vector3I::Constant(ghost);
            range.end = domain.num_cells() + Vector3I::Constant(ghost);
            check::near(dot_product_sum(electric, current, range), charge * velocity.dot(gather.electric), 3e-14,
                        "electric gather/current scatter work identity");
        }

        electric.data().setConstant(0.3);
        magnetic.data().setConstant(-0.2);
        const algorithmsECCAPFIM::OrbitFields gathered =
            algorithmsECCAPFIM::gather_orbit(electric, magnetic, {-0.5, 0.3, 2.7}, {4.5, 7.0, -0.3}, domain, bc);
        check::vector(gathered.electric, Vector3R::Constant(0.3), 2e-15, "constant electric field partition of unity");
        check::vector(gathered.magnetic, Vector3R::Constant(-0.2), 2e-15,
                      "quadratic magnetic gather partition of unity");

        // Uniform B gives the analytic Crank-Nicolson Cayley rotation, |v| conserved.
        electric.setZero();
        magnetic.setZero();
        const int g = GHOST_CELLS;
        for (int i = 0; i < domain.size().x(); ++i) {
            for (int j = 0; j < domain.size().y(); ++j) {
                for (int k = 0; k < domain.size().z(); ++k) {
                    magnetic(i, j, k, 2) = 1.7;
                }
            }
        }
        Field3d current(domain.size(), 3);
        current.setZero();
        const Particle initial({3.49, 6.59, 2.79}, {0.4, -0.2, 0.1});
        const double dt = 2.3;
        const double qm = -0.8;
        const Particle end = algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, current, qm, -0.7, dt,
                                                                  domain, 1e-13, 100, bc);
        const Vector3R b(0, 0, 0.5 * dt * qm * 1.7);
        const Vector3R vh =
            (initial.velocity + initial.velocity.cross(b) + b * initial.velocity.dot(b)) / (1 + b.dot(b));
        check::vector(end.velocity, 2.0 * vh - initial.velocity, 2e-13, "analytic CN gyro rotation");
        check::near(end.velocity.dot(end.velocity), initial.velocity.dot(initial.velocity), 2e-14,
                    "magnetic work is zero");
        check::vector(end.coord, bc.wrap_periodic(initial.coord + dt * vh, domain), 2e-13, "CN midpoint drift");
        check::require(algorithmsECCAPFIM::periodic_node(-1, 0, domain) == g + 4, "negative physical index mapping");

        // A spatially varying force with only four fixed-point iterations forces
        // time subdivision. Its J must still use the full dt normalization.
        for (int p = 0; p < electric.capacity(); ++p) {
            electric[p] = 0.2 * std::sin(0.13 * p);
        }
        algorithmsECCAPFIM::copy_periodic_nodes(electric, domain, bc);
        magnetic.setZero();
        current.setZero();
        const Particle subcycled = algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, current, qm, -0.7,
                                                                        dt, domain, 1e-10, 4, bc);
        Field3d before(domain.size(), 1);
        Field3d after(domain.size(), 1);
        before.setZero();
        after.setZero();
        deposit_charge(before, initial.coord, -0.7, domain, bc);
        deposit_charge(after, subcycled.coord, -0.7, domain, bc);
        continuity(before, after, current, dt, domain, 3e-13);
        IndexRange range;
        range.start = Vector3I::Constant(ghost);
        range.end = domain.num_cells() + Vector3I::Constant(ghost);
        const double kinetic_change =
            0.5 * (-0.7 / qm) * (subcycled.velocity.squaredNorm() - initial.velocity.squaredNorm());
        check::near(kinetic_change, dt * dot_product_sum(electric, current, range), 2e-10,
                    "substep particle energy equals full-step current work");
    }
}

// The kernels need only a domain, boundary conditions and species: any scheme provides them.
nlohmann::json settings() {
    return {{"Scheme", "ecsim"},
            {"Dt", 0.35},
            {"NumCellsX", 4},
            {"NumCellsY", 5},
            {"NumCellsZ", 3},
            {"Dx", 0.7},
            {"Dy", 1.1},
            {"Dz", 0.9},
            {"StartFromTime", 0},
            {"n0", 1e10},
            {"k_particles_reservation", 0},
            {"Collisions", nlohmann::json::array()},
            {"diagnostics", {{"outputs", nlohmann::json::array()}}},
            {"Boundary_conditions",
             nlohmann::json::parse(
                 R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])")}};
}

std::unique_ptr<Simulation> simulation(nlohmann::json config) {
    const nlohmann::json cfg =
        nlohmann::json{{"particles", nlohmann::json::array({check::species("Electrons", -1, 1, 1, 1)})}};
    char name[] = "eccapfim_kernels";
    char* argv[] = {name};
    std::unique_ptr<Simulation> result = build_simulation(config, cfg, 1, argv);
    result->init();
    return result;
}

nlohmann::json wall_settings(bool reflecting = false) {
    nlohmann::json config = settings();
    config["Boundary_conditions"] = nlohmann::json::parse(
        R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},
             {"open":[{"face":"ZMIN"},{"face":"ZMAX"}]}])");
    if (reflecting) {
        config["Boundary_conditions"][2] = {
            {"electron_reflection",
             nlohmann::json::array({{{"face", "ZMIN"}, {"radius", 100}, {"energy_threshold", 1e6}},
                                    {{"face", "ZMAX"}, {"radius", 100}, {"energy_threshold", 1e6}}})}};
    }
    return config;
}

void wall_orbits() {
    for (bool reflecting : {false, true}) {
        std::unique_ptr<Simulation> sim = simulation(wall_settings(reflecting));
        ParticlesArray& sp = *sim->species.at("Electrons");
        const Domain& domain = sim->domain;
        const PathPolicy policy = sim->bc_handler.path_policy(sp, domain);
        Field3d electric(domain.size(), 3);
        Field3d magnetic(domain.size(), 3);
        Field3d current(domain.size(), 3);
        electric.setZero();
        magnetic.setZero();
        const double length = domain.geom.box_max.z();
        const double dt = 0.8;
        for (bool high : {false, true}) {
            current.setZero();
            const double sign = high ? 1 : -1;
            const Particle initial({2.79, 5.49, high ? length - 0.1 : 0.1}, {0.3, 0.2, sign * 0.5});
            algorithmsECCAPFIM::OrbitBoundaryEvents event;
            const Particle end =
                algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, current, -1, -0.7, dt, domain, 1e-13,
                                                     100, sim->bc_handler, policy, &event);
            const Face face = high ? Face::ZMAX : Face::ZMIN;
            check::near(end.velocity.squaredNorm(), initial.velocity.squaredNorm(), 1e-14, "wall does no kinetic work");
            if (reflecting) {
                check::require(event.removed == Face::UNAVAILABLE, "reflected electron removed");
                check::require(event.reflected(face) == 1, "wall reflection count");
                check::near(end.coord.z(), high ? length - 0.3 : 0.3, 1e-13, "remaining-time reflected drift");
                check::near(end.velocity.z(), -initial.velocity.z(), 1e-14, "specular reflected velocity");
            } else {
                check::require(event.removed == face, "absorbed particle fate");
                check::near(end.coord.z(), high ? length : 0, 1e-14, "absorption at exact wall");
                check::near(end.coord.x(), std::fmod(initial.coord.x() + 0.2 * initial.velocity.x(), 2.8), 1e-13,
                            "absorbed orbit ends at hit time, including periodic x seam");
            }
            // The z-integrated current equals q times the actual net displacement / full dt.
            const IndexRange range = sim->bc_handler.active_range(domain.grid);
            double jz = 0;
            for (int i = range.start.x(); i < range.end.x(); ++i) {
                for (int j = range.start.y(); j < range.end.y(); ++j) {
                    for (int k = range.start.z(); k < range.end.z(); ++k) {
                        jz += current(i, j, k, Z);
                    }
                }
            }
            check::near(dt * jz, -0.7 * (end.coord.z() - initial.coord.z()), 1e-13,
                        "wall orbit uses full-step current normalization");
        }

        if (reflecting) {
            current.setZero();
            const Particle initial({1.4, 2.75, 0.2}, {0, 0, 1});
            algorithmsECCAPFIM::OrbitBoundaryEvents event;
            const Particle end =
                algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, current, -1, -0.7, 3 * length, domain,
                                                     1e-13, 100, sim->bc_handler, policy, &event);
            check::near(end.coord.z(), length - 0.2, 2e-12, "multiple wall hits in one step");
            check::require(event.reflected(Face::ZMIN) == 1 && event.reflected(Face::ZMAX) == 2,
                           "multiple reflection counts");
        }

        sim->finalize();
    }
}

void accelerated_wall_orbits() {
    for (bool reflecting : {false, true}) {
        std::unique_ptr<Simulation> sim = simulation(wall_settings(reflecting));
        const Domain& domain = sim->domain;
        const PathPolicy policy = sim->bc_handler.path_policy(*sim->species.at("Electrons"), domain);
        Field3d electric(domain.size(), 3);
        Field3d magnetic(domain.size(), 3);
        Field3d current(domain.size(), 3);
        magnetic.setZero();
        for (double speed : {0.0, 0.2}) {
            for (bool high : {false, true}) {
                electric.setZero();
                current.setZero();
                const double sign = high ? 1 : -1;
                const double acceleration = 0.7;
                const double distance = 0.1;
                const double dt = 0.8;
                for (int i = 0; i < domain.size().x(); ++i) {
                    for (int j = 0; j < domain.size().y(); ++j) {
                        for (int k = 0; k < domain.size().z(); ++k) {
                            electric(i, j, k, Z) = -sign * acceleration;
                        }
                    }
                }
                const double wall = high ? domain.geom.box_max.z() : 0;
                const Particle initial({1.4, 2.75, wall - sign * distance}, {0, 0, sign * speed});
                const double hit_time = (std::sqrt(speed * speed + 2 * acceleration * distance) - speed) / acceleration;
                const double hit_speed = speed + acceleration * hit_time;
                algorithmsECCAPFIM::OrbitBoundaryEvents event;
                const Particle end =
                    algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, current, -1, -0.7, dt, domain,
                                                         1e-12, 100, sim->bc_handler, policy, &event);
                const double rest = dt - hit_time;
                check::near(end.coord.z(),
                            reflecting ? wall + sign * (-hit_speed * rest + 0.5 * acceleration * rest * rest) : wall,
                            2e-11, "accelerated orbit uses physical wall time");
                check::near(end.velocity.z(), sign * (reflecting ? -hit_speed + acceleration * rest : hit_speed), 2e-11,
                            "velocity at absorption or after reflected remaining time");
                const IndexRange range = sim->bc_handler.active_range(domain.grid);
                check::near(0.5 * 0.7 * (end.velocity.squaredNorm() - initial.velocity.squaredNorm()),
                            dt * dot_product_sum(electric, current, range), 2e-11,
                            "wall orbit kinetic change equals electric current work");
            }
        }

        sim->finalize();
    }
}

void decelerating_wall_orbits() {
    // A weak impact close to a turning point is ill-conditioned for the
    // chord-based iteration tau <- tau * distance / displacement.
    // Uniform opposing E gives an independent analytic time and impact speed.
    const double speed = 1;
    const double acceleration = 1;
    const double distance = 0.49995;
    const double dt = 1;
    const double hit_speed = std::sqrt(speed * speed - 2 * acceleration * distance);
    const double hit_time = 2 * distance / (speed + hit_speed);
    for (bool reflecting : {false, true}) {
        std::unique_ptr<Simulation> sim = simulation(wall_settings(reflecting));
        const Domain& domain = sim->domain;
        const PathPolicy policy = sim->bc_handler.path_policy(*sim->species.at("Electrons"), domain);
        Field3d electric(domain.size(), 3);
        Field3d magnetic(domain.size(), 3);
        Field3d current(domain.size(), 3);
        magnetic.setZero();
        for (bool high : {false, true}) {
            electric.setZero();
            current.setZero();
            const double sign = high ? 1 : -1;
            const double wall = high ? domain.geom.box_max.z() : domain.geom.box_min.z();
            for (int i = 0; i < domain.size().x(); ++i) {
                for (int j = 0; j < domain.size().y(); ++j) {
                    for (int k = 0; k < domain.size().z(); ++k) {
                        electric(i, j, k, Z) = sign * acceleration;
                    }
                }
            }
            const Particle initial({1.4, 2.75, wall - sign * distance}, {0.03, -0.01, sign * speed});
            algorithmsECCAPFIM::OrbitBoundaryEvents event;
            const Particle end =
                algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, current, -1, -0.7, dt, domain, 1e-14,
                                                     100, sim->bc_handler, policy, &event);
            const double rest = dt - hit_time;
            const double final_speed = reflecting ? -hit_speed - acceleration * rest : hit_speed;
            const double final_position =
                reflecting ? wall - sign * (hit_speed * rest + 0.5 * acceleration * rest * rest) : wall;
            const Face face = high ? Face::ZMAX : Face::ZMIN;
            check::near(end.coord.z(), final_position, 1e-12, "decelerating wall endpoint");
            check::near(end.velocity.z(), sign * final_speed, 2e-11, "decelerating wall impact speed");
            check::near(end.coord.x(), initial.coord.x() + initial.velocity.x() * (reflecting ? dt : hit_time), 1e-12,
                        "decelerating wall impact time from transverse drift");
            check::require(event.removed == (reflecting ? Face::UNAVAILABLE : face), "decelerating wall fate");
            check::require(event.reflected(face) == (reflecting ? 1 : 0), "decelerating wall reflection count");
            const IndexRange range = sim->bc_handler.active_range(domain.grid);
            check::near(0.5 * 0.7 * (end.velocity.squaredNorm() - initial.velocity.squaredNorm()),
                        dt * dot_product_sum(electric, current, range), 2e-13,
                        "decelerating wall kinetic change equals deposited electric work");
            // Keep the endpoint charge at the wall before applying the
            // absorbing sink; reflected paths retain their endpoint charge.
            Field3d before(domain.size(), 1);
            Field3d after(domain.size(), 1);
            before.setZero();
            after.setZero();
            deposit_charge(before, initial.coord, -0.7, domain, sim->bc_handler);
            deposit_charge(after, end.coord, -0.7, domain, sim->bc_handler);
            const int ghost = GHOST_CELLS;
            Vector3I nodes = domain.num_cells();
            ++nodes[Z];
            for (int i = 0; i < nodes.x(); ++i) {
                for (int j = 0; j < nodes.y(); ++j) {
                    for (int k = 0; k < nodes.z(); ++k) {
                        const Vector3I node = Vector3I(i, j, k) + Vector3I::Constant(ghost);
                        double divergence = 0;
                        for (int d = 0; d < 3; ++d) {
                            Vector3I prev = node;
                            prev[d] = algorithmsECCAPFIM::node_owner(node[d] - ghost - 1, d, domain, sim->bc_handler);
                            divergence +=
                                (current(node.x(), node.y(), node.z(), d) - current(prev.x(), prev.y(), prev.z(), d)) /
                                domain.cell_size(d);
                        }

                        check::near(after(node.x(), node.y(), node.z(), 0) - before(node.x(), node.y(), node.z(), 0) +
                                        dt * divergence,
                                    0, 2e-13, "decelerating wall pointwise charge continuity");
                    }
                }
            }
        }

        sim->finalize();
    }
}

void mixed_boundary_deposit() {
    for (const int ghost : {GHOST_CELLS}) {
        for (int axis = 0; axis < 3; ++axis) {
            Domain domain;
            domain.init({4, 5, 6}, {0.7, 1.1, 0.9});
            const char* low[] = {"XMIN", "YMIN", "ZMIN"};
            const char* high[] = {"XMAX", "YMAX", "ZMAX"};
            nlohmann::json config = settings();
            config["Boundary_conditions"] = nlohmann::json::array();
            for (int d = 0; d < 3; ++d) {
                if (d != axis) {
                    config["Boundary_conditions"].push_back({{"periodic", {{"face", low[d]}}}});
                }
            }
            config["Boundary_conditions"].push_back(
                {{"open", nlohmann::json::array({{{"face", low[axis]}}, {{"face", high[axis]}}})}});
            BoundaryConditionHandler bc = boundary_conditions_from_config(config, domain);
            Field3d electric(domain.size(), 3);
            Field3d magnetic(domain.size(), 3);
            magnetic.setZero();
            for (int p = 0; p < electric.capacity(); ++p) {
                electric[p] = std::sin(0.13 * p);
            }
            algorithmsECCAPFIM::copy_periodic_nodes(electric, domain, bc);
            for (bool upper : {false, true}) {
                Vector3R start = domain.geom.box_max - Vector3R::Constant(0.01);
                start[axis] = upper ? domain.geom.box_max[axis] - 0.1 : 0.1;
                Vector3R end = start + Vector3R::Constant(0.2);
                end[axis] = upper ? domain.geom.box_max[axis] : 0;
                const double dt = 0.8;
                const double charge = -0.7;
                Field3d before(domain.size(), 1);
                Field3d at_wall(domain.size(), 1);
                Field3d current(domain.size(), 3);
                before.setZero();
                at_wall.setZero();
                current.setZero();
                deposit_charge(before, start, charge, domain, bc);
                deposit_charge(at_wall, end, charge, domain, bc);
                algorithmsECCAPFIM::deposit_orbit(current, start, end, (end - start) / dt, charge, domain, bc);
                const algorithmsECCAPFIM::OrbitFields fields =
                    algorithmsECCAPFIM::gather_orbit(electric, magnetic, start, end, domain, bc);
                check::near(dt * dot_product_sum(electric, current, bc.active_range(domain.grid)),
                            charge * (end - start).dot(fields.electric), 2e-13,
                            "mixed boundary gather/scatter work with periodic corner crossing");
                Vector3I n = domain.num_cells();
                ++n[axis];   // Include both wall charge nodes on the nonperiodic axis.
                for (int i = 0; i < n.x(); ++i) {
                    for (int j = 0; j < n.y(); ++j) {
                        for (int k = 0; k < n.z(); ++k) {
                            const Vector3I node = Vector3I(i, j, k) + Vector3I::Constant(ghost);
                            double divergence = 0;
                            for (int d = 0; d < 3; ++d) {
                                Vector3I prev = node;
                                prev[d] = algorithmsECCAPFIM::node_owner(node[d] - ghost - 1, d, domain, bc);
                                divergence += (current(node.x(), node.y(), node.z(), d) -
                                               current(prev.x(), prev.y(), prev.z(), d)) /
                                              domain.cell_size(d);
                            }
                            // Before deletion, charge transported to the wall obeys continuity.
                            // Deletion then removes this endpoint shape as a boundary charge sink.
                            check::near(at_wall(node.x(), node.y(), node.z(), 0) -
                                            before(node.x(), node.y(), node.z(), 0) + dt * divergence,
                                        0, 2e-13, "mixed boundary pointwise charge continuity to wall");
                        }
                    }
                }
            }
        }
    }
}
}   // namespace

// Magnetized orbits with omega_c dt = 10 in a rough field: the E x B
// displacement responds to the field gradient with a factor ~ dt |grad E| / B
// near one, where plain Picard iteration cycles across cell planes and the
// solver falls back to substeps. The accelerated orbit iteration must reach
// the full-step Crank-Nicolson orbit for every particle.
void magnetized_orbits() {
    Domain domain;
    domain.init({8, 8, 8}, {1, 1, 1});
    const BoundaryConditionHandler bc = make_periodic_bc(domain);
    Field3d electric(domain.size(), 3);
    Field3d magnetic(domain.size(), 3);
    Field3d current(domain.size(), 3);
    // A rough field indexed by the physical node, independent of the ghost layers.
    electric.setZero();
    magnetic.setZero();
    const int g = GHOST_CELLS;
    for (int i = 0; i < 8; ++i) {
        for (int j = 0; j < 8; ++j) {
            for (int k = 0; k < 8; ++k) {
                for (int c = 0; c < 3; ++c) {
                    electric(i + g, j + g, k + g, c) = 0.1 * std::sin(0.13 * (3 * ((i * 8 + j) * 8 + k) + c));
                    magnetic(i + g, j + g, k + g, c) = c == 2 ? 1.0 : 0.0;
                }
            }
        }
    }
    algorithmsECCAPFIM::copy_periodic_nodes(electric, domain, bc);
    algorithmsECCAPFIM::copy_periodic_nodes(magnetic, domain, bc);
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> position(0.0, 8.0);
    std::normal_distribution<double> thermal(0.0, 0.1);
    const double dt = 10.0;
    const double qm = -1.0;
    double worst = 0.0;
    for (int n = 0; n < 500; ++n) {
        const Particle initial({position(rng), position(rng), position(rng)},
                               {thermal(rng), thermal(rng), thermal(rng)});
        current.setZero();
        const Particle end = algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, current, qm, -1e-3, dt,
                                                                  domain, 1e-12, 100, bc);
        Vector3R displacement = end.coord - initial.coord;
        for (int a = 0; a < 3; ++a) {
            displacement[a] -= 8.0 * std::round(displacement[a] / 8.0);
        }
        const algorithmsECCAPFIM::OrbitFields fields = algorithmsECCAPFIM::gather_orbit(
            electric, magnetic, initial.coord, initial.coord + displacement, domain, bc);
        const Vector3R vh = 0.5 * (initial.velocity + end.velocity);
        const double velocity_residual =
            (end.velocity - initial.velocity - dt * qm * (fields.electric + vh.cross(fields.magnetic))).length();
        worst = std::max({worst, velocity_residual, (displacement - dt * vh).length()});
    }

    check::require(worst < 1e-9,
                   "magnetized orbits reach the full-step CN orbit, worst residual " + std::to_string(worst));
}

// A substep split once in a step is kept by the later field iterations of
// that step (OrbitBoundaryEvents::level): a repeated evaluation gives the same
// orbit and current, so J[E] does not jump between nonlinear iterations.
void sticky_substeps() {
    Domain domain;
    domain.init({5, 6, 7}, {0.7, 1.1, 0.4});
    const BoundaryConditionHandler bc = make_periodic_bc(domain);
    Field3d electric(domain.size(), 3);
    Field3d magnetic(domain.size(), 3);
    magnetic.setZero();
    for (int p = 0; p < electric.capacity(); ++p) {
        electric[p] = 0.2 * std::sin(0.13 * p);
    }
    algorithmsECCAPFIM::copy_periodic_nodes(electric, domain, bc);
    const Particle initial({3.49, 6.59, 2.79}, {0.4, -0.2, 0.1});
    const double dt = 2.3;
    const double qm = -0.8;
    const double charge = -0.7;
    algorithmsECCAPFIM::OrbitBoundaryEvents events;
    Field3d first(domain.size(), 3);
    Field3d second(domain.size(), 3);
    Field3d third(domain.size(), 3);
    first.setZero();
    second.setZero();
    third.setZero();
    algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, first, qm, charge, dt, domain, 1e-10, 4, bc,
                                         PathPolicy::none(), &events);
    check::require(events.halvings > 0 && events.level > 0, "four iterations must split the step");
    const int level = events.level;
    const Particle kept = algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, second, qm, charge, dt,
                                                               domain, 1e-10, 4, bc, PathPolicy::none(), &events);
    check::require(events.level == level, "the substep level is kept");
    check::require(events.halvings == 0, "a kept level needs no further halving");
    check::require(events.substeps >= (1 << level), "substeps are at most dt / 2^level");
    const Particle again = algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, third, qm, charge, dt,
                                                                domain, 1e-10, 4, bc, PathPolicy::none(), &events);
    check::require(again.coord == kept.coord && again.velocity == kept.velocity, "repeated orbit is identical");
    check::require(second.data() == third.data(), "repeated current is identical");
    IndexRange range;
    range.start = Vector3I::Constant(GHOST_CELLS);
    range.end = domain.num_cells() + Vector3I::Constant(GHOST_CELLS);
    const double kinetic_change = 0.5 * (charge / qm) * (kept.velocity.squaredNorm() - initial.velocity.squaredNorm());
    check::near(kinetic_change, dt * dot_product_sum(electric, second, range), 2e-10,
                "kept substeps: particle energy equals full-step current work");
    algorithmsECCAPFIM::OrbitBoundaryEvents fresh;
    algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, third, qm, charge, dt, domain, 1e-10, 100, bc,
                                         PathPolicy::none(), &fresh);
    check::require(fresh.level == 0 && fresh.substeps == 1, "a new step starts without the kept split");

    // A Lorentz halving followed by a tiny wall-limited substep must not
    // inflate the sticky level from the wall-hit time.
    std::unique_ptr<Simulation> sim = simulation(wall_settings(false));
    const Domain& wall_domain = sim->domain;
    const PathPolicy policy = sim->bc_handler.path_policy(*sim->species.at("Electrons"), wall_domain);
    Field3d wall_e(wall_domain.size(), 3);
    Field3d wall_b(wall_domain.size(), 3);
    Field3d wall_j(wall_domain.size(), 3);
    wall_b.setZero();
    for (int p = 0; p < wall_e.capacity(); ++p) {
        wall_e[p] = 0.5 * std::sin(0.23 * p);
    }
    algorithmsECCAPFIM::copy_periodic_nodes(wall_e, wall_domain, sim->bc_handler);
    sim->bc_handler.apply_to_fields(wall_e, FieldType::ELECTRIC, wall_domain);
    const double z_max = wall_domain.geom.box_max.z();
    const Particle near_wall({1.4, 2.75, z_max - (0.5 + 1e-9)}, {0.0, 0.0, 1.0});
    algorithmsECCAPFIM::OrbitBoundaryEvents wall_events;
    wall_j.setZero();
    algorithmsECCAPFIM::advance_particle(near_wall, wall_e, wall_b, wall_j, -1.0, -0.7, 1.0, wall_domain, 1e-8, 2,
                                         sim->bc_handler, policy, &wall_events);
    check::require(wall_events.removed == Face::ZMAX, "orbit reaches open wall");
    check::require(wall_events.halvings > 0, "wall test must trigger Lorentz halving");
    check::require(wall_events.level < 10, "wall shortening must not inflate sticky substep level");
    const int wall_level = wall_events.level;
    wall_j.setZero();
    algorithmsECCAPFIM::advance_particle(near_wall, wall_e, wall_b, wall_j, -1.0, -0.7, 1.0, wall_domain, 1e-8, 2,
                                         sim->bc_handler, policy, &wall_events);
    check::require(wall_events.removed == Face::ZMAX && wall_events.level == wall_level,
                   "repeated wall orbit succeeds with sticky level");
    sim->finalize();
}

// The mass system on a periodic grid against a direct sparse solve: a
// translation-invariant operator plus node-local plasma blocks of varying
// density.
void mass_system() {
    const Eigen::Vector3i nodes(5, 4, 6);
    const auto dof = [&](const Eigen::Vector3i& node, int c) {
        int index = 0;
        for (int a = 0; a < 3; ++a) {
            index = index * nodes[a] + ((node[a] % nodes[a]) + nodes[a]) % nodes[a];
        }
        return 3 * index + c;
    };
    const int rows = 3 * nodes.prod();
    // I + a (6 - sum of the six neighbours) per component.
    const double a = 0.3;
    // Plasma: a symmetric positive 3 x 3 block per node, density varying in space.
    Eigen::Matrix3d block;
    block << 2.0, 0.3, -0.2, 0.3, 1.5, 0.1, -0.2, 0.1, 1.0;
    std::vector<Eigen::Triplet<double>> triplets;
    for (int i = 0; i < nodes.x(); ++i) {
        for (int j = 0; j < nodes.y(); ++j) {
            for (int k = 0; k < nodes.z(); ++k) {
                const Eigen::Vector3i node(i, j, k);
                const double density = 1 + std::sin(1.7 * dof(node, 0));
                for (int c = 0; c < 3; ++c) {
                    const int row = dof(node, c);
                    triplets.emplace_back(row, row, 1 + 6 * a);
                    for (int axis = 0; axis < 3; ++axis) {
                        for (int step : {-1, 1}) {
                            Eigen::Vector3i next = node;
                            next[axis] += step;
                            triplets.emplace_back(row, dof(next, c), -a);
                        }
                    }
                    for (int c2 = 0; c2 < 3; ++c2) {
                        triplets.emplace_back(row, dof(node, c2), density * block(c, c2));
                    }
                }
            }
        }
    }
    Operator sparse(rows, rows);
    sparse.setFromTriplets(triplets.begin(), triplets.end());
    eccapfim::MassSystem system;
    system.factor(Operator(sparse));

    const Eigen::VectorXd rhs = Eigen::VectorXd::LinSpaced(rows, -1, 1).array().sin();
    Eigen::VectorXd product;
    system.multiply(rhs, product);
    check::near((product - sparse * rhs).norm(), 0, 1e-12, "partitioned product equals the operator");
    Eigen::SparseLU<Eigen::SparseMatrix<double>> direct(sparse);
    const Eigen::VectorXd reference = direct.solve(rhs);
    Eigen::VectorXd x;
    const eccapfim::GmresResult result = system.solve(rhs, x, 1e-12, 4, 200);
    check::require(result.converged && result.iterations > 4, "block-Jacobi GMRES converges after restart");
    check::near((x - reference).norm() / reference.norm(), 0, 1e-10, "GMRES equals the direct solve");
    const eccapfim::GmresResult truncated = system.solve(rhs, x, 1e-12, 4, 1);
    check::require(truncated.ok && !truncated.converged && truncated.iterations == 1, "truncation is not breakdown");
    const eccapfim::GmresResult zero = system.solve(Eigen::VectorXd::Zero(rows), x, 1e-12, 4, 200);
    check::require(zero.converged && zero.iterations == 0 && x.isZero(), "zero rhs clears the previous solution");
}

// Restarted FGMRES with a deliberately nonlinear right preconditioner (truncated
// inner GMRES whose action depends on the input vector and iteration count).
void fgmres_nonlinear_preconditioner() {
    const int n = 40;
    Eigen::MatrixXd a = Eigen::MatrixXd::Zero(n, n);
    for (int i = 0; i < n; ++i) {
        a(i, i) = 2.5 + 0.1 * i;
        if (i + 1 < n) {
            a(i, i + 1) = -0.8;
            a(i + 1, i) = 0.6;
        }
        if (i + 3 < n) {
            a(i, i + 3) = -0.35;
        }
    }
    const Eigen::VectorXd rhs = Eigen::VectorXd::LinSpaced(n, -1.0, 1.0).array().sin();
    int call_count = 0;
    const auto apply_a = [&](const Eigen::VectorXd& v, Eigen::VectorXd& out) -> void { out = a * v; };
    const auto apply_nonlinear_p = [&](const Eigen::VectorXd& v, Eigen::VectorXd& out) -> void {
        // Variable diagonal scaling + mild state-dependent perturbation mimics an
        // inexact inner Krylov solve: P(c1 v1 + c2 v2) != c1 P(v1) + c2 P(v2).
        ++call_count;
        out.resize(n);
        const double phase = 0.25 * std::sin(static_cast<double>(call_count));
        for (int i = 0; i < n; ++i) {
            const double weight = a(i, i) * (1.0 + phase * ((i % 2 == 0) ? 1.0 : -1.0));
            out[i] = v[i] / weight;
        }
    };

    eccapfim::GmresWorkspace workspace;
    Eigen::VectorXd x;
    const eccapfim::GmresOptions options{.rtol = 1e-10,
                                         .restart = 6,
                                         .max_iterations = 80,
                                         .preconditioner = eccapfim::RightPreconditioner::Flexible,
                                         .reorthogonalize = true,
                                         .check_true_residual = false};
    const eccapfim::GmresResult result = eccapfim::solve_gmres(rhs, x, options, apply_a, apply_nonlinear_p, workspace);
    check::require(result.ok && result.converged, "restarted FGMRES converges with nonlinear right preconditioner");
    check::require(result.iterations > 6, "FGMRES exercises at least one restart cycle");
    const double rel_residual = (a * x - rhs).norm() / rhs.norm();
    check::require(rel_residual < 1e-9,
                   "FGMRES true relative residual stays small, got " + std::to_string(rel_residual));
}

// history_coefficients stays accurate and finite on well-conditioned,
// ill-conditioned and nearly collinear histories without allocating temporary
// history matrices.
void history_coefficients_near_dependent() {
    const int n = 16385;   // Exercise the parallel dot product on lazy vector differences.
    const Eigen::VectorXd rhs = Eigen::VectorXd::LinSpaced(n, -1.0, 1.0).array().sin();
    const Eigen::VectorXd d0 = Eigen::VectorXd::LinSpaced(n, 0.2, 1.8).array().cos();
    const Eigen::VectorXd d1 = Eigen::VectorXd::LinSpaced(n, -0.5, 2.5).array().sin();
    const Eigen::VectorXd d2 = Eigen::VectorXd::LinSpaced(n, -1.5, 1.2).array().cos();

    // Well-conditioned: Gram matches dense COD to machine precision.
    const std::vector<Eigen::VectorXd> well{rhs + d0, rhs + d1, rhs + d2};
    const Eigen::VectorXd well_coeffs = eccapfim::history_coefficients(well, rhs);
    Eigen::MatrixXd well_cols(n, 3);
    for (int j = 0; j < 3; ++j) {
        well_cols.col(j) = well[static_cast<size_t>(j)] - rhs;
    }
    const Eigen::VectorXd well_ref = well_cols.completeOrthogonalDecomposition().solve(-rhs);
    check::near((well_cols * well_coeffs + rhs).norm(), (well_cols * well_ref + rhs).norm(), 1e-12 * rhs.norm(),
                "history_coefficients matches dense COD on well-conditioned history");

    // Moderately ill-conditioned (kappa(G) ~ 1e8): normal equations stay accurate within kappa(G) * eps.
    const std::vector<Eigen::VectorXd> history{rhs + d0, rhs + d1, rhs + 0.6 * d0 + 0.4 * d1 + 1e-4 * rhs};
    const Eigen::VectorXd coeffs = eccapfim::history_coefficients(history, rhs);
    check::require(coeffs.allFinite(), "history_coefficients stays finite on ill-conditioned history");
    Eigen::MatrixXd cols(n, 3);
    for (int j = 0; j < 3; ++j) {
        cols.col(j) = history[static_cast<size_t>(j)] - rhs;
    }
    const Eigen::VectorXd ref = cols.completeOrthogonalDecomposition().solve(-rhs);
    check::near((cols * coeffs + rhs).norm(), (cols * ref + rhs).norm(), 1e-5 * rhs.norm(),
                "history_coefficients matches dense COD on ill-conditioned history");

    // Nearly collinear (below Gram precision): COD truncates the rank safely
    // instead of blowing up coefficients, and matches the independent subspace.
    const std::vector<Eigen::VectorXd> collinear{rhs + d0, rhs + d1, rhs + 0.6 * d0 + 0.4 * d1 + 1e-10 * rhs};
    const Eigen::VectorXd reg_coeffs = eccapfim::history_coefficients(collinear, rhs);
    check::require(reg_coeffs.allFinite() && reg_coeffs.norm() < 100.0,
                   "history_coefficients keeps bounded coefficients on nearly collinear history");
    Eigen::MatrixXd cols_collinear(n, 3);
    for (int j = 0; j < 3; ++j) {
        cols_collinear.col(j) = collinear[static_cast<size_t>(j)] - rhs;
    }
    const Eigen::VectorXd rank2_ref = cols.leftCols(2).completeOrthogonalDecomposition().solve(-rhs);
    check::near((cols_collinear * reg_coeffs + rhs).norm(), (cols.leftCols(2) * rank2_ref + rhs).norm(),
                1e-8 * rhs.norm(), "truncated Gram solution matches the independent history subspace");
}

int main() {
    return check::run([] {
        orbit_invariants();
        sticky_substeps();
        wall_orbits();
        accelerated_wall_orbits();
        decelerating_wall_orbits();
        mixed_boundary_deposit();
        check::scenario("ECCAPFIM magnetized orbits converge without substeps", magnetized_orbits);
        check::scenario("ECCAPFIM mass system: block-Jacobi GMRES", mass_system);
        check::scenario("ECCAPFIM restarted FGMRES with nonlinear preconditioner", fgmres_nonlinear_preconditioner);
        check::scenario("ECCAPFIM history_coefficients on nearly dependent history",
                        history_coefficients_near_dependent);
    });
}
