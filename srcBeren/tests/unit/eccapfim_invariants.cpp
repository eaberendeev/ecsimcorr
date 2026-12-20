#include <Eigen/SparseLU>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string_view>

#include "config/boundary_config.h"
#include "diagnostics/DensityMeasurements.h"
#include "io/field_io.h"
#include "simulation/eccapfim/algorithms_eccapfim.h"
#include "simulation/eccapfim/simulation_eccapfim.h"
#include "test_support.h"
#include "utils/sparse.h"

namespace {
constexpr int Z = static_cast<int>(Axis::Z);

Field3d charge_density(const SimulationEccapfim& sim) {
    return measure_charge_density(sim.species, sim.domain, sim.bc_handler, sim.diagnostic_density_shape());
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

nlohmann::json settings() {
    return {{"Scheme", "eccapfim"},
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

std::unique_ptr<SimulationEccapfim> simulation(nlohmann::json config, bool particles = true) {
    nlohmann::json cfg = nlohmann::json{{"particles", nlohmann::json::array()}};
    if (particles) {
        cfg["particles"] =
            nlohmann::json::array({check::species("Electrons", -1, 1, 1, 1), check::species("Ions", 1, 9, 1, 1),
                                   check::species("Gas", 0, 2, 1, 1), check::species("Neutrals", 1, 4, 1, 1)});
    }
    char name[] = "eccapfim_invariants";
    char* argv[] = {name};
    std::unique_ptr<Simulation> base = build_simulation(config, cfg, 1, argv);
    SimulationEccapfim* concrete = dynamic_cast<SimulationEccapfim*>(base.get());
    check::require(concrete != nullptr, "scheme factory dispatch");
    base.release();
    std::unique_ptr<SimulationEccapfim> result(concrete);
    result->init();
    return result;
}

double field_energy(const Field3d& field, const IndexRange& range) {
    return 0.5 * dot_product_sum(field, field, range);
}

double energy(const SimulationEccapfim& sim) {
    const IndexRange range = sim.bc_handler.active_range(sim.domain.grid);
    double result = field_energy(sim.fieldEn, range) + field_energy(sim.fieldBn, range);
    for (const Species::value_type& entry : sim.species) {
        result += entry.second->get_kinetic_energy();
    }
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

void wall_coupled_invariants() {
    for (bool reflecting : {false, true}) {
        nlohmann::json config = wall_settings(reflecting);
        config["Dt"] = 0.8;
        std::unique_ptr<SimulationEccapfim> sim = simulation(config);
        // Include a charged and a neutral loss; the reflected electron must
        // remain while ions and neutrals are absorbed by the same classifier.
        sim->species.at("Electrons")->add_particle(Particle({1.4, 2.75, 2.6}, {0.03, 0, 0.4}));
        sim->species.at("Ions")->add_particle(Particle({1.4, 2.75, 2.6}, {-0.01, 0, 0.4}));
        sim->species.at("Gas")->add_particle(Particle({1.4, 2.75, 0.1}, {0, 0, -0.5}));
        const double before = energy(*sim);
        sim->prepare_step(1);
        sim->make_step(1);
        double lost = 0;
        for (const Species::value_type& entry : sim->species) {
            lost += entry.second->step_state.total_lost_energy();
        }
        check::near(energy(*sim) - before + lost, 0, 3e-9, "coupled energy including wall losses");
        check::require(sim->species.at("Electrons")->get_total_num_of_particles() == (reflecting ? 1 : 0),
                       "accepted electron wall fate");
        check::require(sim->species.at("Ions")->get_total_num_of_particles() == 0, "ion wall loss");
        check::require(sim->species.at("Gas")->get_total_num_of_particles() == 0, "neutral wall loss");
        check::require(sim->species.at("Ions")->step_state.total_lost_count_z() == 1, "iterations duplicated losses");
        if (reflecting) {
            check::require(sim->species.at("Electrons")->step_state.boundary.at(Face::ZMAX).reflected_count == 1,
                           "iterations duplicated reflections");
        }
        // Every constrained component uses its Yee position, including ghost layers.
        Field3d masked = sim->fieldEn;
        sim->bc_handler.apply_to_fields(masked, FieldType::ELECTRIC, sim->domain);
        check::near((masked - sim->fieldEn).norm(), 0, 0, "accepted field violates wall mask");
        sim->make_diagnostic(1);
        sim->prepare_step(2);
        check::require(sim->species.at("Ions")->step_state.total_lost_count_z() == 0, "loss counters not reset");
        sim->finalize();
    }
}

void coupled_invariants() {
    for (bool particles : {false, true}) {
        std::unique_ptr<SimulationEccapfim> sim = simulation(settings(), particles);
        const Vector3I size = sim->domain.size();
        for (int i = 0; i < size.x(); ++i) {
            for (int j = 0; j < size.y(); ++j) {
                for (int k = 0; k < size.z(); ++k) {
                    sim->fieldEn(i, j, k, 1) = 0.02 * std::sin(2 * M_PI * (i - 1) / 4);
                    sim->fieldBn(i, j, k, 2) = 0.03 * std::cos(2 * M_PI * (i - 1) / 4);
                }
            }
        }
        algorithmsECCAPFIM::copy_periodic_nodes(sim->fieldEn, sim->domain, sim->bc_handler);
        algorithmsECCAPFIM::copy_periodic_nodes(sim->fieldBn, sim->domain, sim->bc_handler);
        if (particles) {
            // Charge-neutral initial positions include a corner and the periodic seam.
            for (const Vector3R& r : {Vector3R(2.79, 5.49, 2.69), Vector3R(0.35, 1.1, 0.45), Vector3R(1.5, 2.3, 1.4)}) {
                sim->species.at("Electrons")->add_particle(Particle(r, {0.7, -0.3, 0.2}));
                sim->species.at("Ions")->add_particle(Particle(r, {-0.1, 0.2, 0.05}));
            }

            sim->species.at("Gas")->add_particle(Particle({2.79, 5.49, 2.69}, {5, -4, 3}));
        }

        const double initial = energy(*sim);
        for (int step = 1; step <= 5; ++step) {
            const Field3d before = charge_density(*sim);
            sim->prepare_step(step);
            sim->make_step(step);
            const Field3d after = charge_density(*sim);
            continuity(before, after, sim->fieldJ, sim->dt_, sim->domain, 3e-12);
            Field3d gauss(sim->domain.size(), 1);
            spmv(sim->maxwell.divE, sim->fieldEn, gauss);
            gauss.data() -= after.data();
            check::near(gauss.norm(), 0, 3e-9, "Gauss law propagated from initially neutral plasma");
            check::near(energy(*sim), initial, 2e-9, "coupled particle+Maxwell energy conservation");
            check::require(std::isfinite(sim->nonlinear_residual) && sim->nonlinear_residual < 1e-9,
                           "accepted field residual");
            sim->make_diagnostic(step);
        }

        if (particles) {
            const ParticlesArray& gas = *sim->species.at("Gas");
            check::require(gas.get_total_num_of_particles() == 1, "long neutral orbit rebin lost a particle");
            for (int c = 0; c < gas.size(); ++c) {
                for (const Particle& p : gas(c)) {
                    check::vector(p.velocity, {5, -4, 3}, 0, "neutral accelerated by fields");
                }
            }
        }

        sim->finalize();
        sim->finalize();
    }
}

struct OrbitAccuracyProbe : SimulationEccapfim {
    using SimulationEccapfim::SimulationEccapfim;
    static constexpr double resolved_current = 1e-3;

    void evaluate_current(const Field3d&, const Field3d&) override {
        fieldJ.setZero();
        if (orbit_tolerance_ > 0.0) {
            return;
        }
        for (int i = 0; i < fieldJ.capacity(); i += 3) {
            fieldJ[i] = resolved_current;
        }
    }
};

void coupled_orbit_accuracy() {
    for (const char* solver : {"anderson", "ngmres"}) {
        nlohmann::json config = settings();
        config["Eccapfim"] = {{"preconditioner", "mass_matrix"},
                              {"coupled_fields", true},
                              {"coupled_solver", solver},
                              {"inexact_orbits", 0.1},
                              {"coupled_history", std::string_view(solver) == "anderson" ? 0 : 3}};
        const nlohmann::json species = {{"particles", nlohmann::json::array()}};
        char name[] = "eccapfim_invariants";
        char* argv[] = {name};
        OrbitAccuracyProbe sim(config, species, 1, argv);
        sim.init();
        sim.prepare_step(1);
        sim.make_step(1);

        // The cheap current gives F=0 at the initial fields. The resolved
        // current is uniform, so Ampere changes E by -dt J and B stays zero.
        const double expected = -sim.dt_ * OrbitAccuracyProbe::resolved_current;
        check::near(sim.fieldEn(GHOST_CELLS, GHOST_CELLS, GHOST_CELLS, 0), expected, 1e-12,
                    "accepted field solves Ampere with the resolved current");
        check::near(sim.fieldJ[0], OrbitAccuracyProbe::resolved_current, 1e-15, "accepted current is resolved");
        sim.finalize();
    }
}

// Cylinder wall, er0 (Dirichlet E on the ZMIN layer) and damping layers in one
// coupled run: particles leave through the cylinder, the prescribed ring does
// boundary work, and the step balance closes with both.
void cylinder_er0_damping_balance() {
    nlohmann::json config = settings();
    config["NumCellsX"] = 8;
    config["NumCellsY"] = 8;
    config["NumCellsZ"] = 5;
    config["Dx"] = config["Dy"] = config["Dz"] = 1.0;
    config["Dt"] = 0.8;
    config["CylinderDomain"] = {{"radius", 3.5}, {"center", {4.0, 4.0}}};
    config["Boundary_conditions"] = nlohmann::json::parse(
        R"([{"open":[{"face":"CYLINDER"},{"face":"ZMAX"}]},
            {"er0":{"face":"ZMIN","mode":"solv","profile":"cosine","r0":2.0,"width":1.0,"potential_drop":30.0}}])");
    config["DampingType"] = "Rectangle";
    config["DampCellsX_glob"] = {0, 0};
    config["DampCellsY_glob"] = {0, 0};
    config["DampCellsZ_glob"] = {3, 5};
    config["Eccapfim"] = {{"preconditioner", "mass_matrix"}, {"coupled_fields", true}};
    std::unique_ptr<SimulationEccapfim> sim = simulation(config);
    sim->fieldBInit.data().setConstant(0.2);
    for (const Vector3R& r : {Vector3R(6.9, 4.1, 2.5), Vector3R(4.2, 1.1, 1.5), Vector3R(3.0, 4.0, 3.5)}) {
        sim->species.at("Electrons")->add_particle(Particle(r, {0.6, -0.5, 0.2}));
        sim->species.at("Ions")->add_particle(Particle(r, {-0.05, 0.05, 0.02}));
    }
    // Free E DOFs: the open masks without the prescribed er0 DOFs.
    Field3d mask(sim->domain.size(), 3);
    mask.data().setOnes();
    sim->bc_handler.apply_to_fields(mask, FieldType::ELECTRIC, sim->domain);
    for (const ElectricDirichletEntry& entry : sim->bc_handler.electric_dirichlet(sim->domain)) {
        const std::array<int, 4> index = sim->domain.grid.pos_vind_range(entry.row);
        mask(index[0], index[1], index[2], index[3]) = 0.0;
    }

    const IndexRange range = sim->bc_handler.active_range(sim->domain.grid);
    double lost_total = 0;
    double work_total = 0;
    double damped_total = 0;
    for (int step = 1; step <= 4; ++step) {
        const double undamped = energy(*sim);
        sim->prepare_step(step);
        const double before = energy(*sim);
        damped_total += undamped - before;
        sim->make_step(step);
        Field3d prescribed = sim->fieldEp;
        Field3d free_electric = sim->fieldEp;
        prescribed.data().array() *= 1.0 - mask.data().array();
        free_electric.data().array() *= mask.data().array();
        const double work = sim->dt_ * (dot_product_sum(prescribed, sim->fieldJ, range) +
                                        dot_product_sum(free_electric, sim->maxwell.curlB * sim->fieldBHalf, range) -
                                        dot_product_sum(sim->fieldBHalf, sim->maxwell.curlE * sim->fieldEp, range));
        double lost = 0;
        for (const Species::value_type& entry : sim->species) {
            lost += entry.second->step_state.total_lost_energy();
        }
        check::near(energy(*sim) - before + lost - work, 0, 1e-9, "cylinder + er0 step energy balance");
        lost_total += lost;
        work_total += std::abs(work);
        sim->make_diagnostic(step);
    }

    check::require(lost_total > 0, "no particle left through the cylinder");
    check::require(work_total > 1e-6, "er0 ring did no boundary work");
    check::require(damped_total > 0, "damping layer removed no field energy");
    sim->finalize();
}

// A grazing electron at the cylinder wall (initial state of the Canon restart
// failure, with uniform fields): the orbit ends inside or on the wall. The
// failure itself needs the dumped fields (eccapfim_replay).
void grazing_cylinder_orbit() {
    nlohmann::json config = settings();
    config["NumCellsX"] = 120;
    config["NumCellsY"] = 120;
    config["NumCellsZ"] = 40;
    config["Dx"] = config["Dy"] = config["Dz"] = 0.5;
    config["Dt"] = 10.0;
    config["CylinderDomain"] = {{"radius", 30.0}, {"center", {30.0, 30.0}}};
    config["Boundary_conditions"] =
        nlohmann::json::parse(R"([{"open":[{"face":"CYLINDER"},{"face":"ZMIN"},{"face":"ZMAX"}]}])");
    std::unique_ptr<SimulationEccapfim> sim = simulation(config);
    const Domain& domain = sim->domain;
    const PathPolicy policy = sim->bc_handler.path_policy(*sim->species.at("Electrons"), domain);
    Field3d electric(domain.size(), 3);
    Field3d magnetic(domain.size(), 3);
    Field3d current(domain.size(), 3);
    current.setZero();
    const Vector3R e_field(0.00032201865255260676, -9.627104040384685e-05, 0.0004557704378659335);
    const Vector3R b_field(-0.029299428028536162, -0.0037228725304128793, 0.03863710138731549);
    for (int i = 0; i < domain.size().x(); ++i) {
        for (int j = 0; j < domain.size().y(); ++j) {
            for (int k = 0; k < domain.size().z(); ++k) {
                for (int c = 0; c < 3; ++c) {
                    electric(i, j, k, c) = e_field[c];
                    magnetic(i, j, k, c) = b_field[c];
                }
            }
        }
    }
    // The wall masks make the gathered fields jump at the cylinder.
    sim->bc_handler.apply_to_fields(electric, FieldType::ELECTRIC, domain);
    sim->bc_handler.apply_to_fields(magnetic, FieldType::MAGNETIC, domain);
    const Particle initial({59.608846141180244, 34.827092484133544, 8.114589802587274},
                           {0.0007919688820674304, -0.0036242047577712943, -0.03936669479247835});
    algorithmsECCAPFIM::OrbitBoundaryEvents event;
    const Particle end = algorithmsECCAPFIM::advance_particle(initial, electric, magnetic, current, -1.0, -0.001, 10.0,
                                                              domain, 1e-3, 100, sim->bc_handler, policy, &event);
    const double radius = std::hypot(end.coord.x() - 30.0, end.coord.y() - 30.0);
    check::require(radius <= 30.0 + 1e-12, "grazing orbit ends outside the cylinder");
    if (event.removed == Face::CYLINDER) {
        check::near(radius, 30.0, 1e-12, "grazing orbit is absorbed on the wall");
    }
    sim->finalize();
}

void cold_plasma() {
    nlohmann::json config = settings();
    config["NumCellsZ"] = 1;   // Degenerate periodic direction, including all duplicated stencil columns.
    config["Dt"] = 3.0;        // Resolves an implicit oscillation beyond the explicit plasma frequency limit.
    std::unique_ptr<SimulationEccapfim> sim = simulation(config);
    const int g = GHOST_CELLS;
    const Vector3I n = sim->domain.num_cells();
    for (int i = 0; i < n.x(); ++i) {
        for (int j = 0; j < n.y(); ++j) {
            for (int k = 0; k < n.z(); ++k) {
                const Vector3R r((i + 0.5) * 0.7, (j + 0.5) * 1.1, (k + 0.5) * 0.9);
                sim->species.at("Electrons")->add_particle(Particle(r, {0.01, 0, 0}));
                sim->species.at("Ions")->add_particle(Particle(r, {0, 0, 0}));
            }
        }
    }
    const double initial = energy(*sim);
    sim->prepare_step(1);
    sim->make_step(1);
    const double dt = sim->dt_;
    const double omega2 = 1 + 1.0 / 9;
    const double eh = 0.5 * dt * 0.01 / (1 + 0.25 * dt * dt * omega2);
    check::near(sim->fieldEp(g, g, g, 0), eh, 2e-11, "uniform plasma analytic implicit field");
    for (int cell = 0; cell < sim->species.at("Electrons")->size(); ++cell) {
        for (const Particle& p : (*sim->species.at("Electrons"))(cell)) {
            check::near(p.velocity.x(), 0.01 - dt * eh, 7e-11, "uniform plasma analytic electron velocity");
        }
    }
    check::near(energy(*sim), initial, 2e-9, "large dt plasma energy conservation");
    sim->finalize();
}

struct MassProbe : SimulationEccapfim {
    using SimulationEccapfim::SimulationEccapfim;

    Vector current(const Field3d& electric) {
        evaluate_current(electric + fieldE_external, fieldB + fieldBInit);
        return pack(fieldJ);
    }

    void start() {
        kinetic_states_ = init_step_particles();
    }

    Operator mass() {
        rebuild_mass_matrix(fieldB + fieldBInit);
        return mapped_response();
    }

    // Solves A x = rhs by block-Jacobi GMRES; returns iterations.
    int solve(const Vector& rhs, Vector& x) {
        const eccapfim::GmresResult result = mass_system_.solve(rhs, x, 1e-10, 50, 2000);
        check::require(result.converged, "mass-matrix GMRES");
        return result.iterations;
    }

    Operator system() const {
        return parallelSparseSum(maxwell_row_, mapped_response());
    }

    bool free(int row) const {
        return electric_free_[row] != 0;
    }
};

// Particles of one cell in the same and in different halves of it (one dense
// block per set of first nodes), and in other cells.
std::unique_ptr<MassProbe> mass_probe() {
    nlohmann::json config = settings();
    config["NumCellsX"] = 8;
    config["NumCellsY"] = 8;
    config["NumCellsZ"] = 8;
    config["Dt"] = 1.0;
    config["Eccapfim"] = {{"preconditioner", "mass_matrix"}, {"particle_tolerance", 1e-14}};
    const nlohmann::json cfg =
        nlohmann::json{{"particles", nlohmann::json::array({check::species("Electrons", -1, 1, 1, 1)})}};
    char name[] = "eccapfim_invariants";
    char* argv[] = {name};
    std::unique_ptr<MassProbe> sim = std::make_unique<MassProbe>(config, cfg, 1, argv);
    sim->init();
    for (int p = 0; p < sim->fieldBInit.capacity(); p += 3) {
        sim->fieldBInit[p] = 0.3;
        sim->fieldBInit[p + 1] = -0.2;
        sim->fieldBInit[p + 2] = 0.7;
    }
    for (const Vector3R& r : {Vector3R(3.3, 4.1, 2.7), Vector3R(3.1, 4.4, 2.9), Vector3R(3.8, 4.6, 2.2),
                              Vector3R(3.6, 4.2, 2.6), Vector3R(5.5, 1.2, 6.9), Vector3R(0.2, 7.7, 0.4)}) {
        sim->species.at("Electrons")->add_particle(Particle(r, {0, 0, 0}));
    }
    sim->start();
    return sim;
}

// The mass matrix is the ECSIM response (Linear weights at x^n); the orbit
// kernels spread the same 3x3 response of a particle at rest over their S2
// weights. Every weight set sums to one, so the sums over the component
// blocks of the matrix equal those of the finite-difference current response
// to a unit E at each Yee edge.
void mass_matrix_response() {
    std::unique_ptr<MassProbe> probe = mass_probe();
    MassProbe& sim = *probe;
    const Operator mass = sim.mass();
    Field3d electric(sim.domain.size(), 3);
    const double eps = 1e-6;
    // Central difference: its O(eps^2) error leaves the roundoff.
    const auto current = [&](int i, int j, int k, int c, double value) {
        electric.setZero();
        electric(i + GHOST_CELLS, j + GHOST_CELLS, k + GHOST_CELLS, c) = value;
        algorithmsECCAPFIM::copy_periodic_nodes(electric, sim.domain, sim.bc_handler);
        return sim.current(electric);
    };
    Eigen::Matrix3d response_sum = Eigen::Matrix3d::Zero();
    for (int c = 0; c < 3; ++c) {
        for (int i = 0; i < 8; ++i) {
            for (int j = 0; j < 8; ++j) {
                for (int k = 0; k < 8; ++k) {
                    const Eigen::VectorXd response =
                        ((0.25 * sim.dt_ / eps) * (current(i, j, k, c, eps) - current(i, j, k, c, -eps))).eval();
                    for (int row = 0; row < response.size(); ++row) {
                        response_sum(row % 3, c) += response[row];
                    }
                }
            }
        }
    }
    Eigen::Matrix3d mass_sum = Eigen::Matrix3d::Zero();
    int nonzero = 0;
    for (int outer = 0; outer < mass.outerSize(); ++outer) {
        for (Operator::InnerIterator it(mass, outer); it; ++it) {
            mass_sum(it.row() % 3, it.col() % 3) += it.value();
            nonzero += it.value() != 0.0;
        }
    }
    check::require(mass_sum.norm() > 0, "particles enter the mass matrix");
    check::near((mass_sum - response_sum).norm(), 0, 1e-8 * response_sum.norm(),
                "component sums of the mass matrix equal the frozen-orbit response");
    // Six particles, four of them in one cell: at most 6 x (3 x 12)^2 couplings.
    check::require(nonzero <= 6 * 36 * 36, "Linear weights: twelve nodes per component");
    sim.finalize();
}

// `cells`: grid size, a one-cell axis is a column. `walls`: open faces on z,
// whose fixed tangential E get no response. Block-Jacobi GMRES equals the
// direct solve of the mass system.
void mass_system_solve(const Vector3I& cells, bool walls = false) {
    nlohmann::json config = settings();
    config["NumCellsX"] = cells.x();
    config["NumCellsY"] = cells.y();
    config["NumCellsZ"] = cells.z();
    if (walls) {
        config["Boundary_conditions"] = nlohmann::json::parse(
            R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"open":[{"face":"ZMIN"},{"face":"ZMAX"}]}])");
    }
    config["Dt"] = 3.0;
    config["Eccapfim"] = {{"preconditioner", "mass_matrix"}};
    const nlohmann::json cfg =
        nlohmann::json{{"particles", nlohmann::json::array({check::species("Electrons", -1, 1, 1, 1)})}};
    char name[] = "eccapfim_invariants";
    char* argv[] = {name};
    MassProbe sim(config, cfg, 1, argv);
    sim.init();
    // A nonuniform plasma: markers at fixed fractions of the box, the first
    // ones next to the z walls.
    const Vector3R box(cells.x() * 0.7, cells.y() * 1.1, cells.z() * 0.9);
    for (const Vector3R& f : {Vector3R(0.07, 0.08, 0.01), Vector3R(0.5, 0.74, 0.7), Vector3R(0.93, 0.24, 0.99)}) {
        sim.species.at("Electrons")
            ->add_particle(Particle(Vector3R(f.x() * box.x(), f.y() * box.y(), f.z() * box.z()), {0, 0, 0}));
    }
    sim.start();
    const Operator mass = sim.mass();
    check::require(mass.nonZeros() > 0, "particles enter the mass matrix");
    for (int outer = 0; outer < mass.outerSize(); ++outer) {
        for (Operator::InnerIterator it(mass, outer); it; ++it) {
            check::require(it.value() == 0.0 || (sim.free(it.row()) && sim.free(it.col())),
                           "fixed E components get no response");
        }
    }

    const Operator sys = sim.system();
    const Eigen::VectorXd rhs = Eigen::VectorXd::LinSpaced(sys.rows(), -1, 1).array().sin();
    Eigen::VectorXd x;
    sim.solve(rhs, x);
    const Eigen::SparseMatrix<double> matrix = sys;
    Eigen::SparseLU<Eigen::SparseMatrix<double>> direct(matrix);
    const Eigen::VectorXd reference = direct.solve(rhs);
    check::near((x - reference).norm() / reference.norm(), 0, 1e-8, "GMRES equals the direct solve");
    sim.finalize();
}

void maxwell_preconditioners() {
    for (const std::string preconditioner : {"maxwell", "mass_matrix"}) {
        nlohmann::json config = settings();
        config["Eccapfim"] = {{"preconditioner", preconditioner}};
        std::unique_ptr<SimulationEccapfim> sim = simulation(config);
        const Vector3R position(1.0, 2.0, 1.5);
        sim->species.at("Electrons")->add_particle(Particle(position, {0.01, 0, 0}));
        sim->species.at("Ions")->add_particle(Particle(position, {0, 0, 0}));
        sim->prepare_step(1);
        sim->make_step(1);
        check::require(sim->fieldEn.data().allFinite() && sim->fieldBn.data().allFinite(),
                       preconditioner + " Maxwell solve stays finite");
        sim->finalize();
    }
    for (const nlohmann::json& options :
         {nlohmann::json{{"preconditioner", "amgcl"}}, nlohmann::json{{"mass_matrix_solver", "sparse_lu"}}}) {
        nlohmann::json invalid = settings();
        invalid["Eccapfim"] = options;
        bool rejected = false;
        try {
            std::unique_ptr<SimulationEccapfim> sim = simulation(invalid);
            sim->finalize();
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        check::require(rejected, "removed solver options must not silently select a different solver");
    }
}

void failure_is_not_a_step() {
    nlohmann::json config = settings();
    config["Eccapfim"] = {{"max_iterations", 1}, {"mixing", 0.1}, {"atol", 1e-16}, {"rtol", 0}};
    std::unique_ptr<SimulationEccapfim> sim = simulation(config);
    const Particle initial({2.79, 1.0, 1.0}, {0.3, 0.1, 0});
    sim->species.at("Electrons")->add_particle(initial);
    sim->prepare_step(1);
    const Field3d previous_e = sim->fieldEn;
    const Field3d previous_b = sim->fieldBn;
    bool failed = false;
    try {
        sim->make_step(1);
    } catch (const std::runtime_error&) {
        failed = true;
    }

    check::require(failed, "unconverged nonlinear solve was accepted");
    check::near((sim->fieldEn - previous_e).norm(), 0, 0, "failed solve committed E");
    check::near((sim->fieldBn - previous_b).norm(), 0, 0, "failed solve committed B");
    for (int cell = 0; cell < sim->species.at("Electrons")->size(); ++cell) {
        for (const Particle& p : (*sim->species.at("Electrons"))(cell)) {
            check::vector(p.coord, initial.coord, 0, "failed solve committed position");
            check::vector(p.velocity, initial.velocity, 0, "failed solve committed velocity");
        }
    }
    sim->finalize();
    config = settings();
    config["Boundary_conditions"] = nlohmann::json::array();
    failed = false;
    try {
        std::unique_ptr<SimulationEccapfim> unsupported = simulation(config);
    } catch (const std::invalid_argument&) {
        failed = true;
    }

    check::require(failed, "nonperiodic boundaries silently accepted");
}

// Eccapfim.accept_rtol accepts a coupled solve that stops above the tolerance
// but within accept_rtol |F_0|; without it the same step stops the run.
void accept_unconverged_step() {
    for (const double accept : {0.0, 1.0}) {
        nlohmann::json config = settings();
        config["Eccapfim"] = {{"preconditioner", "mass_matrix"},
                              {"coupled_fields", true},
                              {"coupled_solver", "ngmres"},
                              {"coupled_max_outer", 1},
                              {"coupled_atol", 1e-16},
                              {"coupled_rtol", 0.0},
                              {"accept_rtol", accept}};
        std::unique_ptr<SimulationEccapfim> sim = simulation(config);
        sim->species.at("Electrons")->add_particle(Particle({2.79, 1.0, 1.0}, {0.3, 0.1, 0}));
        sim->prepare_step(1);
        bool failed = false;
        try {
            sim->make_step(1);
        } catch (const std::runtime_error&) {
            failed = true;
        }

        check::require(failed == (accept == 0.0), "accept_rtol decides whether an unconverged step stops the run");
        if (!failed) {
            check::require(
                sim->fieldEn.data().allFinite() && sim->species.at("Electrons")->get_total_num_of_particles() == 1,
                "accepted unconverged step keeps a consistent state");
        }
        sim->finalize();
    }
}

// A tolerance below roundoff leaves Anderson on a residual floor, as a particle
// flipping between absorbed and kept does: with anderson_stall it stops early
// and the short NGMRES fallback ends the step.
void anderson_stall() {
    for (const int stall : {0, 3}) {
        nlohmann::json config = settings();
        config["Eccapfim"] = {
            {"preconditioner", "mass_matrix"}, {"coupled_fields", true},  {"coupled_solver", "anderson"},
            {"coupled_max_outer", 60},         {"coupled_atol", 1e-30},   {"coupled_rtol", 0.0},
            {"anderson_stall", stall},         {"fallback_max_outer", 2}, {"accept_rtol", 1.0}};
        std::unique_ptr<SimulationEccapfim> sim = simulation(config);
        sim->species.at("Electrons")->add_particle(Particle({2.79, 1.0, 1.0}, {0.3, 0.1, 0}));
        sim->prepare_step(1);
        sim->make_step(1);
        if (stall == 0) {
            check::require(sim->nonlinear_iterations == 60 + 2, "without anderson_stall Anderson runs to the limit");
        } else {
            check::require(sim->nonlinear_iterations < 30, "anderson_stall stops Anderson on a residual floor");
        }
        sim->finalize();
    }

    // Anderson with coupled_history=0 (fallback to NGMRES) and coupled_history=1 (trimming 1x1 Gram).
    for (const int history : {0, 1}) {
        nlohmann::json config = settings();
        config["Eccapfim"] = {{"preconditioner", "mass_matrix"},
                              {"coupled_fields", true},
                              {"coupled_solver", "anderson"},
                              {"coupled_history", history},
                              {"coupled_max_outer", 4},
                              {"coupled_atol", 1e-30},
                              {"coupled_rtol", 0.0},
                              {"anderson_stall", 0},
                              {"fallback_max_outer", 2},
                              {"accept_rtol", 1.0}};
        std::unique_ptr<SimulationEccapfim> sim = simulation(config);
        sim->species.at("Electrons")->add_particle(Particle({2.79, 1.0, 1.0}, {0.3, 0.1, 0}));
        sim->prepare_step(1);
        sim->make_step(1);
        check::require(sim->nonlinear_iterations == 4 + 2, "Anderson fallback with small history finishes cleanly");
        sim->finalize();
    }
}

// An absorbed particle takes its whole charge off the nodes where the field is
// solved: div E - rho stays unchanged on every node with six free E edges, at
// an open plane, an er0 plate, the cylinder, and the cylinder touching the box.
void absorbed_charge_leaves_solved_nodes() {
    struct Case {
        const char* name;
        const char* boundaries;
        double radius;
        Vector3R position;
        Vector3R velocity;
        const char* species;
    };

    const char* open = R"([{"open":[{"face":"CYLINDER"},{"face":"ZMIN"},{"face":"ZMAX"}]}])";
    const char* er0 = R"([{"open":[{"face":"CYLINDER"},{"face":"ZMAX"}]},
        {"er0":{"face":"ZMIN","mode":"solv","profile":"cosine","r0":2.0,"width":1.0,"potential_drop":30.0}}])";
    // "Neutrals" is neutral by name despite its charge: no charge in rho, none to remove.
    const std::array<Case, 6> cases{
        {{"open ZMAX", open, 3.5, {4.1, 4.2, 4.6}, {0.05, 0.02, 0.9}, "Electrons"},
         {"er0 ZMIN", er0, 3.5, {4.1, 4.2, 0.4}, {0.05, 0.02, -0.9}, "Electrons"},
         {"er0 ZMIN ion", er0, 3.5, {3.3, 4.6, 0.3}, {0.0, 0.01, -0.6}, "Ions"},
         {"cylinder", open, 3.5, {6.9, 4.1, 2.5}, {0.9, 0.1, 0.0}, "Electrons"},
         {"cylinder touching the box", open, 4.0, {0.5, 4.1, 2.5}, {-0.9, 0.05, 0.0}, "Electrons"},
         {"neutral by name", open, 3.5, {4.1, 4.2, 4.6}, {0.05, 0.02, 0.9}, "Neutrals"}}};
    for (const Case& c : cases) {
        nlohmann::json config = settings();
        config["NumCellsX"] = 8;
        config["NumCellsY"] = 8;
        config["NumCellsZ"] = 5;
        config["Dx"] = config["Dy"] = config["Dz"] = 1.0;
        config["Dt"] = 0.8;
        config["CylinderDomain"] = {{"radius", c.radius}, {"center", {4.0, 4.0}}};
        config["Boundary_conditions"] = nlohmann::json::parse(c.boundaries);
        config["Eccapfim"] = {{"preconditioner", "mass_matrix"}, {"coupled_fields", true}, {"coupled_rtol", 1e-13}};
        std::unique_ptr<SimulationEccapfim> sim = simulation(config);
        sim->fieldBInit.data().setConstant(0.2);
        sim->species.at(c.species)->add_particle(Particle(c.position, c.velocity));
        Field3d free_edges(sim->domain.size(), 3);
        free_edges.data().setOnes();
        sim->bc_handler.apply_to_fields(free_edges, FieldType::ELECTRIC, sim->domain);
        for (const ElectricDirichletEntry& entry : sim->bc_handler.electric_dirichlet(sim->domain)) {
            const std::array<int, 4> index = sim->domain.grid.pos_vind_range(entry.row);
            free_edges(index[0], index[1], index[2], index[3]) = 0.0;
        }

        const auto gauss = [&]() {
            const Field3d rho = charge_density(*sim);
            Field3d defect(sim->domain.size(), 1);
            spmv(sim->maxwell.divE, sim->fieldEn, defect);
            defect.data() -= rho.data();
            return defect;
        };
        const Field3d before = gauss();
        sim->prepare_step(1);
        sim->make_step(1);
        check::require(sim->species.at(c.species)->get_total_num_of_particles() == 0,
                       std::string(c.name) + ": the particle is absorbed");
        const Field3d after = gauss();
        const Vector3I size = sim->domain.size();
        int solved = 0;
        for (int i = 1; i < size.x(); ++i) {
            for (int j = 1; j < size.y(); ++j) {
                for (int k = 1; k < size.z(); ++k) {
                    if (free_edges(i, j, k, 0) * free_edges(i - 1, j, k, 0) * free_edges(i, j, k, 1) *
                            free_edges(i, j - 1, k, 1) * free_edges(i, j, k, 2) * free_edges(i, j, k - 1, 2) ==
                        0) {
                        continue;
                    }
                    ++solved;
                    check::near(after(i, j, k, 0) - before(i, j, k, 0), 0, 1e-10,
                                std::string(c.name) + ": no charge left on a solved node");
                }
            }
        }
        check::require(solved > 50, std::string(c.name) + ": solved nodes checked");
        sim->finalize();
    }
}

void external_work() {
    std::unique_ptr<SimulationEccapfim> sim = simulation(settings());
    sim->fieldE_external.data().setConstant(0.07);
    sim->fieldBInit.data().setConstant(0.3);
    sim->species.at("Electrons")->add_particle(Particle({0.69, 1.09, 0.89}, {0.3, -0.2, 0.1}));
    const double initial = energy(*sim);
    sim->prepare_step(1);
    sim->make_step(1);
    const double work =
        sim->dt_ * dot_product_sum(sim->fieldE_external, sim->fieldJ, sim->bc_handler.active_range(sim->domain.grid));
    check::require(std::abs(work) > 1e-6, "external work scenario has zero signal");
    check::near(energy(*sim) - initial, work, 2e-10, "external electric work enters the energy balance");
    sim->finalize();
}

void particle_failure_dump() {
    nlohmann::json config = settings();
    config["Eccapfim"] = {{"failure_dump", true}, {"iteration_log", true}};
    std::unique_ptr<SimulationEccapfim> sim = simulation(config);
    const Particle initial({0.4, 0.6, 0.8}, {0.1, -0.2, 0.3});
    ParticlesArray& electrons = *sim->species.at("Electrons");
    electrons.add_particle(initial);
    // Deliberate nonfinite Lorentz force must stop before accepting any particles.
    sim->fieldBInit.data().setConstant(std::numeric_limits<double>::quiet_NaN());
    sim->prepare_step(7);
    bool failed = false;
    try {
        sim->make_step(7);
    } catch (const algorithmsECCAPFIM::ParticleSolveFailure& error) {
        failed = true;
        check::require(error.details.at("reason") == "nonfinite_iterate", "specific particle failure reason");
        check::require(error.details.at("retries").size() == 1, "failure includes retry history");
    }

    check::require(failed, "nonfinite particle solve was accepted");
    const std::filesystem::path directory = std::filesystem::path("EccapfimFailure/step_7");
    std::ifstream file(directory / "failure.json");
    nlohmann::json report;
    file >> report;
    check::require(report.at("step") == 7 && report.at("field_iteration") == 0, "failure time and field iteration");
    check::require(report.at("species") == "Electrons", "failure species");
    const int cell = report.at("cell");
    check::vector(electrons(cell)[0].coord, initial.coord, 0, "failed solve changed particle position");
    check::vector(electrons(cell)[0].velocity, initial.velocity, 0, "failed solve changed particle velocity");
    Field3d electric(sim->domain.size(), 3);
    read_field_from_file((directory / "electric.backup").string(), electric);
    check::near((electric - sim->fieldEp - sim->fieldE_external).norm(), 0, 0, "failure electric field roundtrip");
    check::require(std::filesystem::file_size(directory / "magnetic.backup") ==
                       3 * sizeof(int) + sim->fieldBInit.capacity() * sizeof(double),
                   "full failure magnetic field file");
    sim->finalize();
}

void restart() {
    nlohmann::json config = settings();
    config["diagnostics"]["outputs"] = nlohmann::json::array({{{"type", "recovery"}, {"interval", 1}}});
    std::unique_ptr<SimulationEccapfim> original = simulation(config);
    original->species.at("Electrons")->add_particle(Particle({2.79, 1.09, 0.89}, {0.3, -0.2, 0.1}));
    original->prepare_step(1);
    original->make_step(1);
    original->make_diagnostic(1);
    check::require(std::filesystem::exists("Recovery/Fields/FieldE.backup"), "actual recovery field file missing");
    config["StartFromTime"] = 1;
    config["StartTimeStep"] = 1;
    config["diagnostics"]["outputs"] = nlohmann::json::array();
    const std::filesystem::path directory = std::filesystem::current_path();
    std::filesystem::create_directories("restart");
    std::filesystem::current_path("restart");   // The existing reader uses ../Recovery.
    std::unique_ptr<SimulationEccapfim> resumed = simulation(config);
    std::filesystem::current_path(directory);
    check::near((resumed->fieldEn - original->fieldEn).norm(), 0, 0, "restart E integer time level");
    original->prepare_step(2);
    original->make_step(2);
    resumed->prepare_step(2);
    resumed->make_step(2);
    check::near((resumed->fieldEn - original->fieldEn).norm(), 0, 2e-13, "restart next electric field");
    check::near((resumed->fieldBn - original->fieldBn).norm(), 0, 2e-13, "restart next magnetic field");
    check::near(energy(*resumed), energy(*original), 2e-13, "restart total energy");
    const ParticlesArray& expected = *original->species.at("Electrons");
    const ParticlesArray& actual = *resumed->species.at("Electrons");
    for (int cell = 0; cell < expected.size(); ++cell) {
        check::require(actual(cell).size() == expected(cell).size(), "restart particle count");
        for (size_t p = 0; p < expected(cell).size(); ++p) {
            check::vector(actual(cell)[p].coord, expected(cell)[p].coord, 1e-13, "restart next position");
            check::vector(actual(cell)[p].velocity, expected(cell)[p].velocity, 1e-13, "restart next velocity");
        }
    }

    original->finalize();
    resumed->finalize();
}

// Newton-Krylov with an inexact iterative mass-matrix preconditioner
// (mass_matrix_max_iterations = 1 makes P nonlinear) and restarted FGMRES.
void newton_krylov_preconditioned_fgmres() {
    for (const bool with_particles : {false, true}) {
        nlohmann::json config = settings();
        config["Dt"] = 3.0;
        config["Eccapfim"] = {
            {"preconditioner", "mass_matrix"}, {"coupled_fields", true},     {"coupled_solver", "newton_krylov"},
            {"mass_matrix_max_iterations", 1}, {"coupled_gmres_restart", 8}, {"coupled_gmres_max", 80},
            {"coupled_atol", 1e-10},           {"coupled_rtol", 1e-10}};
        std::unique_ptr<SimulationEccapfim> sim = simulation(config, with_particles);
        const Vector3I size = sim->domain.size();
        for (int i = 0; i < size.x(); ++i) {
            for (int j = 0; j < size.y(); ++j) {
                for (int k = 0; k < size.z(); ++k) {
                    sim->fieldEn(i, j, k, 1) = 0.02 * std::sin(2 * M_PI * (i - GHOST_CELLS) / 4);
                    sim->fieldBn(i, j, k, 2) = 0.03 * std::cos(2 * M_PI * (i - GHOST_CELLS) / 4);
                }
            }
        }
        algorithmsECCAPFIM::copy_periodic_nodes(sim->fieldEn, sim->domain, sim->bc_handler);
        algorithmsECCAPFIM::copy_periodic_nodes(sim->fieldBn, sim->domain, sim->bc_handler);
        if (with_particles) {
            for (const Vector3R& r : {Vector3R(0.35, 1.1, 0.45), Vector3R(1.5, 2.3, 1.4)}) {
                sim->species.at("Electrons")->add_particle(Particle(r, {0.2, -0.1, 0.05}));
                sim->species.at("Ions")->add_particle(Particle(r, {-0.05, 0.08, -0.02}));
            }
        }

        const double initial_energy = energy(*sim);
        sim->prepare_step(1);
        sim->make_step(1);
        check::require(std::isfinite(sim->nonlinear_residual) && sim->nonlinear_residual < 1e-9,
                       "Newton-Krylov restarted FGMRES converges with 1-iter mass preconditioner");
        check::near(energy(*sim), initial_energy, 2e-9, "Newton-Krylov FGMRES conserves energy");
        sim->finalize();
    }
}

struct FdProbe : SimulationEccapfim {
    using SimulationEccapfim::SimulationEccapfim;

    void start_step() {
        begin_nonlinear_step();
    }

    Vector packed_state() const {
        return pack(fieldE, &fieldB);
    }

    Vector eval_residual(const Vector& state) {
        return coupled_residual(state);
    }

    Vector eval_jv(const Vector& state, const Vector& direction, const Vector& base_residual) {
        return jacobian_vector(state, direction, base_residual);
    }

    int max_sticky_level() const {
        int level = 0;
        for (const StepParticleStates::value_type& entry : kinetic_states_) {
            for (int cell = 0; cell < entry.second.events.capacity(); ++cell) {
                for (const algorithmsECCAPFIM::OrbitBoundaryEvents& ev : entry.second.events(cell)) {
                    level = std::max(level, ev.level);
                }
            }
        }
        return level;
    }
};

// Evaluating a finite-difference Jacobian-vector product must not mutate the
// base orbit trial state or sticky substep levels, so repeated F(x) matches.
void fd_residual_reproducibility() {
    nlohmann::json config = settings();
    config["Dt"] = 2.0;
    config["Eccapfim"] = {{"preconditioner", "mass_matrix"},
                          {"coupled_fields", true},
                          {"coupled_solver", "newton_krylov"},
                          {"particle_iterations", 4},
                          {"inexact_orbits", 0.0}};
    const nlohmann::json species = {
        {"particles", nlohmann::json::array({check::species("Electrons", -1, 1, 0.01, 1)})}};
    char name[] = "eccapfim_invariants";
    char* argv[] = {name};
    FdProbe sim(config, species, 1, argv);
    sim.init();
    sim.species.at("Electrons")->add_particle(Particle({1.49, 2.59, 1.79}, {0.3, -0.2, 0.1}));
    sim.prepare_step(1);
    sim.start_step();

    const Eigen::VectorXd state = sim.packed_state();
    const Eigen::VectorXd first = sim.eval_residual(state);
    const int base_level = sim.max_sticky_level();

    // Large perturbation direction drives orbit halvings during the FD probe.
    Eigen::VectorXd direction = Eigen::VectorXd::Ones(state.size());
    for (int i = 0; i < direction.size(); ++i) {
        direction[i] = std::sin(0.37 * i);
    }
    const Eigen::VectorXd jv = sim.eval_jv(state, direction, first);
    check::require(jv.allFinite(), "FD Jacobian-vector product stays finite");
    check::require(sim.max_sticky_level() == base_level, "FD probe does not mutate sticky orbit level");

    const Eigen::VectorXd second = sim.eval_residual(state);
    check::near((second - first).norm(), 0.0, 1e-15, "F(x) is reproducible before and after FD probe");
    sim.finalize();
}
}   // namespace

int main() {
    return check::run([] {
        coupled_invariants();
        check::scenario("ECCAPFIM checks apparent convergence with resolved orbits", coupled_orbit_accuracy);
        wall_coupled_invariants();
        check::scenario("ECCAPFIM grazing orbit at the cylinder wall", grazing_cylinder_orbit);
        check::scenario("ECCAPFIM cylinder, er0 and damping energy balance", cylinder_er0_damping_balance);
        cold_plasma();
        check::scenario("ECCAPFIM mass matrix sums equal the frozen-orbit response", mass_matrix_response);
        check::scenario("ECCAPFIM mass system: GMRES equals the direct solve",
                        [] { mass_system_solve(Vector3I(6, 5, 7)); });
        check::scenario("ECCAPFIM mass system on a 1 x 1 x 8 column", [] { mass_system_solve(Vector3I(1, 1, 8)); });
        check::scenario("ECCAPFIM mass system with open z walls", [] { mass_system_solve(Vector3I(6, 5, 7), true); });
        maxwell_preconditioners();
        external_work();
        restart();
        particle_failure_dump();
        failure_is_not_a_step();
        check::scenario("ECCAPFIM accept_rtol for unconverged coupled steps", accept_unconverged_step);
        check::scenario("ECCAPFIM Anderson stops on a residual floor", anderson_stall);
        check::scenario("ECCAPFIM absorbed charge leaves the solved nodes", absorbed_charge_leaves_solved_nodes);
        check::scenario("ECCAPFIM Newton-Krylov restarted FGMRES with inexact mass preconditioner",
                        newton_krylov_preconditioned_fgmres);
        check::scenario("ECCAPFIM FD Jacobian probe preserves residual reproducibility", fd_residual_reproducibility);
    });
}
