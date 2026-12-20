#include <algorithm>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <numbers>
#include <random>
#include <sstream>

#include "coupling/gather.h"
#include "diagnostics/DensityMeasurements.h"
#include "io/field_io.h"
#include "simulation/symplectic/simulation_symplectic.h"
#include "simulation/symplectic/whitney_pic.h"
#include "symplectic_reference.h"
#include "test_support.h"

namespace {
constexpr int g = GHOST_CELLS;

Vector3R sample_whitney_electric(const Domain& domain, const Field3d& field, const Vector3R& position) {
    const Vector3R coord = domain.to_cell_coordinates(position);
    const Stencil3D<2> stencil = make_linear_stencil_at(coord, checked_floor_index(coord));
    return gather_whitney_electric(field, stencil);
}

nlohmann::json settings(const Vector3I& cells, const Vector3R& h, double dt) {
    return {{"Scheme", "symplectic"},
            {"Dt", dt},
            {"Dx", h[0]},
            {"Dy", h[1]},
            {"Dz", h[2]},
            {"NumCellsX", cells[0]},
            {"NumCellsY", cells[1]},
            {"NumCellsZ", cells[2]},
            {"StartFromTime", 0},
            {"n0", 1e10},
            {"k_particles_reservation", 0},
            {"diagnostics", {{"outputs", nlohmann::json::array()}}},
            {"Boundary_conditions",
             nlohmann::json::parse(
                 R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])")}};
}

std::unique_ptr<SimulationSymplectic> make_simulation(const nlohmann::json& config, const nlohmann::json& species) {
    char name[] = "symplectic";
    char* argv[] = {name};
    std::unique_ptr<SimulationSymplectic> sim =
        std::make_unique<SimulationSymplectic>(config, nlohmann::json{{"particles", species}}, 1, argv);
    sim->init();
    return sim;
}

// Electrons with q/m = -1 and macro-weight `weight`; the box starts empty.
std::unique_ptr<SimulationSymplectic> make_beam(const Vector3I& cells, const Vector3R& h, double weight,
                                                double dt = 0.1) {
    return make_simulation(settings(cells, h, dt), nlohmann::json::array({check::species("Beam", -1, 1, weight, 1)}));
}

void fill_unique_nodes(const Domain& domain, Field3d& field, double amplitude, double frequency) {
    for (int i = 0; i < field.capacity(); ++i) {
        field[i] = amplitude * std::sin(frequency * i);
    }
    symplectic_reference::fill_periodic_ghosts(domain, field);
}

void clear(ParticlesArray& particles) {
    for (int cell = 0; cell < particles.size(); ++cell) {
        particles(cell).clear();
    }
}

std::vector<Particle> all_particles(const ParticlesArray& particles) {
    std::vector<Particle> result;
    for (int cell = 0; cell < particles.size(); ++cell) {
        result.insert(result.end(), particles(cell).begin(), particles(cell).end());
    }
    return result;
}

double max_abs(const Field3d& field) {
    return field.data().lpNorm<Eigen::Infinity>();
}

Field3d divergence(const SimulationSymplectic& sim, const Field3d& edges) {
    Field3d result(sim.domain.size(), 1);
    spmv(sim.maxwell.divE, edges, result);
    return result;
}

Field3d charge_density(const SimulationSymplectic& sim) {
    return measure_charge_density(sim.species, sim.domain, sim.bc_handler, ShapeType::Linear);
}

double periodic_distance(const Domain& domain, const Vector3R& a, const Vector3R& b) {
    double result = 0;
    for (int d = 0; d < 3; ++d) {
        const double extent = domain.cell_size(d) * domain.num_cells(d);
        const double difference = a[d] - b[d];
        result = std::max(result, std::abs(difference - extent * std::round(difference / extent)));
    }
    return result;
}

// The kinetic flows of one pass, without a kick and without an external field.
bool kinetic_pass(SimulationSymplectic& sim, ParticlesArray& particles, const std::vector<symplectic::AxisFlow>& flows,
                  Field3d& current) {
    return symplectic::advance_particles(particles, sim.magnetic, nullptr, nullptr, 0, flows, sim.bc_handler,
                                         sim.bc_handler.path_policy(), current);
}

std::vector<symplectic::AxisFlow> axis_flows(bool reverse, double dt) {
    if (reverse) {
        return {{2, dt}, {1, dt}, {0, dt}};
    }
    return {{0, dt}, {1, dt}, {2, dt}};
}

// The pass moves particles between buckets: find every expected particle among the
// actual ones, each used once.
void check_same_particles(const Domain& domain, std::vector<Particle> actual, const std::vector<Particle>& expected,
                          double tolerance, const std::string& label) {
    check::require(actual.size() == expected.size(), label + ": population");
    for (const Particle& e : expected) {
        std::vector<Particle>::iterator match = actual.begin();
        for (; match != actual.end(); ++match) {
            if (periodic_distance(domain, match->coord, e.coord) <= tolerance &&
                (match->velocity - e.velocity).norm() <= tolerance) {
                break;
            }
        }
        check::require(match != actual.end(), label + ": trajectory and magnetic path integral");
        actual.erase(match);
    }
}

void check_rebinned(const SimulationSymplectic& sim, const std::string& label) {
    for (const Species::value_type& entry : sim.species) {
        const ParticlesArray& sp = *entry.second;
        for (int cell = 0; cell < sp.size(); ++cell) {
            for (const Particle& p : sp(cell)) {
                check::require(sim.domain.contains(p.coord), label + ": particle wrapped into the box");
                const Vector3I index = sim.domain.storage_cell_index(p.coord);
                check::require(sim.domain.sind(index[0], index[1], index[2]) == cell,
                               label + ": particle rebinned into its final cell");
            }
        }
    }
}

// Advance the bucketed particles and their independent copies, then compare the
// trajectories, the deposit and the local charge continuity of the production flow.
void compare_with_reference(SimulationSymplectic& sim, bool reverse, const std::string& label) {
    const Domain& domain = sim.domain;
    ParticlesArray& beam = *sim.species.at("Beam");
    const double qm = beam.charge() / beam.mass();
    const double qw = beam.charge() * beam.mpw();
    const Field3d density_before = charge_density(sim);

    std::vector<Particle> expected = all_particles(beam);
    Field3d reference = Field3d::Zero(domain.size(), 3);
    Field3d unused = reference;
    for (Particle& particle : expected) {
        for (int step = 0; step < 3; ++step) {
            symplectic_reference::kinetic_flow_reference(domain, particle, reverse ? 2 - step : step, 1., qm, qw,
                                                         unused, sim.magnetic, reference);
        }
    }
    symplectic_reference::fill_periodic_ghosts(domain, reference);

    Field3d current = Field3d::Zero(domain.size(), 3);
    check::require(kinetic_pass(sim, beam, axis_flows(reverse, 1.), current), label + ": admissible paths");
    sim.bc_handler.apply_to_fields(current, FieldType::CURRENT, domain);
    check_same_particles(domain, all_particles(beam), expected, 2e-13, label);
    check::near((current - reference).norm(), 0, 3e-13, label + ": path deposit");
    check_rebinned(sim, label);
    check::near(max_abs(charge_density(sim) - density_before + divergence(sim, current)), 0, 3e-14,
                label + ": local continuity across cells and periodic seams");
}

void add_axis_paths(ParticlesArray& beam, const Vector3R& h, int axis, const std::vector<double>& starts,
                    const std::vector<double>& travels) {
    for (double start : starts) {
        for (double travel : travels) {
            Particle particle(Vector3R(0.31 * h[0], 0.57 * h[1], 0.71 * h[2]), Vector3R(0.13, -0.07, 0.09));
            particle.coord[axis] = start;
            particle.velocity[axis] = travel * h[axis];
            beam.add_particle(particle);
        }
    }
}

void kinetic_flows() {
    for (const Vector3I& cells : {Vector3I(4, 3, 5), Vector3I(1, 2, 3), Vector3I(8, 7, 6)}) {
        const Vector3R h(0.7, 1.1, 0.9);
        std::unique_ptr<SimulationSymplectic> sim = make_beam(cells, h, 0.3);
        const Domain& domain = sim->domain;
        ParticlesArray& beam = *sim->species.at("Beam");
        const Vector3R extent(cells[0] * h[0], cells[1] * h[1], cells[2] * h[2]);

        for (bool reverse : {false, true}) {
            // Without B the velocities are constant: paths of up to exactly one cell
            // start on grid planes, at the seam and at the adjacent machine numbers.
            clear(beam);
            sim->magnetic.setZero();
            for (int axis = 0; axis < 3; ++axis) {
                add_axis_paths(beam, h, axis, {0., h[axis], std::nextafter(h[axis], 2 * h[axis]), 0.37 * h[axis]},
                               {-1., -0.999, 0., 0.999, 1.});
                // The last number below a plane may be binned on either side of it,
                // which leaves no room for a path of exactly one cell.
                add_axis_paths(beam, h, axis, {std::nextafter(h[axis], 0.), std::nextafter(extent[axis], 0.)},
                               {-0.999, 0., 0.999});
            }
            compare_with_reference(*sim, reverse, "one-cell paths");

            // B rotates the velocity between the subflows of one particle.
            clear(beam);
            fill_unique_nodes(domain, sim->magnetic, 0.05, 0.73);
            std::mt19937_64 rng(1729);
            std::uniform_real_distribution<double> unit(0, 1);
            for (int i = 0; i < 400; ++i) {
                Vector3R x;
                Vector3R v;
                for (int d = 0; d < 3; ++d) {
                    x[d] = extent[d] * unit(rng);
                    v[d] = 1.2 * h[d] * (unit(rng) - 0.5);
                }
                beam.add_particle(Particle(x, v));
            }
            compare_with_reference(*sim, reverse, "magnetized paths");
        }

        Field3d electric = Field3d::Zero(domain.size(), 3);
        fill_unique_nodes(domain, electric, 1, 0.73);
        for (const Particle& particle : all_particles(beam)) {
            check::vector(sample_whitney_electric(domain, electric, particle.coord),
                          symplectic_reference::gather_reference(domain, electric, particle.coord, false), 2e-15,
                          "edge gather against tensor-product definition");
        }
    }
}

// Exercise the dispatch boundary and every scalar remainder against the
// independent cell-by-cell integrator, including both plane-crossing signs.
void batch_flows() {
    for (int count : {1, 4, 15, 16, 17, 18, 19, 20, 63, 64, 65}) {
        for (bool reverse : {false, true}) {
            const Vector3R h(0.7, 1.1, 0.9);
            std::unique_ptr<SimulationSymplectic> sim = make_beam({4, 3, 5}, h, 0.003);
            ParticlesArray& beam = *sim->species.at("Beam");
            fill_unique_nodes(sim->domain, sim->magnetic, 0.05, 0.73);
            for (int i = 0; i < count; ++i) {
                const double f = (i + 0.5) / count;
                beam.add_particle(Particle({h[0] * f, h[1] * (1 - f), h[2] * 0.51},
                                           {h[0] * (i % 2 ? 0.6 : -0.6), h[1] * 0.4, -h[2] * 0.55}));
            }
            compare_with_reference(*sim, reverse, "batch population " + std::to_string(count));
        }
    }
}

void displacement_limit() {
    std::unique_ptr<SimulationSymplectic> sim = make_beam({3, 3, 3}, {0.7, 1.1, 0.9}, 0.3);
    ParticlesArray& beam = *sim->species.at("Beam");
    for (int count : {1, 16, 17}) {
        for (int axis = 0; axis < 3; ++axis) {
            for (double travel : {-2.1, 2.1, std::numeric_limits<double>::quiet_NaN()}) {
                clear(beam);
                Particle particle({0.31, 0.41, 0.29}, {0, 0, 0});
                particle.velocity[axis] = travel * sim->domain.cell_size(axis);
                for (int i = 0; i < count; ++i) {
                    beam.add_particle(particle);
                }
                Field3d current = Field3d::Zero(sim->domain.size(), 3);
                check::require(!kinetic_pass(*sim, beam, axis_flows(false, 1.), current),
                               "a path beyond the neighbor cell must be rejected");
                check::vector(all_particles(beam).front().coord, particle.coord, 0, "rejected path must not move");
                check::near(current.norm(), 0, 0, "rejected path must not deposit current");
            }
        }
    }

    // Two flows along one axis, each within a cell, may not end two cells from the bucket.
    for (int count : {1, 16}) {
        for (double travel : {-0.9, 0.9}) {
            clear(beam);
            const double y = travel > 0 ? 2.15 : 1.15;
            for (int i = 0; i < count; ++i) {
                beam.add_particle(Particle({0.31, y, 0.29}, {0, travel * 1.1, 0}));
            }
            Field3d current = Field3d::Zero(sim->domain.size(), 3);
            check::require(!kinetic_pass(*sim, beam, {{1, 1.}, {1, 1.}}, current),
                           "a pass may not leave the bucket neighborhood");
        }
    }
}

bool lexicographic(const Particle& a, const Particle& b) {
    return std::lexicographical_compare(a.coord.data, a.coord.data + 3, b.coord.data, b.coord.data + 3);
}

void periodic_initial_images() {
    nlohmann::json cfg = settings({4, 3, 2}, {0.5, 0.5, 0.5}, 0.25);
    cfg["InitialFieldE"] = {{"cosine_field", {{"mode", {0.5, 0, 0}}, {"amplitude", {0, 1, 0}}}}};
    cfg["InitialFieldB"] = {{"cosine_field", {{"mode", {0.5, 0, 0}}, {"amplitude", {0, 0, 0.1}}}}};
    const std::unique_ptr<SimulationSymplectic> sim = make_simulation(cfg, nlohmann::json::array());
    check::near(sim->electric(g, g, g, 1), 1, 1e-15, "preserve physical initial E samples");
    check::near(sim->electric(g + 2, g, g, 1), 0, 1e-15, "preserve physical initial wave phase");
    for (int step : {0, 1, 2}) {
        if (step) {
            sim->make_step(step);
        }
        for (const Field3d* field : {&sim->electric, &sim->magnetic}) {
            Field3d expected = *field;
            symplectic_reference::fill_periodic_ghosts(sim->domain, expected);
            check::near(max_abs(*field - expected), 0, 2e-15, "periodic images match after initialization and update");
        }
    }
}

nlohmann::json cylinder_settings() {
    nlohmann::json cfg = settings({12, 12, 8}, {0.5, 0.5, 0.5}, 0.25);
    cfg["CylinderDomain"] = {{"radius", 2.5}, {"center", {3.0, 3.0}}};
    cfg["Boundary_conditions"] =
        nlohmann::json::parse(R"([{"open":[{"face":"CYLINDER"},{"face":"ZMIN"},{"face":"ZMAX"}]}])");
    return cfg;
}

void open_wall_paths() {
    const nlohmann::json particles = nlohmann::json::array({check::species("Beam", -1, 2, 0.4, 1)});
    const std::unique_ptr<SimulationSymplectic> sim = make_simulation(cylinder_settings(), particles);
    ParticlesArray& beam = *sim->species.at("Beam");
    // At z=0.02 the forward X-flow hits the cylinder before the Z-flow could
    // reach ZMIN. In reverse order the same particle leaves through ZMIN.
    const Particle corner({5.49, 3.17, 0.02}, {0.4, 0.2, -0.4});
    for (bool reverse : {false, true}) {
        clear(beam);
        beam.step_state.begin_step(0);
        beam.add_particle(corner);
        Field3d current = Field3d::Zero(sim->domain.size(), 3);
        check::require(kinetic_pass(*sim, beam, axis_flows(reverse, 0.125), current), "clipped open path");
        check::equal(beam.get_total_num_of_particles(), int64_t{0}, "remove particle at its first wall hit");
        const Face face = reverse ? Face::ZMIN : Face::CYLINDER;
        check::equal(beam.step_state.boundary.size(), size_t{1}, "record only the first face");
        check::equal(beam.step_state.boundary.at(face).lost_count, 1, "correct face for the split trajectory");
        const int last_axis = reverse ? 0 : 2;
        for (int edge = last_axis; edge < current.capacity(); edge += 3) {
            check::near(current[edge], 0, 0, "later kinetic subflow must not deposit current");
        }
    }

    // Run complete steps with side and end losses and a surviving particle. The
    // independently deposited nodal charge supplies the reference for the interior
    // Ampere/Gauss balance, in the lazy state and after synchronization.
    clear(beam);
    for (const Particle& p :
         {Particle({5.29, 3.98, 1.17}, {0.4, 0.2, -0.4}), Particle({3.2, 2.9, 0.03}, {0.1, 0.2, -0.4}),
          Particle({3.22, 2.94, 3.97}, {0.1, 0.2, 0.4}), Particle({3.31, 3.32, 2.0}, {0.1, 0.2, 0.3})}) {
        beam.add_particle(p);
    }
    const Field3d gauss = sim->gauss_defect();
    sim->prepare_step(1);
    sim->make_step(1);
    check::equal(beam.get_total_num_of_particles(), int64_t{1}, "three particles absorbed");
    for (Face face : {Face::CYLINDER, Face::ZMIN, Face::ZMAX}) {
        check::equal(beam.step_state.boundary.at(face).lost_count, 1, "one particle per absorbing wall");
    }
    check::near(max_abs(sim->gauss_defect() - gauss), 0, 2e-14, "loss and deposition agree on interior Gauss nodes");
    sim->prepare_step(2);
    sim->make_step(2);
    sim->synchronize();
    check::near(max_abs(sim->gauss_defect() - gauss), 0, 2e-14, "pending open flows keep interior Gauss nodes");
    check::near(symplectic::max_magnetic_divergence(sim->domain, sim->magnetic, &sim->bc_handler), 0, 1e-14,
                "div B on solved cells");
}

// Buckets far from the walls take the batched path and buckets near them the clipped
// one: particles that stay away from the walls must move as in a periodic box.
void synchronized_wall_energy() {
    nlohmann::json cfg = cylinder_settings();
    cfg["diagnostics"]["outputs"] = {{{"type", "energy_balance"}, {"interval", 1}}};
    const nlohmann::json particles = nlohmann::json::array({check::species("Beam", -1, 2, 0.4, 1)});
    const std::unique_ptr<SimulationSymplectic> sim = make_simulation(cfg, particles);
    ParticlesArray& beam = *sim->species.at("Beam");
    // Initial energy reference is zero. One particle leaves in each half step.
    beam.add_particle(Particle({3, 3, 3.98}, {0, 0, 0.4}));
    beam.add_particle(Particle({3, 3, 3.93}, {0, 0, 0.4}));
    sim->prepare_step(1);
    sim->make_step(1);
    check::equal(beam.get_total_num_of_particles(), int64_t{1}, "one loss before synchronization");
    sim->synchronize();
    sim->synchronize();
    check::equal(beam.get_total_num_of_particles(), int64_t{0}, "second loss during synchronization");
    sim->make_diagnostic(1);
    sim->finalize();

    std::ifstream table("energy.txt");
    std::string header;
    std::getline(table, header);
    std::istringstream columns(header);
    std::string key;
    std::map<std::string, double> values;
    while (columns >> key) {
        check::require(bool(table >> values[key]), "missing energy column");
    }
    const double lost = beam.step_state.boundary.at(Face::ZMAX).lost_energy;
    check::near(values.at("energyError"), values.at("energyTotal") + lost, 1e-11, "count both wall losses once");
}

void open_interior_matches_periodic() {
    const nlohmann::json particles = nlohmann::json::array({check::species("Beam", -1, 2, 0.4, 1)});
    nlohmann::json periodic_cfg = cylinder_settings();
    periodic_cfg.erase("CylinderDomain");
    periodic_cfg["Boundary_conditions"] = settings({1, 1, 1}, {1, 1, 1}, 1)["Boundary_conditions"];
    const std::unique_ptr<SimulationSymplectic> open = make_simulation(cylinder_settings(), particles);
    const std::unique_ptr<SimulationSymplectic> periodic = make_simulation(periodic_cfg, particles);
    std::mt19937_64 rng(4242);
    std::uniform_real_distribution<double> unit(0, 1);
    for (int i = 0; i < 2000; ++i) {
        const double r = 2 * std::sqrt(unit(rng));
        const double phi = 2 * M_PI * unit(rng);
        const Particle p({3 + r * std::cos(phi), 3 + r * std::sin(phi), 1.5 + unit(rng)},
                         {0.3 * (unit(rng) - 0.5), 0.3 * (unit(rng) - 0.5), 0.3 * (unit(rng) - 0.5)});
        open->species.at("Beam")->add_particle(p);
        periodic->species.at("Beam")->add_particle(p);
    }
    Field3d current[2];
    SimulationSymplectic* runs[2] = {open.get(), periodic.get()};
    for (int run = 0; run < 2; ++run) {
        SimulationSymplectic& sim = *runs[run];
        fill_unique_nodes(sim.domain, sim.magnetic, 0.05, 0.73);
        current[run] = Field3d::Zero(sim.domain.size(), 3);
        for (int pass = 0; pass < 3; ++pass) {
            check::require(kinetic_pass(sim, *sim.species.at("Beam"),
                                        {{2, 0.125}, {1, 0.125}, {0, 0.25}, {1, 0.125}, {2, 0.125}}, current[run]),
                           "interior pass");
        }
    }
    std::vector<Particle> a = all_particles(*open->species.at("Beam"));
    std::vector<Particle> b = all_particles(*periodic->species.at("Beam"));
    std::sort(a.begin(), a.end(), lexicographic);
    std::sort(b.begin(), b.end(), lexicographic);
    check::equal(a.size(), b.size(), "no interior particle reaches a wall");
    for (size_t i = 0; i < a.size(); ++i) {
        check::vector(a[i].coord, b[i].coord, 1e-14, "interior position with open walls");
        check::vector(a[i].velocity, b[i].velocity, 1e-14, "interior velocity with open walls");
    }
    check::near(max_abs(current[0] - current[1]), 0, 1e-14, "interior current with open walls");
}

void coils_and_injection() {
    nlohmann::json cfg = cylinder_settings();
    cfg["ExternalFieldB"] = {{"coils", {{{"z", 2.0}, {"R", 3.0}, {"I", 2.0}}}}};
    nlohmann::json source = check::species("Beam", -1, 1, 1, 16);
    source["distribution"] = nlohmann::json::parse(R"([
      {"type":"injection","dist_space":{"type":"cylinder_z","center":[3,3,2],"radius":0.75,"half_length":0.5},
       "dist_pulse":{"type":"gaussian","mean":[0.15,0,0],"sigma":[0,0,0]},"density":1}
    ])");
    const std::unique_ptr<SimulationSymplectic> sim = make_simulation(cfg, nlohmann::json::array({source}));
    const std::unique_ptr<SimulationSymplectic> control =
        make_simulation(cylinder_settings(), nlohmann::json::array({source}));
    double momentum[2] = {0, 0};
    size_t population[2] = {0, 0};
    for (int run = 0; run < 2; ++run) {
        SimulationSymplectic& s = run == 0 ? *sim : *control;
        check::near(max_abs(s.magnetic), 0, 0, "prescribed coils are separate from initial self field");
        s.prepare_step(1);
        check::require(s.species.at("Beam")->step_state.injection_count > 0, "production injection adds particles");
        s.make_step(1);
        for (const Particle& p : all_particles(*s.species.at("Beam"))) {
            momentum[run] += p.velocity.y();
        }
        population[run] = all_particles(*s.species.at("Beam")).size();
    }
    check::equal(population[0], population[1], "same injected population in both runs");
    check::require(std::abs(momentum[0] - momentum[1]) > 1e-6, "coil field enters the Whitney magnetic path integral");
}

// er0 on ZMIN prescribes the plate Ex/Ey: they stay at the prescribed values
// while B evolves, instead of gaining dt * Er0 every step.
void er0_plate_stays_prescribed() {
    nlohmann::json cfg = cylinder_settings();
    cfg["Boundary_conditions"] = nlohmann::json::parse(R"([{"open":[{"face":"CYLINDER"},{"face":"ZMAX"}]},
        {"er0":{"face":"ZMIN","profile":"cosine","r0":1.25,"width":1.0,"potential_drop":0.1,"mode":"solv"}}])");
    const std::unique_ptr<SimulationSymplectic> sim =
        make_simulation(cfg, nlohmann::json::array({check::species("Beam", -1, 1, 1, 1)}));
    const std::vector<ElectricDirichletEntry>& plate = sim->bc_handler.electric_dirichlet(sim->domain);
    double peak = 0;
    for (const ElectricDirichletEntry& entry : plate) {
        peak = std::max(peak, std::abs(entry.value));
    }
    check::require(peak > 0, "er0 prescribes a nonzero plate field");
    for (int step = 1; step <= 4; ++step) {
        sim->prepare_step(step);
        sim->make_step(step);
    }
    sim->synchronize();
    double error = 0;
    for (const ElectricDirichletEntry& entry : plate) {
        error = std::max(error, std::abs(sim->electric[entry.row] - entry.value));
    }
    check::near(error, 0, 1e-14 * peak, "plate field stays at the prescribed values");
    check::require(max_abs(sim->magnetic) > 0, "the plate field drives B in the volume");
}

// The scheme state with a single macro-particle.
struct State {
    Field3d e, b;
    Particle p;
};

struct Model {
    std::unique_ptr<SimulationSymplectic> sim;

    Model(const Vector3I& cells, const Vector3R& h, double weight, double dt) : sim(make_beam(cells, h, weight, dt)) {
        load({sim->electric, sim->magnetic, Particle(Vector3R(0.37, 0.41, 0.29), Vector3R(0.13, -0.07, 0.09))});
    }

    ParticlesArray& beam() const {
        return *sim->species.at("Beam");
    }

    void load(const State& state) {
        sim->electric = state.e;
        sim->magnetic = state.b;
        clear(beam());
        beam().add_particle(state.p);
    }

    State save() const {
        return {sim->electric, sim->magnetic, all_particles(beam()).front()};
    }

    // One synchronous step.
    void step(double dt) {
        sim->dt_ = dt;
        sim->prepare_step(1);
        sim->make_step(1);
        sim->synchronize();
    }

    double energy() const {
        const Vector3R v = all_particles(beam()).front().velocity;
        return sim->field_energy(sim->electric) + sim->field_energy(sim->magnetic) +
               get_energy_particle(v, beam().mass(), beam().mpw());
    }
};

void exact_subflows() {
    Model model({4, 3, 5}, {0.7, 1.1, 0.9}, 0.3, 0.07);
    SimulationSymplectic& sim = *model.sim;
    const Domain& domain = sim.domain;

    // In the reversed order only H_x moves a particle that starts with v = (vx, 0, 0).
    State state = model.save();
    state.p.velocity = {0.13, 0, 0};
    blas::fill(state.b, 0.6);
    model.load(state);
    Field3d current = Field3d::Zero(domain.size(), 3);
    check::require(kinetic_pass(sim, model.beam(), axis_flows(true, 0.4), current), "admissible path");
    check::vector(model.save().p.velocity,
                  state.p.velocity + Vector3R(0.4 * 0.13, 0, 0).cross(Vector3R(0.6, 0.6, 0.6)) * -1.0, 1e-15,
                  "exact magnetic line integral and Lorentz sign");

    // Discrete curl and Whitney reconstruction commute inside a cell.
    fill_unique_nodes(domain, state.e, 1, 0.73);
    const Field3d curl = sim.maxwell.curlE * state.e;
    const Vector3R x = state.p.coord;
    Vector3R finite_curl(0, 0, 0);
    for (int d = 0; d < 3; ++d) {
        const int a = (d + 1) % 3;
        const int b = (d + 2) % 3;
        Vector3R plus = x;
        Vector3R minus = x;
        plus[a] += 1e-6;
        minus[a] -= 1e-6;
        finite_curl[d] =
            (sample_whitney_electric(domain, state.e, plus)[b] - sample_whitney_electric(domain, state.e, minus)[b]) /
            2e-6;
        plus = x;
        minus = x;
        plus[b] += 1e-6;
        minus[b] -= 1e-6;
        finite_curl[d] -=
            (sample_whitney_electric(domain, state.e, plus)[a] - sample_whitney_electric(domain, state.e, minus)[a]) /
            2e-6;
    }
    check::vector(symplectic_reference::gather_reference(domain, curl, x, true), finite_curl, 5e-10,
                  "Whitney curl compatibility");
    check::near(symplectic::max_magnetic_divergence(domain, curl), 0, 3e-15, "div curl E = 0");

    state.b = curl;
    state.p.velocity = {0.13, -0.07, 0.09};
    model.load(state);
    model.step(0.07);
    model.step(-0.07);
    const State reversed = model.save();
    check::vector(reversed.p.coord, state.p.coord, 1e-14, "time reversal position");
    check::vector(reversed.p.velocity, state.p.velocity, 1e-14, "time reversal velocity");
    check::near((reversed.e - state.e).norm(), 0, 3e-14, "time reversal E");
    check::near((reversed.b - state.b).norm(), 0, 3e-14, "time reversal B");
}

// Between steps the kick and the last flows of a step are pending and done in the pass
// of the next one. Fused passes must reproduce synchronous steps, with a pending state
// that already satisfies continuity and Gauss's law.
void fused_steps(double dt) {
    const auto run = [&](bool synchronous) -> std::unique_ptr<SimulationSymplectic> {
        const Vector3R h(0.7, 1.1, 0.9);
        std::unique_ptr<SimulationSymplectic> sim = make_beam({4, 3, 5}, h, 0.3, dt);
        const Domain& domain = sim->domain;
        // The kick of one step stays well below a cell per step.
        fill_unique_nodes(domain, sim->electric, 0.08 / dt, 0.71);
        sim->magnetic = -1.0 * (sim->maxwell.curlE * sim->electric);
        for (int i = 0; i < sim->magnetic.capacity(); ++i) {
            sim->magnetic[i] += 0.3;
        }
        ParticlesArray& beam = *sim->species.at("Beam");
        std::mt19937_64 rng(4242);
        std::uniform_real_distribution<double> unit(0, 1);
        for (int i = 0; i < 500; ++i) {
            Vector3R x;
            Vector3R v;
            for (int d = 0; d < 3; ++d) {
                x[d] = domain.num_cells(d) * h[d] * unit(rng);
                v[d] = 0.9 * h[d] / dt * (unit(rng) - 0.5);
            }
            beam.add_particle(Particle(x, v));
        }
        const Field3d initial_defect = sim->gauss_defect();
        for (int step = 1; step <= 6; ++step) {
            const Field3d density = charge_density(*sim);
            sim->prepare_step(step);
            sim->make_step(step);
            if (synchronous) {
                sim->synchronize();
            }
            check::near(max_abs((charge_density(*sim) - density) * (1 / dt) + divergence(*sim, beam.currentOnGrid)), 0,
                        1e-12, "continuity of every pass");
            check::near(max_abs(sim->gauss_defect() - initial_defect), 0, 1e-12, "Gauss's law between steps");
            check_rebinned(*sim, "fused steps");
        }
        sim->synchronize();
        return sim;
    };
    const std::unique_ptr<SimulationSymplectic> fused = run(false);
    const std::unique_ptr<SimulationSymplectic> synchronous = run(true);
    check::near(max_abs(fused->electric - synchronous->electric), 0, 1e-12, "fused electric field");
    check::near(max_abs(fused->magnetic - synchronous->magnetic), 0, 1e-12, "fused magnetic field");
    check_same_particles(fused->domain, all_particles(*fused->species.at("Beam")),
                         all_particles(*synchronous->species.at("Beam")), 1e-11, "fused steps");
}

// Uniform cold electron plasma with immobile uniform positive background:
// dE/dt = v, dv/dt = -E, omega_p=1. One periodic cell gives uniform Whitney fields.
double plasma_error(double dt, int steps, bool long_run = false) {
    Model model({1, 1, 1}, {1, 1, 1}, 1, dt);
    State state = model.save();
    state.p.velocity = {0.1, 0, 0};
    model.load(state);
    double maximum = 0;
    for (int i = 0; i < steps; ++i) {
        model.step(dt);
        const double energy = model.energy();
        check::require(std::isfinite(energy), "non-finite cold plasma energy");
        maximum = std::max(maximum, std::abs(energy / 0.005 - 1));
    }
    if (long_run) {
        check::require(maximum < 0.0007, "cold plasma long-time energy envelope");
        std::cout << "cold plasma: " << steps << " steps, max relative energy error=" << maximum << '\n';
    }
    const double t = steps * dt;
    const State last = model.save();
    return std::hypot(last.e(g, g, g, 0) - 0.1 * std::sin(t), last.p.velocity[0] - 0.1 * std::cos(t));
}

// The exactly soluble split stages do not make their composition unconditionally
// stable. In a homogeneous electron plasma the map has trace 2-(omega_p*dt)^2.
void adjacent_floating_point_endpoints() {
    const double infinity = std::numeric_limits<double>::infinity();
    for (int count : {1, 16}) {
        std::unique_ptr<SimulationSymplectic> sim = make_beam({4, 3, 3}, {1, 1, 1}, 0.25);
        ParticlesArray& beam = *sim->species.at("Beam");
        for (double face : {-1.0, 0.0, 1.0, 2.0}) {
            for (double end : {std::nextafter(face, -infinity), face, std::nextafter(face, infinity)}) {
                clear(beam);
                for (int i = 0; i < count; ++i) {
                    beam.add_particle(Particle({0, 0.4, 0.6}, {end, 0, 0}));
                }
                Field3d current = Field3d::Zero(sim->domain.size(), 3);
                const bool accepted = end >= -1 && end < 2;
                check::equal(kinetic_pass(*sim, beam, {{0, 1.}}, current), accepted,
                             "axis cell selection at a representable endpoint");
                check::near(current.data().sum(), accepted ? -count * beam.mpw() * end : 0, 1e-13,
                            "all accepted paths deposit their integrated displacement");
                if (accepted) {
                    check_rebinned(*sim, "endpoint on a cell plane");
                }
            }
        }

        sim = make_beam({6, 3, 3}, {0.1, 1, 1}, 0.25, 0.05);
        for (int j = 0; j < sim->domain.size().y(); ++j) {
            for (int k = 0; k < sim->domain.size().z(); ++k) {
                sim->magnetic(g + 2, j, k, 2) = 0.1;
            }
        }
        symplectic_reference::fill_periodic_ghosts(sim->domain, sim->magnetic);
        ParticlesArray& face_beam = *sim->species.at("Beam");
        for (int i = 0; i < count; ++i) {
            face_beam.add_particle(Particle({0.3, 0.4, 0.6}, {0, 0.1, 0}));
        }
        compare_with_reference(*sim, false, "stationary coordinate at a discontinuous Whitney face");
    }
}

void injection_birth_time() {
    nlohmann::json cfg = cylinder_settings();
    cfg["ExternalFieldB"] = {{"coils", {{{"z", 2.0}, {"R", 3.0}, {"I", 2.0}}}}};
    nlohmann::json source = check::species("Beam", -1, 1, 1, 16);
    source["distribution"] = nlohmann::json::parse(R"([
      {"type":"injection","dist_space":{"type":"cylinder_z","center":[3,3,2],"radius":0.75,"half_length":0.5},
       "dist_pulse":{"type":"gaussian","mean":[0.15,0,0.1],"sigma":[0.05,0.05,0.05]},"density":1}
    ])");
    const std::unique_ptr<SimulationSymplectic> lazy = make_simulation(cfg, nlohmann::json::array({source}));
    const std::unique_ptr<SimulationSymplectic> synced = make_simulation(cfg, nlohmann::json::array({source}));
    for (int timestep = 1; timestep <= 4; ++timestep) {
        lazy->prepare_step(timestep);
        lazy->make_step(timestep);
        synced->synchronize();
        synced->prepare_step(timestep);
        synced->make_step(timestep);
    }
    lazy->synchronize();
    synced->synchronize();
    const std::vector<Particle> expected = all_particles(*synced->species.at("Beam"));
    check::require(expected.size() > 100, "injected population");
    check_same_particles(lazy->domain, all_particles(*lazy->species.at("Beam")), expected, 1e-12,
                         "injected particles start at the step");
    check::near(max_abs(lazy->electric - synced->electric), 0, 1e-13, "same E with injection");
}

void synchronous_diagnostics() {
    const double dt = 0.2;
    const std::filesystem::path original_path = std::filesystem::current_path();
    std::filesystem::create_directory("synchronous_diagnostics");
    std::filesystem::current_path("synchronous_diagnostics");
    const auto make = [&](bool option) -> std::unique_ptr<SimulationSymplectic> {
        const Vector3R h(0.7, 1.1, 0.9);
        nlohmann::json cfg = settings({4, 3, 5}, h, dt);
        if (option) {
            cfg["Symplectic"] = {{"synchronous_diagnostics", true}};
            cfg["diagnostics"]["outputs"] = {{{"type", "energy_balance"}, {"interval", 2}}};
        }
        std::unique_ptr<SimulationSymplectic> sim =
            make_simulation(cfg, nlohmann::json::array({check::species("Beam", -1, 1, 0.3, 1)}));
        fill_unique_nodes(sim->domain, sim->electric, 0.08 / dt, 0.71);
        sim->magnetic = -1.0 * (sim->maxwell.curlE * sim->electric);
        for (int i = 0; i < sim->magnetic.capacity(); ++i) {
            sim->magnetic[i] += 0.3;
        }
        std::mt19937_64 rng(4243);
        std::uniform_real_distribution<double> unit(0, 1);
        for (int i = 0; i < 200; ++i) {
            Vector3R x, v;
            for (int d = 0; d < 3; ++d) {
                x[d] = sim->domain.num_cells(d) * h[d] * unit(rng);
                v[d] = 0.9 * h[d] / dt * (unit(rng) - 0.5);
            }
            sim->species.at("Beam")->add_particle(Particle(x, v));
        }
        return sim;
    };
    const std::unique_ptr<SimulationSymplectic> sim = make(true), reference = make(false);
    for (int step = 1; step <= 5; ++step) {
        for (SimulationSymplectic* s : {sim.get(), reference.get()}) {
            s->prepare_step(step);
            s->make_step(step);
        }
        sim->make_diagnostic(step);
        if (step % 2 == 0) {
            reference->synchronize();
        }
        check_same_particles(sim->domain, all_particles(*sim->species.at("Beam")),
                             all_particles(*reference->species.at("Beam")), 1e-12, "synchronous diagnostics");
        check::near(max_abs(sim->electric - reference->electric), 0, 1e-13, "synchronous diagnostics E");
    }
    sim->finalize();
    std::filesystem::current_path(original_path);
}

void synchronize_losses() {
    const nlohmann::json particles = nlohmann::json::array({check::species("Beam", -1, 2, 0.4, 1)});
    const std::unique_ptr<SimulationSymplectic> sim = make_simulation(cylinder_settings(), particles);
    ParticlesArray& beam = *sim->species.at("Beam");
    clear(beam);
    beam.add_particle(Particle({3.1, 3.2, 0.08}, {0.1, 0.1, -0.4}));
    const double kinetic = beam.get_kinetic_energy();
    Diagnostics before(sim->species);
    sim->diagnostic_values(before);
    sim->prepare_step(1);
    sim->make_step(1);
    check::equal(beam.get_total_num_of_particles(), int64_t{1}, "particle survives the step");
    sim->synchronize();
    check::equal(beam.get_total_num_of_particles(), int64_t{0}, "particle absorbed in synchronize");
    Diagnostics after(sim->species);
    sim->diagnostic_values(after);
    check::near(after.values.at("energyError") - before.values.at("energyError"), 0, 1e-2 * kinetic,
                "synchronize counts its wall losses");
}

// Buckets far from the walls take the batched path and buckets near them the clipped
// one: particles that stay away from the walls must move as in a periodic box.
void plasma_stability_limit() {
    for (double dt : {1.5, 1.9, 2.1}) {
        Model model({1, 1, 1}, {10, 10, 10}, 1, dt);
        State state = model.save();
        state.p.velocity = {1e-8, 0, 0};
        model.load(state);
        double maximum = 0;
        for (int i = 0; i < 25; ++i) {
            model.step(dt);
            const double ratio = model.energy() / 5e-17;
            check::require(std::isfinite(ratio), "non-finite plasma stability experiment");
            maximum = std::max(maximum, ratio);
        }
        if (dt < 2) {
            check::require(maximum < 1.01, "resolved stable plasma map at 1 < omega_p*dt < 2");
        } else {
            check::require(maximum > 1e10, "plasma map must expose instability beyond omega_p*dt=2");
        }
        std::cout << "omega_p*dt=" << dt << ": maximum H/H0=" << maximum << '\n';
    }
}

double vacuum_error(double dt, int steps) {
    std::unique_ptr<SimulationSymplectic> sim = make_beam({8, 1, 1}, {0.7, 1.1, 0.9}, 1, dt);
    for (int i = 0; i < 8; ++i) {
        sim->electric(i + g, g, g, 1) = std::cos(2 * std::numbers::pi * i / 8);
    }
    symplectic_reference::fill_periodic_ghosts(sim->domain, sim->electric);
    const Field3d initial = sim->electric;
    const Field3d curl = sim->maxwell.curlE * initial;
    for (int i = 1; i <= steps; ++i) {
        sim->make_step(i);
    }
    const double omega = 2 * std::sin(std::numbers::pi / 8) / 0.7;
    const double t = steps * dt;
    return (sim->electric - std::cos(omega * t) * initial).norm() +
           (sim->magnetic + std::sin(omega * t) / omega * curl).norm();
}

// Independent noncanonical Poisson-map check, including particle-field blocks.
// z=(E,B,x,v), H=(sum E^2+B^2 + w*m*v^2)/2, m=1, q=-1, w=0.2.
// A symplectic splitting must satisfy DF J(z) DF^T = J(F(z)) on div B=0.
void poisson_map(double dt) {
    constexpr int nf = 24;
    constexpr int nx = 48;
    constexpr int nv = 51;
    constexpr int total = 54;
    Model model({2, 2, 2}, {0.7, 0.9, 1.1}, 0.2, dt);
    const SimulationSymplectic& sim = *model.sim;
    const Domain& domain = sim.domain;

    State initial = model.save();
    fill_unique_nodes(domain, initial.e, 0.03, 0.71);
    initial.b = -1.0 * (sim.maxwell.curlE * initial.e);
    for (int i = 0; i < initial.b.capacity(); ++i) {
        initial.b[i] += 0.13;
    }

    const auto pack = [&](const State& state) -> Eigen::VectorXd {
        Eigen::VectorXd z(total);
        int r = 0;
        for (int i = g; i < g + 2; ++i) {
            for (int j = g; j < g + 2; ++j) {
                for (int k = g; k < g + 2; ++k) {
                    for (int d = 0; d < 3; ++d, ++r) {
                        z[r] = state.e(i, j, k, d);
                        z[nf + r] = state.b(i, j, k, d);
                    }
                }
            }
        }
        for (int d = 0; d < 3; ++d) {
            z[nx + d] = state.p.coord[d];
            z[nv + d] = state.p.velocity[d];
        }
        return z;
    };
    const auto unpack = [&](const Eigen::VectorXd& z) -> State {
        State state{Field3d::Zero(domain.size(), 3), Field3d::Zero(domain.size(), 3), initial.p};
        int r = 0;
        for (int i = g; i < g + 2; ++i) {
            for (int j = g; j < g + 2; ++j) {
                for (int k = g; k < g + 2; ++k) {
                    for (int d = 0; d < 3; ++d, ++r) {
                        state.e(i, j, k, d) = z[r];
                        state.b(i, j, k, d) = z[nf + r];
                    }
                }
            }
        }
        for (int d = 0; d < 3; ++d) {
            state.p.coord[d] = z[nx + d];
            state.p.velocity[d] = z[nv + d];
        }
        symplectic_reference::fill_periodic_ghosts(domain, state.e);
        symplectic_reference::fill_periodic_ghosts(domain, state.b);
        return state;
    };
    const auto advance = [&](const State& state) -> State {
        model.load(state);
        model.step(dt);
        return model.save();
    };
    const auto bracket = [&](const State& state) -> Eigen::MatrixXd {
        Eigen::MatrixXd J = Eigen::MatrixXd::Zero(total, total);
        for (int r = 0; r < nf; ++r) {
            Eigen::VectorXd basis = Eigen::VectorXd::Zero(total);
            basis[r] = 1;
            State unit = unpack(basis);
            unit.b = -1.0 * (sim.maxwell.curlE * unit.e);
            const Eigen::VectorXd column = pack(unit);
            for (int t = 0; t < nf; ++t) {
                J(nf + t, r) = column[nf + t];
                J(r, nf + t) = -column[nf + t];
            }
            const Vector3R w = sample_whitney_electric(domain, unit.e, state.p.coord);
            for (int d = 0; d < 3; ++d) {
                J(nv + d, r) = -w[d];
                J(r, nv + d) = w[d];
            }
        }
        for (int d = 0; d < 3; ++d) {
            J(nx + d, nv + d) = 5;
            J(nv + d, nx + d) = -5;
        }
        const Vector3R b = symplectic_reference::gather_reference(domain, state.b, state.p.coord, true);
        for (int d = 0; d < 3; ++d) {
            const int a = (d + 1) % 3;
            const int c = (d + 2) % 3;
            J(nv + a, nv + c) = -5 * b[d];
            J(nv + c, nv + a) = 5 * b[d];
        }
        return J;
    };

    const Eigen::VectorXd z = pack(initial);
    Eigen::MatrixXd derivative(total, total);
    constexpr double epsilon = 1e-6;
    for (int r = 0; r < total; ++r) {
        Eigen::VectorXd plus = z;
        Eigen::VectorXd minus = z;
        plus[r] += epsilon;
        minus[r] -= epsilon;
        derivative.col(r) = (pack(advance(unpack(plus))) - pack(advance(unpack(minus)))) / (2 * epsilon);
    }
    const Eigen::MatrixXd defect = derivative * bracket(initial) * derivative.transpose() - bracket(advance(initial));
    check::near(defect.cwiseAbs().maxCoeff(), 0, 3e-8, "full particle-field noncanonical Poisson map");
    std::cout << "Poisson-map maximum defect=" << defect.cwiseAbs().maxCoeff() << '\n';
}

void convergence() {
    const double p1 = plasma_error(0.1, 10);
    const double p2 = plasma_error(0.05, 20);
    const double p3 = plasma_error(0.025, 40);
    const double v1 = vacuum_error(0.1, 10);
    const double v2 = vacuum_error(0.05, 20);
    check::require(p1 / p2 > 3.9 && p1 / p2 < 4.1 && p2 / p3 > 3.9 && p2 / p3 < 4.1,
                   "second-order convergence of cold plasma frequency and phase");
    check::require(v1 / v2 > 3.9 && v1 / v2 < 4.1, "second-order vacuum Maxwell wave");
    std::cout << "convergence ratios: plasma=" << p1 / p2 << ", vacuum=" << v1 / v2 << '\n';
    plasma_error(0.05, 20000, true);
}

void parallel_deposits() {
    const int original_threads = omp_get_max_threads();
    const auto run = [&](int threads) -> std::unique_ptr<SimulationSymplectic> {
        // The Yee operators are partitioned for the thread count of their construction.
        omp_set_num_threads(threads);
        std::unique_ptr<SimulationSymplectic> sim = make_simulation(
            settings({24, 3, 3}, {1, 1, 1}, 0.1),
            nlohmann::json::array({check::species("Beam", -1, 1, 1, 512), check::species("Ions", 1, 25, 1, 512),
                                   check::species("Gas", 0, 2, 1, 512)}));
        std::mt19937_64 rng(71231);
        std::uniform_real_distribution<double> unit(0, 1);
        for (const std::string name : {"Beam", "Ions", "Gas"}) {
            ParticlesArray& sp = *sim->species.at(name);
            const int count = sp.is_neutral() ? 5000 : 10000;
            for (int i = 0; i < count; ++i) {
                Vector3R x(24 * unit(rng), 3 * unit(rng), 3 * unit(rng));
                Vector3R v(0.2 * (unit(rng) - 0.5), 0.2 * (unit(rng) - 0.5), 0.2 * (unit(rng) - 0.5));
                if (i % 31 == 0) {
                    x[0] = 23.999;
                    v[0] = 0.1;
                }
                // Neutral crosses the periodic seam without depositing current.
                if (sp.is_neutral() && i == 0) {
                    x = {23.99, 1.2, 0.4};
                    v = {1, 0, 0};
                }
                sp.add_particle(Particle(x, v));
            }
        }

        const Field3d initial_defect = sim->gauss_defect();
        Field3d old_density = charge_density(*sim);
        Field3d current(sim->domain.size(), 3);
        for (int step = 1; step <= 3; ++step) {
            sim->prepare_step(step);
            sim->make_step(step);
            check::near(sim->species.at("Gas")->currentOnGrid.norm(), 0, 0, "neutral species must not deposit current");
            const Field3d density = charge_density(*sim);
            sim->collect_current(current);
            check::near(max_abs((density - old_density) * (1 / 0.1) + divergence(*sim, current)), 0, 3e-13,
                        "parallel local charge continuity");
            check::near(max_abs(sim->gauss_defect() - initial_defect), 0, 3e-13, "parallel Gauss preservation");
            old_density = density;
        }
        return sim;
    };

    const std::unique_ptr<SimulationSymplectic> serial = run(1);
    const std::unique_ptr<SimulationSymplectic> parallel = run(4);
    check::near((serial->electric - parallel->electric).norm(), 0, 2e-13, "thread-count electric agreement");
    check::near((serial->magnetic - parallel->magnetic).norm(), 0, 2e-13, "thread-count magnetic agreement");
    for (const Species::value_type& entry : serial->species) {
        const ParticlesArray& sa = *entry.second;
        const ParticlesArray& sb = *parallel->species.at(entry.first);
        check::near((sa.currentOnGrid - sb.currentOnGrid).norm(), 0, 2e-13, "thread-count current agreement");
        for (int cell = 0; cell < sa.size(); ++cell) {
            // The order inside a bucket depends on the thread schedule.
            std::vector<Particle> a = sa(cell), b = sb(cell);
            check::require(a.size() == b.size(), "thread-count bucket population");
            std::sort(a.begin(), a.end(), lexicographic);
            std::sort(b.begin(), b.end(), lexicographic);
            for (size_t i = 0; i < a.size(); ++i) {
                check::vector(a[i].coord, b[i].coord, 3e-14, "thread-count position");
                check::vector(a[i].velocity, b[i].velocity, 3e-14, "thread-count velocity");
                if (sa.is_neutral() && a[i].velocity[0] == 1) {
                    check::vector(a[i].coord, {0.29, 1.2, 0.4}, 2e-14, "neutral periodic rebin");
                }
            }
        }
    }
    omp_set_num_threads(original_threads);
}

void simulation() {
    nlohmann::json cfg = settings({3, 3, 3}, {1, 1, 1}, 0.1);
    const double restart_tolerance = 1e-14;
    cfg["diagnostics"]["outputs"] = {{{"type", "energy_balance"}, {"interval", 1}},
                                     {{"type", "recovery"}, {"interval", 1}}};
    const nlohmann::json particles =
        nlohmann::json::array({check::species("Beam", -1, 1, 1, 1), check::species("Gas", 0, 2, 1, 1)});
    std::unique_ptr<SimulationSymplectic> owner = make_simulation(cfg, particles);
    SimulationSymplectic& sim = *owner;
    for (const Species::value_type& entry : sim.species) {
        check::near(entry.second->currentOnGrid.norm(), 0, 0, "step-zero current must be initialized");
    }

    // A coordinate just below the box rounds to its excluded upper bound.
    check::require(sim.domain.contains(sim.bc_handler.wrap_periodic({-1e-17, 1.5, 3 - 1e-17}, sim.domain)),
                   "periodic wrap must return a position inside the box");

    ParticlesArray& beam = *sim.species.at("Beam");
    beam.add_particle(Particle({2.99, 0.8, 1.2}, {0.4, -0.1, 0.03}));
    ParticlesArray& gas = *sim.species.at("Gas");
    gas.add_particle(Particle({0.02, 1.2, 0.6}, {-1, 0.03, 0.02}));
    const Field3d rho_old = charge_density(sim);
    const Field3d defect_old = sim.gauss_defect();
    sim.prepare_step(1);
    sim.make_step(1);
    check::near(max_abs((charge_density(sim) - rho_old) * (1 / 0.1) + divergence(sim, beam.currentOnGrid)), 0, 2e-14,
                "complete Simulation step charge continuity");
    check::near(max_abs(sim.gauss_defect() - defect_old), 0, 3e-15, "Gauss defect preserved");
    check::near(symplectic::max_magnetic_divergence(sim.domain, sim.magnetic), 0, 1e-15, "div B preserved");
    for (const Particle& p : all_particles(gas)) {
        check::vector(p.coord, {2.92, 1.203, 0.602}, 1e-14, "neutral periodic drift");
        check::vector(p.velocity, {-1, 0.03, 0.02}, 0, "neutral velocity");
    }
    check_rebinned(sim, "complete step");

    sim.make_diagnostic(0);
    sim.make_diagnostic(1);
    sim.finalize();
    sim.finalize();
    std::ifstream table("energy.txt");
    std::string header;
    std::string row;
    std::getline(table, header);
    check::require(header.find("gaussDrift") != std::string::npos && header.find("energyError") != std::string::npos,
                   "symplectic energy output missing structural diagnostics");
    int rows = 0;
    while (std::getline(table, row)) {
        if (!row.empty()) {
            ++rows;
        }
    }
    check::require(rows == 2, "energy output step zero and step one");

    // Compare the pending state continued in memory with an
    // actual disk restart, including a charged particle that crossed the seam.
    sim.prepare_step(2);
    sim.make_step(2);
    const std::filesystem::path original_path = std::filesystem::current_path();
    std::filesystem::create_directory("restart");
    std::filesystem::current_path("restart");
    nlohmann::json restart_cfg = cfg;
    restart_cfg["StartFromTime"] = 0.1;
    restart_cfg["StartTimeStep"] = 1;
    restart_cfg["diagnostics"]["outputs"] = nlohmann::json::array();
    std::unique_ptr<SimulationSymplectic> restart = make_simulation(restart_cfg, particles);
    restart->prepare_step(2);
    restart->make_step(2);
    check::near((restart->electric - sim.electric).norm(), 0, restart_tolerance, "restart electric field");
    check::near((restart->magnetic - sim.magnetic).norm(), 0, restart_tolerance, "restart magnetic field");
    for (const Species::value_type& entry : sim.species) {
        const std::vector<Particle> continued = all_particles(*entry.second);
        const std::vector<Particle> restored = all_particles(*restart->species.at(entry.first));
        check::require(continued.size() == restored.size(), "restart population");
        for (size_t p = 0; p < continued.size(); ++p) {
            check::vector(restored[p].coord, continued[p].coord, restart_tolerance, "restart position");
            check::vector(restored[p].velocity, continued[p].velocity, restart_tolerance, "restart velocity");
        }
    }
    restart->make_diagnostic(0);
    restart->finalize();
    std::filesystem::current_path(original_path);

    // Restore a checkpoint with a damaged halo and verify the physical
    // owner's value wins. Its owner and all other field data stay unchanged.
    std::filesystem::current_path("restart");
    Field3d checkpoint_e(sim.domain.size(), 3);
    const std::filesystem::path saved_e = "../Recovery/Fields/FieldE.backup";
    read_field_from_file(saved_e, checkpoint_e);
    checkpoint_e(0, g, g, 0) += 10;
    write_field_to_file(saved_e, checkpoint_e);
    const std::unique_ptr<SimulationSymplectic> repaired = make_simulation(restart_cfg, particles);
    check::near(repaired->electric(0, g, g, 0), repaired->electric(sim.domain.num_cells(0), g, g, 0), 0,
                "restart reconstructs ghost fields from physical owners");

    const auto reject_restart = [&particles](const nlohmann::json& restart_config,
                                             const std::string& expected) -> void {
        try {
            make_simulation(restart_config, particles);
        } catch (const std::exception& error) {
            check::require(std::string(error.what()).find(expected) != std::string::npos, error.what());
            return;
        }
        throw std::runtime_error("invalid restart was accepted: " + expected);
    };
    nlohmann::json wrong_step = restart_cfg;
    wrong_step["StartTimeStep"] = 2;
    reject_restart(wrong_step, "checkpoint step");

    const std::filesystem::path directory = "../Recovery/Particles";
    const std::filesystem::path saved_beam = directory / "Beam.backup";
    const std::filesystem::path backup = directory / "Beam.saved";
    const std::filesystem::path manifest = "../Recovery/checkpoint.json";
    const nlohmann::json checkpoint = nlohmann::json::parse(std::ifstream(manifest));
    check::near(checkpoint.at("pending_dt").get<double>(), 0.1, 0, "lazy checkpoint");
    std::filesystem::rename(saved_beam, backup);
    std::filesystem::copy_file(directory / "Gas.backup", saved_beam);
    reject_restart(restart_cfg, "particle header");
    std::filesystem::remove(saved_beam);
    std::filesystem::rename(backup, saved_beam);
    std::filesystem::current_path(original_path);

    // Checkpoint after synchronize() must not repeat the last half step.
    const std::unique_ptr<SimulationSymplectic> synced = make_simulation(cfg, particles);
    synced->species.at("Beam")->add_particle(Particle({1.2, 0.8, 1.2}, {0.4, -0.1, 0.03}));
    synced->prepare_step(1);
    synced->make_step(1);
    synced->synchronize();
    synced->make_diagnostic(1);
    std::filesystem::current_path("restart");
    const std::unique_ptr<SimulationSymplectic> resumed = make_simulation(restart_cfg, particles);
    std::filesystem::current_path(original_path);
    for (SimulationSymplectic* run : {synced.get(), resumed.get()}) {
        run->prepare_step(2);
        run->make_step(2);
    }
    check::near((resumed->electric - synced->electric).norm(), 0, restart_tolerance, "synchronous restart field");
    check_same_particles(synced->domain, all_particles(*resumed->species.at("Beam")),
                         all_particles(*synced->species.at("Beam")), restart_tolerance,
                         "synchronous restart particles");

    for (int variant = 0; variant < 8; ++variant) {
        nlohmann::json bad = cfg;
        if (variant == 0) {
            bad["Dt"] = 1;
        }
        if (variant == 1) {
            bad["Boundary_conditions"] = nlohmann::json::array();
        }
        if (variant == 2) {
            bad["Collider"] = "Coulomb";
        }
        if (variant == 3) {
            bad["DampingType"] = "CircleXY";
        }
        if (variant == 4) {
            bad["ExternalFieldB"] = {1, 2, 3};
        }
        if (variant == 5) {
            bad["Symplectic"] = {{"order", 4}};
        }
        if (variant == 6) {
            bad["Dt"] = std::numeric_limits<double>::quiet_NaN();
        }
        if (variant == 7) {
            bad["Symplectic"] = {{"initial_magnetic", {0, 0, std::numeric_limits<double>::infinity()}}};
        }
        bool rejected = false;
        try {
            make_simulation(bad, particles);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        check::require(rejected, "unsupported symplectic configuration accepted");
    }
}
}   // namespace

int main() {
    return check::run([] {
        kinetic_flows();
        batch_flows();
        displacement_limit();
        periodic_initial_images();
        open_wall_paths();
        synchronized_wall_energy();
        open_interior_matches_periodic();
        coils_and_injection();
        er0_plate_stays_prescribed();
        exact_subflows();
        fused_steps(0.2);
        poisson_map(0.04);
        convergence();
        adjacent_floating_point_endpoints();
        injection_birth_time();
        synchronous_diagnostics();
        synchronize_losses();
        plasma_stability_limit();
        simulation();
        parallel_deposits();
    });
}
