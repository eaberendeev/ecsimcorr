#include <limits>
#include <type_traits>

#include "coupling/current.h"
#include "diagnostics/DensityMeasurements.h"
#include "diagnostics/Diagnostic.h"
#include "diagnostics/EnergyMeasurements.h"
#include "simulation/ecsim/simulation_ecsim.h"
#include "simulation/ecsim_corr/algorithms_ecsim_corr.h"
#include "simulation/ecsim_corr/simulation_ecsim_corr.h"
#include "simulation/ecsim_corr/split_local_correction.h"
#include "test_support.h"

static_assert(std::is_abstract_v<SimulationEcsimBase>);
static_assert(!std::is_base_of_v<SimulationEcsim, SimulationEcsimCorr>);
static_assert(!std::is_base_of_v<SimulationEcsimCorr, SimulationEcsim>);

// A borrowed domain must never bind to a temporary owner.
static_assert(!std::is_constructible_v<ParticlesArray, const nlohmann::json&, Domain&&>);
static_assert(!std::is_constructible_v<ParticlesArray, const nlohmann::json&, const Domain&&>);
// Species borrow Simulation::domain; the owner must keep its address throughout their lifetime.
static_assert(!std::is_copy_constructible_v<Simulation>);
static_assert(!std::is_move_constructible_v<Simulation>);

nlohmann::json settings(const std::string& scheme) {
    return {{"Scheme", scheme},
            {"Dt", 0.25},
            {"NumCellsX", 4},
            {"NumCellsY", 4},
            {"NumCellsZ", 4},
            {"Dx", 1},
            {"Dy", 1},
            {"Dz", 1},
            {"StartFromTime", 0},
            {"n0", 1e10},
            {"k_particles_reservation", 0},
            {"Collisions", nlohmann::json::array()},
            {"diagnostics", {{"outputs", nlohmann::json::array()}}},
            {"Boundary_conditions",
             nlohmann::json::parse(
                 R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])")}};
}

void verify_one_particle_in_its_cell(const ParticlesArray& species, const Vector3R& position, const Vector3R& velocity,
                                     const std::string& message) {
    check::equal(species.get_total_num_of_particles(), 1, message + ": particle count");
    const auto& domain = species.get_domain();
    const auto expected_cell = domain.storage_cell_index(position);
    const int expected_index = domain.sind(expected_cell.x(), expected_cell.y(), expected_cell.z());
    for (int cell = 0; cell < species.size(); ++cell) {
        for (const auto& particle : species(cell)) {
            check::equal(cell, expected_index, message + ": particle storage follows its coordinate");
            check::vector(particle.coord, position, 0, message + ": position");
            check::vector(particle.velocity, velocity, 0, message + ": velocity");
        }
    }
}

void full_steps_drift_neutrals_once_with_disabled_reactions(const std::string& scheme, int channel_count) {
    auto config = settings(scheme);
    for (int channel = 0; channel < channel_count; ++channel) {
        config["Collisions"].push_back({{"type", "neutral_ionization"},
                                        {"charged_species", channel == 0 ? "Projectile" : "Countercharge"},
                                        {"neutral_species", "Gas"},
                                        {"electron_product", "SecondaryElectrons"},
                                        {"ion_product", "ProductIons"},
                                        {"scheme", "physical_only"},
                                        {"electron_ionization", false},
                                        {"proton_ionization", false},
                                        {"proton_charge_exchange", false}});
    }
    const auto particles =
        nlohmann::json{{"particles", nlohmann::json::array({check::species("Gas", 0, 1837, 1, 1),
                                                            check::species("Projectile", -1, 1, 1, 1),
                                                            check::species("Countercharge", 1, 1836, 1, 1),
                                                            check::species("SecondaryElectrons", -1, 1, 1, 1),
                                                            check::species("ProductIons", 1, 1836, 1, 1)})}};
    char program[] = "neutral_full_steps";
    char* argv[] = {program};
    auto simulation = build_simulation(config, particles, 1, argv);
    simulation->init();
    check::equal(simulation->collision_manager.enabled(), channel_count > 0,
                 "configured neutral channels enable the collision stage");
    auto& gas = *simulation->species.at("Gas");
    auto& projectile = *simulation->species.at("Projectile");
    auto& countercharge = *simulation->species.at("Countercharge");
    auto& ecsim = dynamic_cast<SimulationEcsimBase&>(*simulation);
    // The stationary opposite charges cancel rho and J exactly. After the
    // first periodic crossing Gas shares their cell, exercising both disabled
    // charged-neutral reaction loops without electromagnetic acceleration.
    const Vector3R charged_position(0.5, 1.5, 1.5), stationary(0, 0, 0);
    projectile.add_particle(Particle(charged_position, stationary));
    countercharge.add_particle(Particle(charged_position, stationary));
    const Vector3R start(3.9375, 0.9375, 1.5), velocity(0.5, 0.25, -0.125);
    gas.add_particle(Particle(start, velocity));
    // Dyadic positions, dt and velocities make r_n=r_0+n*dt*v exact.
    // One step crosses both the physical XMAX face and an interior Y cell face;
    // each displacement is smaller than one cell, as update_cells requires.
    for (int step = 1; step <= 4; ++step) {
        Vector3R expected = start + step * simulation->dt_ * velocity;
        for (int axis = 0; axis < 3; ++axis) {
            const double lower = simulation->domain.geom.box_min[axis];
            const double length = simulation->domain.geom.box_max[axis] - lower;
            expected[axis] -= length * std::floor((expected[axis] - lower) / length);
        }
        const std::string label = "step " + std::to_string(step);
        simulation->prepare_step(step);
        simulation->make_step(step);
        verify_one_particle_in_its_cell(gas, expected, velocity, label + " after the scheme step");
        const auto gas_cell = simulation->domain.storage_cell_index(expected);
        const int cell = simulation->domain.sind(gas_cell.x(), gas_cell.y(), gas_cell.z());
        check::equal(projectile(cell).size(), size_t{1}, label + ": gas shares the electron projectile cell");
        check::equal(countercharge(cell).size(), size_t{1}, label + ": gas shares the ion projectile cell");

        simulation->collision_step(step);
        verify_one_particle_in_its_cell(gas, expected, velocity, label + " after the collision stage");
        verify_one_particle_in_its_cell(projectile, charged_position, stationary, label + " electron projectile");
        verify_one_particle_in_its_cell(countercharge, charged_position, stationary, label + " ion projectile");
        for (const std::string product : {"SecondaryElectrons", "ProductIons"}) {
            check::equal(simulation->species.at(product)->get_total_num_of_particles(), 0,
                         label + ": disabled reactions produced " + product);
        }
        const auto charge = measure_charge_density(simulation->species, simulation->domain, simulation->bc_handler,
                                                   simulation->diagnostic_density_shape());
        check::near(charge.norm(), 0, 0, label + ": neutral number density does not contribute to electric charge");
        check::near(gas.currentOnGrid.norm(), 0, 0, label + ": neutral drift produces no electric current");
        check::near(ecsim.fieldJp.norm(), 0, 0, label + ": stationary charges and gas produce no predictor current");
        if (scheme == "ecsim_corr") {
            const auto& corr = dynamic_cast<const SimulationEcsimCorr&>(*simulation);
            check::near(corr.fieldJe.norm(), 0, 0,
                        label + ": stationary charges and gas produce no correction current");
        }
    }
    simulation->finalize();
}

// Each check below receives one initialized calculation. Resetting step events,
// moving particles and reading diagnostics remain explicit, in production order.
void verify_neutral_transport_and_zero_electric_charge(Simulation& simulation, ParticlesArray& gas) {
    const Vector3R start(3.95, 1.4, 1.6), velocity(0.4, 0.08, -0.04);
    gas.add_particle(Particle(start, velocity));
    gas.step_state.kinetic_energy_before_step = gas.get_kinetic_energy();
    const auto charge = measure_charge_density(simulation.species, simulation.domain, simulation.bc_handler,
                                               simulation.diagnostic_density_shape());
    check::near(charge.norm(), 0, 0, "neutral number density leaked into electric charge");

    simulation.prepare_step(1);
    simulation.make_step(1);
    check::require(gas.get_total_num_of_particles() == 1, "neutral lost on a periodic face");
    // dt=0.25, domain length=4: x=3.95+0.4*dt wraps to 0.05.
    for (int cell = 0; cell < gas.size(); ++cell) {
        for (const Particle& particle : gas(cell)) {
            check::vector(particle.coord, Vector3R(0.05, 1.42, 1.59), 1e-13, "neutral drift and periodic wrap");
            check::vector(particle.velocity, velocity, 0, "neutral accelerated by electromagnetic fields");
        }
    }
}

void verify_filtered_current_work_sign(SimulationEcsimBase& simulation, Diagnostics& diagnostic) {
    // Synthetic energy accounting: this tests the balance convention, not the
    // physical energy of a charged particle absorbed by an open wall.
    const double dt = 0.25;
    const double kinetic_before = 2, kinetic_after = 3;
    const double lost_energy = 0.5, injected_energy = 0.25;
    const double external_power = 0.2, damping_energy = 0, filtered_current_power = 0.4;
    const EnergyFields fields{simulation.fieldE,          simulation.fieldEn, simulation.fieldEp,
                              simulation.fieldB,          simulation.fieldBn, simulation.fieldBInit,
                              simulation.fieldE_external, simulation.fieldJp};
    measure_field_energy_and_conservation(
        diagnostic, fields, simulation.bc_handler.active_range(simulation.domain.grid), dt, kinetic_before,
        kinetic_after, lost_energy, injected_energy, external_power, damping_energy, filtered_current_power);
    check::near(diagnostic.values.at("energyResidualRaw") - diagnostic.values.at("energyResidualDiscrete"), 0.1, 1e-14,
                "raw/discrete residual differs by dt times filtered-current work");
    check::near(diagnostic.values.at("energyConserve"), std::abs(diagnostic.values.at("energyResidualDiscrete")), 0,
                "legacy residual remains absolute discrete residual");
}

void verify_diagnostic_reads_preserve_step_events(SimulationEcsimBase& simulation, Diagnostics& diagnostic,
                                                  const ParticlesArray& gas) {
    simulation.diagnostic_values(diagnostic);
    const auto first_read = diagnostic.values;
    simulation.diagnostic_values(diagnostic);
    check::require(first_read.size() == diagnostic.values.size(), "diagnostic schema changed on repeated read");
    for (const auto& [name, value] : first_read) {
        check::near(diagnostic.values.at(name), value, 1e-15, "diagnostic read mutated step state");
    }
    check::near(gas.step_state.total_lost_energy(), 0.2, 0, "reading diagnostics consumed boundary events");
}

void neutral_transport_and_step_bookkeeping(const std::string& scheme) {
    auto config = settings(scheme);
    auto particles = nlohmann::json{{"particles", nlohmann::json::array({check::species("Gas", 0, 2)})}};
    char program[] = "simulation_invariants";
    char* argv[] = {program};
    auto simulation = build_simulation(config, particles, 1, argv);
    simulation->init();
    auto& gas = *simulation->species.at("Gas");
    check::require(&gas.get_domain() == &simulation->domain, "neutral species copied the simulation domain");
    auto& ecsim = dynamic_cast<SimulationEcsimBase&>(*simulation);

    verify_neutral_transport_and_zero_electric_charge(*simulation, gas);
    gas.step_state.add_loss(Face::ZMIN, 0.2);
    Diagnostics diagnostic(simulation->species);
    ecsim.diagnostic_values(diagnostic);
    verify_filtered_current_work_sign(ecsim, diagnostic);
    verify_diagnostic_reads_preserve_step_events(ecsim, diagnostic, gas);
    simulation->prepare_step(2);
    check::near(gas.step_state.total_lost_energy(), 0, 0, "new step did not reset boundary events");
    simulation->finalize();
}

void initial_density_uses_the_scheme_charge_shape(const std::string& scheme) {
    auto cfg = check::species("Beam", -1, 1, 1, 1);
    const nlohmann::json uniform_cube = {
        {"type", "rectangle"}, {"center", {1.5, 1.5, 1.5}}, {"half_length", {0.5, 0.5, 0.5}}};
    const nlohmann::json zero_velocity = {{"type", "gaussian"}, {"mean", {0, 0, 0}}, {"sigma", {0, 0, 0}}};
    cfg["distribution"] = nlohmann::json::array(
        {{{"type", "initial"}, {"dist_space", uniform_cube}, {"dist_pulse", zero_velocity}, {"density", 1}}});
    char program[] = "initial_shape";
    char* argv[] = {program};
    auto system = settings(scheme);
    system["Boundary_conditions"] = nlohmann::json::array();
    auto sim = build_simulation(system, {{"particles", nlohmann::json::array({cfg})}}, 1, argv);
    sim->init();
    const auto& sp = *sim->species.at("Beam");
    check::require(&sp.get_domain() == &sim->domain, "charged species copied the simulation domain");
    check::require(sp.get_total_num_of_particles() == 1,
                   "initial shape regression needs a nonempty one-particle cloud");
    // Tensor-product support: Linear reaches 2^3 nodes, Quadratic 3^3.
    int support = 0;
    const auto density = measure_density(sp, sim->domain, sim->bc_handler, sim->diagnostic_density_shape());
    for (int i = 0; i < density.capacity(); ++i) {
        support += std::abs(density[i]) > 0;
    }
    check::require(support == (scheme == "ecsim_corr" ? 27 : 8),
                   "initial density uses a different shape than the scheme");
    sim->finalize();
}

void velocity_correction_adds_current_work_and_rejects_invalid_energy() {
    auto config = settings("ecsim_corr");
    char program[] = "velocity_correction";
    char* argv[] = {program};
    auto sim = build_simulation(config, {{"particles", nlohmann::json::array({check::species("Beam", -1, 1, 1, 1)})}},
                                1, argv);
    sim->init();
    auto& corr = dynamic_cast<SimulationEcsimCorr&>(*sim);
    auto& beam = *sim->species.at("Beam");
    const Vector3R velocity(1, 0, 0);
    beam.add_particle(Particle(Vector3R(2, 2, 2), velocity));
    corr.fieldE.setZero();
    corr.fieldEn.data().setConstant(2);
    corr.fieldE_external.setZero();
    beam.currentOnGrid.setZero();
    // Ebar_x = 1 and Jx = 1 in a unit volume: work over dt=1/2 is 1/2.
    const int node = GHOST_CELLS + 1;
    beam.currentOnGrid(node, node, node, Axis::X) = 1;
    const double initialEnergy = beam.get_kinetic_energy();
    for (double predictor_power : {0.0, 0.25, -0.25}) {
        for (int cell = 0; cell < beam.size(); ++cell) {
            for (Particle& particle : beam(cell)) {
                particle.velocity = velocity;
            }
        }
        corr.rescale_velocities_for_energy_balance(beam, 0.5, predictor_power);
        check::near(beam.get_kinetic_energy() - initialEnergy, 0.5 - 0.5 * predictor_power, 1e-14,
                    "velocity correction must add deposited work minus the supplied Boris work");
    }
    for (int cell = 0; cell < beam.size(); ++cell) {
        for (Particle& particle : beam(cell)) {
            particle.velocity = velocity;
        }
    }
    // Zero/negative radicands and non-finite work must fail before any velocity changes.
    for (double current : {-2 * initialEnergy, -4 * initialEnergy, std::numeric_limits<double>::infinity(),
                           std::numeric_limits<double>::quiet_NaN()}) {
        beam.currentOnGrid(node, node, node, static_cast<int>(Axis::X)) = current;
        bool rejected = false;
        try {
            corr.rescale_velocities_for_energy_balance(beam, 0.5, 0);
        } catch (const std::runtime_error&) {
            rejected = true;
        }
        check::require(rejected, "invalid velocity correction must stop the calculation");
        for (int cell = 0; cell < beam.size(); ++cell) {
            for (const Particle& particle : beam(cell)) {
                check::vector(particle.velocity, velocity, 0, "failed correction changed a velocity");
            }
        }
    }
    sim->finalize();
}

void energy_measurements_preserve_charged_state(const std::string& scheme) {
    auto system = settings(scheme);
    char program[] = "energy_measurements";
    char* argv[] = {program};
    auto sim =
        build_simulation(system, {{"particles", nlohmann::json::array({check::species("Beam", -1, 2)})}}, 1, argv);
    sim->init();
    auto& ecsim = dynamic_cast<SimulationEcsimBase&>(*sim);
    auto& beam = *sim->species.at("Beam");
    beam.add_particle(Particle(Vector3R(2, 2, 2), Vector3R(1, 2, 3)));
    beam.currentOnGrid.data().setConstant(0.75);
    beam.step_state.add_loss(Face::ZMIN, 0.2);
    ecsim.fieldE_external.data().setConstant(0.1);
    ecsim.fieldBn.data().setConstant(0.2);
    ecsim.fieldBInit.data().setConstant(0.3);
    ecsim.fieldBFull.data().setConstant(9);
    const Field3d current = beam.currentOnGrid;
    const Field3d predictor_current = ecsim.fieldJp;
    const Field3d magnetic_scratch = ecsim.fieldBFull;
    Diagnostics diagnostic(sim->species);
    ecsim.diagnostic_values(diagnostic);
    const auto first = diagnostic.values;
    ecsim.diagnostic_values(diagnostic);
    for (const auto& [name, value] : first) {
        check::near(diagnostic.values.at(name), value, 0, "repeated measurement changed " + name);
    }
    check::near((beam.currentOnGrid - current).norm(), 0, 0, "energy measurement changed deposited current");
    check::near((ecsim.fieldJp - predictor_current).norm(), 0, 0, "energy measurement changed predictor current");
    check::near((ecsim.fieldBFull - magnetic_scratch).norm(), 0, 0, "energy measurement changed numerical scratch");
    check::near(diagnostic.values.at("Beam"), beam.mass() * beam.mpw() * 7, 1e-13,
                "energy measurement must use the current particle velocity");
    check::near(beam.step_state.total_lost_energy(), 0.2, 0, "energy measurement consumed loss events");
    sim->finalize();
}

void damping_parameters_belong_to_the_initialized_fields(const std::string& scheme) {
    nlohmann::json config = settings(scheme);
    config["DampingType"] = "Rectangle";
    config["DampingCoeff"] = 0.8;
    config["DampCellsX_glob"] = {1, 0};
    config["DampCellsY_glob"] = {0, 0};
    config["DampCellsZ_glob"] = {0, 0};
    char program[] = "damping_lifetime";
    char* argv[] = {program};
    auto simulation = build_simulation(config, {{"particles", nlohmann::json::array()}}, 1, argv);
    simulation->init();
    SimulationEcsimBase& ecsim = dynamic_cast<SimulationEcsimBase&>(*simulation);
    ecsim.fieldEn.data().setConstant(2);
    ecsim.fieldBn.data().setConstant(3);
    simulation->system_config["DampingType"] = "unknown";
    simulation->system_config["DampingCoeff"] = 0;
    for (int step : {1, 2}) {
        simulation->prepare_step(step);
        const double factor = std::pow(0.8, step);
        check::near(ecsim.fieldE(0, 3, 3, 0), 2 * factor, 1e-14, "initialized damping applies to E endpoint");
        check::near(ecsim.fieldB(0, 3, 3, 0), 3 * factor, 1e-14, "initialized damping applies to B endpoint");
        check::near(ecsim.fieldE(3, 3, 3, 0), 2, 0, "interior E remains unchanged");
        const double face_nodes = simulation->domain.size().y() * simulation->domain.size().z();
        const double expected_loss = 0.5 * (4 + 9) * 3 * face_nodes * (1 - 0.8 * 0.8) * std::pow(0.8, 2 * (step - 1));
        check::near(ecsim.dampingEnergy_, expected_loss, 1e-10, "damping energy belongs to the current step");
    }
    simulation->finalize();
}

void injection_loss_emission_and_diagnostic_lifetime(const std::string& scheme, bool neutral, bool emission) {
    nlohmann::json system = settings(scheme);
    system["Boundary_conditions"] = nlohmann::json::parse(
        R"([{"open":[{"face":"XMIN"},{"face":"XMAX"}]},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])");
    const std::string source_name = neutral ? "Gas" : "Ions";
    if (emission) {
        system["Boundary_conditions"].push_back(
            {{"second_emission",
              {{"face", "XMAX"},
               {"product", "Electrons"},
               {"sources", nlohmann::json::array({{{"species", source_name},
                                                   {"yield", 1},
                                                   {"energy", {{"type", "fraction"}, {"fraction", 0.25}}}}})}}}});
    }
    nlohmann::json config = check::species(source_name, neutral ? 0 : 1, 4, 1e-8, 1);
    // Volume .002 and density 1000 produce exactly two macroparticles per step.
    config["distribution"] = nlohmann::json::array(
        {{{"type", "injection"},
          {"density", 1000},
          {"dist_space", {{"type", "rectangle"}, {"center", {3.99, 2, 2}}, {"half_length", {0.001, 0.5, 0.5}}}},
          {"dist_pulse", {{"type", "gaussian"}, {"mean", {0.5, 0, 0}}, {"sigma", {0, 0, 0}}}}}});
    char program[] = "source_events";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation = build_simulation(
        system, {{"particles", nlohmann::json::array({config, check::species("Electrons", -1, 1, 1e-8, 1)})}}, 1, argv);
    simulation->init();
    ParticlesArray& source = *simulation->species.at(source_name);
    ParticlesArray& product = *simulation->species.at("Electrons");
    simulation->prepare_step(1);
    check::near(source.step_state.kinetic_energy_before_step, 0, 0, "beginning energy is captured before injection");
    check::equal(source.get_total_num_of_particles(), 2, "two injected particles");
    check::equal(source.step_state.injection_count, 2, "two injection accounting events");
    check::near(source.step_state.injection_energy, 1e-8, 1e-22, "injected energy = N*m*mpw*v^2/2");
    // Execute drift and physical wall interaction explicitly, without a field
    // solve. Exact kinematics isolate source/loss/emission bookkeeping.
    source.move(simulation->dt_);
    simulation->bc_handler.apply_to_particles(source, simulation->species, simulation->domain);
    simulation->bc_handler.flush_species(simulation->species);
    check::equal(source.get_total_num_of_particles(), 0, "all injected particles are absorbed");
    check::near(source.step_state.total_lost_energy(), 1e-8, 1e-22, "absorbed injected energy");
    check::equal(source.step_state.boundary.at(Face::XMAX).lost_count, 2, "two absorption events");
    check::equal(product.get_total_num_of_particles(), emission ? 2 : 0, "emission yield times absorbed count");
    if (emission) {
        check::near(product.step_state.boundary.at(Face::XMAX).emitted_energy, 2.5e-9, 1e-22,
                    "quarter incident energy emitted");
        check::near(product.get_kinetic_energy(), 2.5e-9, 1e-22, "emission events match product kinetic energy");
    }
    SimulationEcsimBase& ecsim = dynamic_cast<SimulationEcsimBase&>(*simulation);
    Diagnostics diagnostic(simulation->species);
    ecsim.diagnostic_values(diagnostic);
    const std::map<std::string, double> first_read = diagnostic.values;
    ecsim.diagnostic_values(diagnostic);
    for (const auto& [key, value] : first_read) {
        check::near(diagnostic.values.at(key), value, 0, "reading diagnostics preserves source/loss/emission state");
    }
    check::near(diagnostic.values.at("energyResidualRaw"), 0, 1e-21, "injection/loss/emission energy balance");
    simulation->prepare_step(2);
    check::near(source.step_state.total_lost_energy(), 0, 0, "new step resets old losses before injection");
    check::near(product.step_state.kinetic_energy_before_step, emission ? 2.5e-9 : 0, 1e-22,
                "next step captures existing emitted particles");
    check::require(product.step_state.boundary.empty(), "new step resets old emission events");
    simulation->finalize();
}

// Secondaries born where the absorbed ions crossed XMAX ("position": "wall"):
// their birth current carries exactly their charge onto the grid,
// rho_after - rho_before + dt div J = 0. Mirror-image births carry none.
void wall_birth_current_carries_the_secondary_charge(bool from_wall) {
    nlohmann::json system = settings("ecsim_corr");
    system["Boundary_conditions"] = nlohmann::json::parse(
        R"([{"open":[{"face":"XMIN"},{"face":"XMAX"}]},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])");
    system["Boundary_conditions"].push_back(
        {{"second_emission",
          {{"face", "XMAX"},
           {"product", "Electrons"},
           {"position", from_wall ? "wall" : "reflected"},
           {"sources",
            nlohmann::json::array(
                {{{"species", "Ions"}, {"yield", 1}, {"energy", {{"type", "fraction"}, {"fraction", 0.25}}}}})}}}});
    nlohmann::json ions = check::species("Ions", 1, 4, 1e-8, 1);
    ions["distribution"] = nlohmann::json::array(
        {{{"type", "injection"},
          {"density", 1000},
          {"dist_space", {{"type", "rectangle"}, {"center", {3.99, 2.3, 1.7}}, {"half_length", {0.001, 0.5, 0.5}}}},
          {"dist_pulse", {{"type", "gaussian"}, {"mean", {0.5, 0.1, -0.2}}, {"sigma", {0, 0, 0}}}}}});
    char program[] = "wall_birth";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation = build_simulation(
        system, {{"particles", nlohmann::json::array({ions, check::species("Electrons", -1, 1, 1e-8, 1)})}}, 1, argv);
    simulation->init();
    const Domain& domain = simulation->domain;
    ParticlesArray& source = *simulation->species.at("Ions");
    simulation->prepare_step(1);
    source.move(simulation->dt_);
    simulation->bc_handler.apply_to_particles(source, simulation->species, domain);
    check::equal(source.get_total_num_of_particles(), 0, "the injected ions are absorbed at XMAX");
    const std::vector<EmittedParticle>& born = simulation->bc_handler.pending_secondaries().at("Electrons");
    check::equal(static_cast<int>(born.size()), 2, "one secondary per absorbed ion");
    for (const EmittedParticle& e : born) {
        check::require(from_wall == (e.particle.coord.x() > 4 - 1e-12), "birth point on the wall only for \"wall\"");
        check::require(e.birth_face == (from_wall ? Face::XMAX : Face::UNAVAILABLE), "birth face only for \"wall\"");
    }

    const Field3d rho_before = measure_charge_density(simulation->species, domain, simulation->bc_handler, SHAPE_CH);
    Field3d current(domain.size(), 3);
    current.setZero();
    check::equal(has_wall_births(simulation->bc_handler.pending_secondaries()), from_wall,
                 "birth current only for secondaries on the wall");
    deposit_wall_birth_current(simulation->bc_handler.pending_secondaries(), simulation->species, domain,
                               simulation->dt_, current);
    simulation->bc_handler.apply_to_fields(current, FieldType::CURRENT, domain);
    simulation->bc_handler.flush_species(simulation->species);
    const Field3d rho_after = measure_charge_density(simulation->species, domain, simulation->bc_handler, SHAPE_CH);

    const ChargeContinuityResidual residual =
        measure_charge_continuity(rho_before, rho_after, current, simulation->maxwell.divE, simulation->dt_);
    // The residual is a rate: (rho_after - rho_before) / dt + div J.
    const double born_rate = (rho_after - rho_before).data().cwiseAbs().maxCoeff() / simulation->dt_;
    check::require(born_rate > 0, "secondaries add charge on the grid");
    if (from_wall) {
        check::near(residual.linf, 0, 1e-12 * born_rate, "birth current carries the secondary charge");
    } else {
        check::near(residual.linf, born_rate, 1e-12 * born_rate, "mirror-image birth brings unbalanced charge");
    }
    simulation->finalize();
}

// A full Corr step in which ions leave through XMAX and emit electrons there:
// with "position": "wall" div E follows the grid charge, secondaries included,
// (E^{n+1} - E^n) / dt = curl B - J gives rho^{n+1} - rho^n + dt div J = 0
// for J = (E^n - E^{n+1}) / dt; the field energy of the birth is booked.
// Mirror-image births leave their charge out of div E. Returns the raw energy
// residual of the step and the booked birth field energy.
std::pair<double, double> wall_birth_keeps_gauss_law_over_a_corr_step(bool from_wall) {
    nlohmann::json system = settings("ecsim_corr");
    system["Boundary_conditions"] = nlohmann::json::parse(
        R"([{"open":[{"face":"XMIN"},{"face":"XMAX"}]},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])");
    system["Boundary_conditions"].push_back(
        {{"second_emission",
          {{"face", "XMAX"},
           {"product", "Electrons"},
           {"position", from_wall ? "wall" : "reflected"},
           {"sources",
            nlohmann::json::array(
                {{{"species", "Ions"}, {"yield", 1}, {"energy", {{"type", "fraction"}, {"fraction", 0.25}}}}})}}}});
    nlohmann::json ions = check::species("Ions", 1, 4, 1e-8, 1);
    ions["distribution"] = nlohmann::json::array(
        {{{"type", "injection"},
          {"density", 1000},
          {"dist_space", {{"type", "rectangle"}, {"center", {3.99, 2.3, 1.7}}, {"half_length", {0.001, 0.5, 0.5}}}},
          {"dist_pulse", {{"type", "gaussian"}, {"mean", {0.5, 0.1, -0.2}}, {"sigma", {0, 0, 0}}}}}});
    char program[] = "wall_birth_step";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation = build_simulation(
        system, {{"particles", nlohmann::json::array({ions, check::species("Electrons", -1, 1, 1e-8, 1)})}}, 1, argv);
    simulation->init();
    const Domain& domain = simulation->domain;
    SimulationEcsimBase& ecsim = dynamic_cast<SimulationEcsimBase&>(*simulation);
    simulation->prepare_step(1);
    const Field3d rho_before = measure_charge_density(simulation->species, domain, simulation->bc_handler, SHAPE_CH);
    const Field3d field_before = ecsim.fieldE;
    simulation->make_step(1);
    check::equal(simulation->species.at("Ions")->get_total_num_of_particles(), 0, "the injected ions are absorbed");
    check::equal(simulation->species.at("Electrons")->get_total_num_of_particles(), 2, "one secondary per ion");
    const Field3d rho_after = measure_charge_density(simulation->species, domain, simulation->bc_handler, SHAPE_CH);

    const Field3d field_current = (1.0 / simulation->dt_) * (field_before - ecsim.fieldEn);
    const ChargeContinuityResidual residual =
        measure_charge_continuity(rho_before, rho_after, field_current, simulation->maxwell.divE, simulation->dt_);
    const Field3d secondaries = measure_charge_density(simulation->species, domain, simulation->bc_handler, SHAPE_CH);
    const double born_rate = secondaries.data().cwiseAbs().maxCoeff() / simulation->dt_;
    if (from_wall) {
        check::near(residual.linf, 0, 1e-6 * born_rate, "div E holds the secondary charge");
    } else {
        check::require(residual.linf > 0.1 * born_rate, "mirror-image birth is missing from div E");
    }

    Diagnostics diagnostic(simulation->species);
    ecsim.diagnostic_values(diagnostic);
    const double birth_energy = diagnostic.values.at("energyBirthField");
    check::require(from_wall == (birth_energy != 0), "birth field energy only on the wall");
    simulation->finalize();
    return {diagnostic.values.at("energyResidualRaw"), birth_energy};
}

void corr_acceleration_matches_trajectory_current() {
    constexpr double dt = 1e-4;
    constexpr double marker_weight = 1e-5;
    const nlohmann::json particles = {
        {"particles", nlohmann::json::array({check::species("Beam", 1, 1, marker_weight, 1)})}};
    for (int passes : {0, 1}) {
        for (int component : {0, 1, 2}) {
            nlohmann::json config = settings("ecsim_corr");
            config["Dt"] = dt;
            config["CorrectorPasses"] = passes;
            char program[] = "corr_acceleration";
            char* argv[] = {program};
            SimulationEcsimCorr simulation(config, particles, 1, argv);
            simulation.init();

            const int transverse = (component + 1) % 3;
            Vector3R position(2, 2, 2);
            position[component] = 1.2;
            Vector3R velocity = Vector3R::Zero();
            velocity[component] = 0.2;
            velocity[transverse] = 0.1;
            ParticlesArray& beam = *simulation.species.at("Beam");
            beam.add_particle(Particle(position, velocity));

            // The energized row has quadratic weight 3/4 at the particle's transverse coordinate.
            const Grid& grid = simulation.domain.grid;
            for (int i = 0; i < grid.size().x(); ++i) {
                for (int j = 0; j < grid.size().y(); ++j) {
                    for (int k = 0; k < grid.size().z(); ++k) {
                        const Vector3I node(i, j, k);
                        simulation.fieldEn(i, j, k, component) =
                            grid.periodic_node_owner(node[transverse], transverse) == GHOST_CELLS + 2 ? 1.0 : 0.0;
                    }
                }
            }
            simulation.prepare_step(1);
            simulation.make_step(1);
            check::equal(beam.get_total_num_of_particles(), 1, "Corr commits one particle state");
            Vector3R expected = Vector3R::Zero();
            expected[component] = 0.75;
            for (int cell = 0; cell < beam.size(); ++cell) {
                for (const Particle& particle : beam(cell)) {
                    check::vector((particle.velocity - velocity) / dt, expected, 2e-6,
                                  "Corr acceleration matches the short-path current without a transverse force");
                }
            }
            simulation.finalize();
        }
    }
}

void split_grid_and_diffusion() {
    using ecsimCorrSplitLocal::CoarseBlockGrid;
    const Vector3I n(10, 6, 8);
    const CoarseBlockGrid grid(n, 4, 1, {true, true, false});
    check::require(grid.num_blocks == Vector3I(2, 1, 3), "short periodic axis and shifted open edges");
    for (int x = -1; x <= 10; ++x) {
        for (int z = 0; z < 8; ++z) {
            const int bx = (x >= 3 && x <= 8) ? 1 : 0;
            const int bz = z < 3 ? 0 : (z < 7 ? 1 : 2);
            check::equal(grid.cell_to_block(Vector3I(x, 5, z), n), 3 * bx + bz, "shifted block index");
        }
    }
    const CoarseBlockGrid line(Vector3I(4, 1, 1), 1, 0, {true, false, false});
    for (double sign : {-1.0, 1.0}) {
        std::vector<double> defect = {sign, 0, 0, 0};
        const std::vector<double> capacity = {1, 3, 0, 6};
        ecsimCorrSplitLocal::diffuse_excess(defect, capacity, line, 0.1, 3);
        check::near(defect[0], 0.1 * sign, 1e-14, "source capacity");
        check::near(defect[1], 0.3 * sign, 1e-14, "weighted neighbor");
        check::near(defect[3], 0.6 * sign, 1e-14, "periodic neighbor");
        check::near(defect[0] + defect[1] + defect[2] + defect[3], sign, 1e-14, "conservative redistribution");
    }
}

void split_oblique_work() {
    const nlohmann::json beam_config = check::species("Beam", 1, 1, 1, 1);
    char program[] = "oblique";
    char* argv[] = {program};
    SimulationEcsimCorr sim(settings("ecsim_corr"), {{"particles", nlohmann::json::array({beam_config})}}, 1, argv);
    sim.init();
    for (const Vector3R& axis :
         {Vector3R(1, 0, 0), Vector3R(1, 1, 0) / std::sqrt(2.0), Vector3R(1, -1, 1) / std::sqrt(3.0)}) {
        const Vector3R transverse = Vector3R(-axis.y(), axis.x(), 0) / std::hypot(axis.x(), axis.y());
        ParticlesArray beam(beam_config, sim.domain);
        for (double a : {-0.2, 0.2}) {
            for (double b : {-0.2, 0.2}) {
                const Vector3R velocity = (0.1 + a) * axis + b * transverse;
                beam.add_particle(Particle(Vector3R(1.5, 1.5, 1.5) + 0.125 * velocity, velocity));
            }
        }
        const Vector3I size = sim.domain.size();
        for (int i = 0; i < size.x(); ++i) {
            for (int j = 0; j < size.y(); ++j) {
                for (int k = 0; k < size.z(); ++k) {
                    for (int d = 0; d < 3; ++d) {
                        sim.fieldB(i, j, k, d) = axis[d];
                        sim.fieldEn(i, j, k, d) = 0.04 * axis[d];
                    }
                }
            }
        }
        const ecsimCorrSplitLocal::Result result =
            ecsimCorrSplitLocal::correct<Shape2>(beam, sim.fieldE, sim.fieldB, sim.fieldEn, 0.25,
                                                 sim.bc_handler.path_policy(beam, sim.domain), sim.bc_handler, 4, 0);
        Vector3R momentum = Vector3R::Zero();
        double perpendicular = 0;
        for (int cell = 0; cell < beam.size(); ++cell) {
            for (const Particle& particle : beam(cell)) {
                const Vector3R& v = particle.velocity;
                momentum += v;
                perpendicular += 0.5 * (v - v.dot(axis) * axis).squaredNorm();
            }
        }
        check::near(result.kinetic_after - result.kinetic_before, 0.004, 1e-13, "uniform parallel work");
        check::near(perpendicular, 0.08, 1e-13, "parallel field leaves perpendicular heat unchanged");
        check::vector(momentum, 0.4 * axis, 1e-13, "thermostat preserves block momentum");
    }
    sim.fieldB.setZero();
    for (double sign : {-1.0, 1.0}) {
        ParticlesArray cold(beam_config, sim.domain);
        cold.add_particle(Particle(Vector3R(1.5, 1.5, 1.5), Vector3R(0.1, 0, 0)));
        sim.fieldEn.data().setConstant(sign);
        const ecsimCorrSplitLocal::Result limited =
            ecsimCorrSplitLocal::correct<Shape2>(cold, sim.fieldE, sim.fieldB, sim.fieldEn, 0.25,
                                                 sim.bc_handler.path_policy(cold, sim.domain), sim.bc_handler, 4, 0);
        check::near(limited.block_local, sign * 0.75 * 0.005, 1e-14, "symmetric radial energy limit");
        check::near(limited.kinetic_after, 0.005 + limited.block_local, 1e-14, "unapplied work stays in remainder");
    }
    sim.finalize();
}

void split_masked_absorption() {
    nlohmann::json config = settings("ecsim_corr");
    config["EnergyCorrection"] = "split_local";
    config["Boundary_conditions"] = nlohmann::json::parse(
        R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"open":[{"face":"ZMIN"}]},{"bphi":{"face":"ZMAX","gap":0,"radius":1,"electron_threshold_energy_":0}}])");
    const nlohmann::json beam_config = check::species("Beam", -1, 1, 1, 1);
    char program[] = "masked";
    char* argv[] = {program};
    SimulationEcsimCorr sim(config, {{"particles", nlohmann::json::array({beam_config})}}, 1, argv);
    sim.init();
    ParticlesArray& beam = *sim.species.at("Beam");
    const Particle lost(Vector3R(0.01, 2, 3.99), Vector3R(0, 0, 0.4));
    beam.add_particle(lost);
    beam.add_particle(Particle(Vector3R(2, 2, 2), Vector3R(0, 0, 0.001)));
    const Vector3I size = sim.domain.size();
    for (int i = 0; i < size.x(); ++i) {
        for (int j = 0; j < size.y(); ++j) {
            for (int k = 0; k < size.z(); ++k) {
                sim.fieldE_external(i, j, k, 2) = 0.1;
            }
        }
    }
    ParticlesArray reference(beam_config, sim.domain);
    reference.add_particle(lost);
    Field3d current(size, 3);
    current.setZero();
    coupling::drift_and_deposit_current_reference<SHAPE_CH>(reference, 0.125, current,
                                                            sim.bc_handler.path_policy(reference, sim.domain));
    sim.bc_handler.apply_to_fields(current, FieldType::CURRENT, sim.domain);
    sim.prepare_step(1);
    sim.make_step(1);
    const Field3d midpoint = 0.5 * (sim.fieldE + sim.fieldEn) + sim.fieldE_external;
    const double work = 0.125 * dot_product_sum(midpoint, current, sim.bc_handler.active_range(sim.domain.grid));
    check::equal(beam.get_total_num_of_particles(), 1, "one survivor");
    check::near(beam.step_state.boundary.at(Face::ZMAX).lost_energy, 0.08 + work, 1e-13, "masked first-half wall work");
    Diagnostics diag(sim.species);
    sim.diagnostic_values(diag);
    check::near(diag.values.at("energyConserve"), 0, 1e-12, "masked wall energy balance");
    sim.finalize();
}

enum class CorrBoundary { Periodic, Open, Cylinder, Reflecting, Biased };

double check_corr_work(CorrBoundary boundary, bool local = true) {
    const bool open_z = boundary != CorrBoundary::Periodic;
    const bool with_cylinder = boundary == CorrBoundary::Cylinder;
    const bool reflect_z = boundary == CorrBoundary::Reflecting;
    const bool biased = boundary == CorrBoundary::Biased;
    nlohmann::json config = settings("ecsim_corr");
    config["Dt"] = 0.5;
    config["NumCellsX"] = 6;
    config["NumCellsY"] = 6;
    config["NumCellsZ"] = 6;
    config["EnergyCorrection"] = local ? "split_local" : "global";
    config["LocalCorrectionBlockSize"] = 2;
    config["QuadraticPointPredictor"] = true;
    config["CorrectorPasses"] = open_z ? 1 : 0;
    if (with_cylinder) {
        config["CylinderDomain"] = {{"radius", 2.5}, {"center", {3.0, 3.0}}};
        config["Boundary_conditions"] = nlohmann::json::parse(
            R"([{"open":[{"face":"XMIN"},{"face":"XMAX"},{"face":"YMIN"},{"face":"YMAX"},{"face":"ZMIN"},{"face":"ZMAX"},{"face":"CYLINDER"}]}])");
    } else if (biased) {
        config["Boundary_conditions"] = nlohmann::json::parse(
            R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"open":[{"face":"ZMIN"}]},{"er0":{"face":"ZMAX","inner_radius":1,"width":1,"potential_drop":0.01,"mode":"solv"}}])");
    } else if (reflect_z) {
        config["Boundary_conditions"] = nlohmann::json::parse(
            R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"open":[{"face":"ZMIN"}]},{"electron_reflection":{"face":"ZMAX","radius":10,"energy_threshold":100}}])");
    } else if (open_z) {
        config["Boundary_conditions"] = nlohmann::json::parse(
            R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"open":[{"face":"ZMIN"},{"face":"ZMAX"}]}])");
    } else {
        config["Boundary_conditions"] = nlohmann::json::parse(
            R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])");
    }
    const nlohmann::json particles = {{"particles", nlohmann::json::array({check::species("Electrons", -1, 1, 1.0, 4),
                                                                           check::species("Ions", 1, 100, 1.0, 4)})}};
    char program[] = "split_local_invariants";
    char* argv[] = {program};
    SimulationEcsimCorr simulation(config, particles, 1, argv);
    simulation.init();

    // Seed magnetized 3D plasma (including near-wall particles for open/cylinder absorption).
    ParticlesArray& electrons = *simulation.species.at("Electrons");
    ParticlesArray& ions = *simulation.species.at("Ions");
    for (int ix = 0; ix < 6; ++ix) {
        for (int iy = 0; iy < 6; ++iy) {
            for (int iz = 0; iz < 6; ++iz) {
                const Vector3R pos(ix + 0.5, iy + 0.5, iz + 0.5);
                if (with_cylinder) {
                    const double dx = pos.x() - 3.0;
                    const double dy = pos.y() - 3.0;
                    if (dx * dx + dy * dy >= 2.2 * 2.2) {
                        continue;
                    }
                }
                for (int p = 0; p < 4; ++p) {
                    const double s1 = (p % 2 == 0) ? 1.0 : -1.0;
                    const double s2 = (p < 2) ? 1.0 : -1.0;
                    const Vector3R ve(0.12 * s1 + 0.02 * (ix - 2), 0.10 * s2, 0.08 * s1 * s2);
                    const Vector3R vi(-0.01 * s1, 0.01 * s2, -0.01 * s1 * s2);
                    electrons.add_particle(Particle(pos, ve));
                    ions.add_particle(Particle(pos, vi));
                }
            }
        }
    }
    if (open_z) {
        const Vector3R pos = with_cylinder ? Vector3R(5.49, 3, 3) : Vector3R(4.5, 3, 5.99);
        const Vector3R v = with_cylinder ? Vector3R(0.12, 0, 0) : Vector3R(0, 0, 0.12);
        electrons.add_particle(Particle(pos, v));
    }
    const Grid& grid = simulation.domain.grid;
    for (int i = 0; i < grid.size().x(); ++i) {
        for (int j = 0; j < grid.size().y(); ++j) {
            for (int k = 0; k < grid.size().z(); ++k) {
                simulation.fieldBInit(i, j, k, 2) = 0.4;
                simulation.fieldBInit(i, j, k, 0) = 0.1;
                if (!open_z && !with_cylinder) {
                    const double phase = 2.0 * M_PI * static_cast<double>(i) / 6.0;
                    simulation.fieldEn(i, j, k, 0) = 0.05 * std::sin(phase);
                    simulation.fieldEn(i, j, k, 2) = 0.03 * std::cos(phase);
                }
            }
        }
    }
    simulation.bc_handler.apply_to_fields(simulation.fieldEn, FieldType::ELECTRIC, simulation.domain);

    double first_residual = 0.0;
    for (int step = 1; step <= (local ? 6 : 1); ++step) {
        simulation.prepare_step(step);
        simulation.make_step(step);
        Diagnostics diag(simulation.species);
        simulation.diagnostic_values(diag);
        // The prescribed er0 plate can exchange field energy. Test the
        // particle budget directly against the masked trajectory current.
        check::near(diag.values.at("deltaKinetic") + diag.values.at("totalLostEnergy"),
                    diag.values.at("JeCorrWork") + diag.values.at("JeExWork"), 1e-11, "particle work including losses");
        if (!biased) {
            check::require(diag.values.at("energyConserve") < 1e-11,
                           "split_local exact step energy balance at step " + std::to_string(step));
        }
        if (step == 1) {
            first_residual = diag.values.at("energyResidualDiscrete");
        }
        if (!local) {
            continue;
        }
        if (step == 1 && open_z) {
            const BoundaryStepEvents& wall =
                electrons.step_state.boundary.at(with_cylinder ? Face::CYLINDER : Face::ZMAX);
            check::require((reflect_z ? wall.reflected_count : wall.lost_count) > 0, "wall event occurred");
        }
        if (reflect_z && step == 1) {
            check::near(diag.values.at("corrPooled"), 1.0, 0.0, "first half reflection counted once");
        }
        check::near(
            diag.values.at("corrPathLocal") + diag.values.at("corrBlockLocal") + diag.values.at("corrRemainder"),
            diag.values.at("corrTarget"), 1e-12, "signed split work including wall and pooled terms");
        if (!reflect_z || diag.values.at("corrPooled") == 0) {
            const double target = std::abs(diag.values.at("corrTarget"));
            const double rem = std::abs(diag.values.at("corrRemainder"));
            check::require(rem <= 1e-12 + 1e-9 * target, "split_local absorbs target locally before species closure");
        }
    }
    simulation.finalize();
    return first_residual;
}

void split_local_handles_sparse_cold_and_invalid_config() {
    // Invalid option rejection
    {
        nlohmann::json bad = settings("ecsim_corr");
        bad["EnergyCorrection"] = "bogus";
        const nlohmann::json particles = {{"particles", nlohmann::json::array({check::species("e", -1, 1, 1.0, 1)})}};
        char program[] = "split_local_bad";
        char* argv[] = {program};
        SimulationEcsimCorr sim(bad, particles, 1, argv);
        bool threw = false;
        try {
            sim.init();
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        check::require(threw, "reject unknown EnergyCorrection");
    }
    {
        nlohmann::json bad = settings("ecsim_corr");
        bad["EnergyCorrection"] = "split_local";
        bad["LocalCorrectionBlockSize"] = 0;
        const nlohmann::json particles = {{"particles", nlohmann::json::array({check::species("e", -1, 1, 1.0, 1)})}};
        char program[] = "split_local_bad_block";
        char* argv[] = {program};
        SimulationEcsimCorr sim(bad, particles, 1, argv);
        bool threw = false;
        try {
            sim.init();
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        check::require(threw, "reject nonpositive LocalCorrectionBlockSize");
    }
    // Single cold particle in a 4x4x4 box (K_th == 0, count == 1): must run cleanly and conserve energy.
    {
        nlohmann::json config = settings("ecsim_corr");
        config["Dt"] = 0.25;
        config["EnergyCorrection"] = "split_local";
        config["LocalCorrectionBlockSize"] = 2;
        const nlohmann::json particles = {
            {"particles", nlohmann::json::array({check::species("Beam", -1, 1, 0.01, 1)})}};
        char program[] = "split_local_sparse";
        char* argv[] = {program};
        SimulationEcsimCorr sim(config, particles, 1, argv);
        sim.init();
        sim.species.at("Beam")->add_particle(Particle(Vector3R(1.5, 1.5, 1.5), Vector3R(0.2, 0.0, 0.0)));
        const Grid& grid = sim.domain.grid;
        for (int i = 0; i < grid.size().x(); ++i) {
            for (int j = 0; j < grid.size().y(); ++j) {
                for (int k = 0; k < grid.size().z(); ++k) {
                    sim.fieldEn(i, j, k, 0) = 0.05;
                }
            }
        }
        for (int step = 1; step <= 4; ++step) {
            sim.prepare_step(step);
            sim.make_step(step);
            Diagnostics diag(sim.species);
            sim.diagnostic_values(diag);
            check::near(diag.values.at("energyConserve"), 0.0, 1e-12, "sparse single-particle split_local balance");
        }
        sim.finalize();
    }
}

void split_adjoint_and_wall_emission() {
    auto verify_adjoint = [](const nlohmann::json& bc, int nx = 6, int ny = 6, int nz = 6, bool cylinder = false) {
        nlohmann::json config = settings("ecsim_corr");
        config["NumCellsX"] = nx;
        config["NumCellsY"] = ny;
        config["NumCellsZ"] = nz;
        config["Boundary_conditions"] = bc;
        if (cylinder) {
            config["CylinderDomain"] = {{"radius", 2.5}, {"center", {3.0, 3.0}}};
        }
        const nlohmann::json particles = {{"particles", nlohmann::json::array({check::species("e", -1, 1, 1.0, 1)})}};
        char program[] = "adjoint";
        char* argv[] = {program};
        SimulationEcsimCorr sim(config, particles, 1, argv);
        sim.init();
        const Vector3I size = sim.domain.size();
        Field3d raw_current(size, 3);
        Field3d electric(size, 3);
        int64_t seed = 17;
        for (int i = 0; i < size.x(); ++i) {
            for (int j = 0; j < size.y(); ++j) {
                for (int k = 0; k < size.z(); ++k) {
                    for (int d = 0; d < 3; ++d) {
                        seed = (1103515245 * seed + 12345) & 0x7fffffff;
                        raw_current(i, j, k, d) = static_cast<double>(seed % 2001 - 1000) * 1e-3;
                        seed = (1103515245 * seed + 12345) & 0x7fffffff;
                        electric(i, j, k, d) = static_cast<double>(seed % 2001 - 1000) * 1e-3;
                    }
                }
            }
        }
        Field3d forward_current = raw_current;
        sim.bc_handler.apply_to_fields(forward_current, FieldType::CURRENT, sim.domain);
        Field3d adjoint_electric = electric;
        sim.bc_handler.prepare_current_work_field(adjoint_electric, sim.domain);
        const double lhs = dot_product_sum(electric, forward_current, sim.bc_handler.active_range(sim.domain.grid));
        const double rhs = dot_product_sum(adjoint_electric, raw_current, IndexRange{Vector3I::Zero(), size});
        check::near(lhs, rhs, 1e-11, "prepare_current_work_field is exact adjoint of CURRENT boundaries");
        sim.finalize();
    };

    verify_adjoint(nlohmann::json::parse(
        R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])"));
    // Short periodic axes (N < 2 * GHOST_CELLS + 1 = 5) exercise fold_short_periodic_axis.
    verify_adjoint(
        nlohmann::json::parse(
            R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])"),
        3, 4, 5);
    verify_adjoint(nlohmann::json::parse(
        R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"open":[{"face":"ZMIN"},{"face":"ZMAX"}]}])"));
    verify_adjoint(
        nlohmann::json::parse(
            R"([{"open":[{"face":"XMIN"},{"face":"XMAX"},{"face":"YMIN"},{"face":"YMAX"},{"face":"ZMIN"},{"face":"ZMAX"},{"face":"CYLINDER"}]}])"),
        6, 6, 6, true);
    verify_adjoint(nlohmann::json::parse(
        R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"open":[{"face":"ZMIN"}]},{"bphi":{"face":"ZMAX","gap":0,"radius":1,"electron_threshold_energy_":0}}])"));
    verify_adjoint(nlohmann::json::parse(
        R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"open":[{"face":"ZMIN"}]},{"er0":{"face":"ZMAX","inner_radius":1,"width":1,"potential_drop":0.01,"mode":"solv"}}])"));

    // Wall-born secondaries sit on box_min / nextafter(box_max); 1-2 ULP inverse-Boris
    // roundoff on their first step must not falsely pool them as reflections.
    nlohmann::json system = settings("ecsim_corr");
    system["EnergyCorrection"] = "split_local";
    system["LocalCorrectionBlockSize"] = 2;
    system["Boundary_conditions"] = nlohmann::json::parse(
        R"([{"open":[{"face":"XMIN"},{"face":"XMAX"}]},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])");
    for (const std::string& face : {"XMIN", "XMAX"}) {
        system["Boundary_conditions"].push_back(
            {{"second_emission",
              {{"face", face},
               {"product", "Electrons"},
               {"position", "wall"},
               {"sources", nlohmann::json::array({{{"species", "Ions"},
                                                   {"yield", 4},
                                                   {"energy", {{"type", "fraction"}, {"fraction", 0.25}}}}})}}}});
    }
    const nlohmann::json particles = {
        {"particles",
         nlohmann::json::array({check::species("Ions", 1, 4, 1e-4, 1), check::species("Electrons", -1, 1, 1e-4, 1)})}};
    char program[] = "wall_emission_split";
    char* argv[] = {program};
    SimulationEcsimCorr sim(system, particles, 1, argv);
    sim.init();
    ParticlesArray& ions = *sim.species.at("Ions");
    ParticlesArray& electrons = *sim.species.at("Electrons");
    for (int p = 0; p < 4; ++p) {
        const double y = 0.5 + p;
        ions.add_particle(Particle(Vector3R(0.01, y, 2.0), Vector3R(-0.3, 0.05, -0.04)));
        ions.add_particle(Particle(Vector3R(3.99, y, 2.0), Vector3R(0.3, -0.05, 0.04)));
    }
    const Vector3I size = sim.domain.size();
    for (int i = 0; i < size.x(); ++i) {
        for (int j = 0; j < size.y(); ++j) {
            for (int k = 0; k < size.z(); ++k) {
                sim.fieldBInit(i, j, k, 0) = 0.1;
                sim.fieldBInit(i, j, k, 1) = 0.05;
                sim.fieldBInit(i, j, k, 2) = 0.4;
                sim.fieldE_external(i, j, k, 0) = 0.08;
                sim.fieldE_external(i, j, k, 2) = -0.03;
            }
        }
    }
    sim.prepare_step(1);
    sim.make_step(1);
    check::equal(ions.get_total_num_of_particles(), 0, "all primary ions hit XMIN/XMAX on step 1");
    check::equal(electrons.get_total_num_of_particles(), 32, "wall secondaries emitted on both XMIN and XMAX");

    sim.prepare_step(2);
    sim.make_step(2);
    Diagnostics diag(sim.species);
    sim.diagnostic_values(diag);
    check::near(diag.values.at("corrPooled"), 0.0, 0.0, "wall-born secondaries are never pooled as reflections");
    check::near(diag.values.at("energyConserve"), 0.0, 1e-11, "wall-born secondary energy balance");
    check::require(std::abs(diag.values.at("corrRemainder")) <= 1e-12 + 1e-9 * std::abs(diag.values.at("corrTarget")),
                   "wall-born secondary work absorbed locally");
    sim.finalize();
}

int main() {
    return check::run([] {
        Simulation default_simulation;
        check::near(default_simulation.dt_, 0, 0, "default simulation starts with an unset timestep");
        for (const std::string scheme : {"ecsim", "ecsim_corr"}) {
            for (int channels : {0, 1, 2}) {
                check::scenario(scheme + ": one neutral drift per full step with " + std::to_string(channels) +
                                    " disabled reaction channels",
                                [&] { full_steps_drift_neutrals_once_with_disabled_reactions(scheme, channels); });
            }
            check::scenario(scheme + ": damping parameters are fixed at field initialization",
                            [&] { damping_parameters_belong_to_the_initialized_fields(scheme); });
            for (bool neutral : {false, true}) {
                check::scenario(scheme + (neutral ? ": neutral injection and loss" : ": charged injection and loss"),
                                [&] { injection_loss_emission_and_diagnostic_lifetime(scheme, neutral, false); });
            }
            check::scenario(scheme + ": injection, absorption, secondary emission and repeated diagnostic reads",
                            [&] { injection_loss_emission_and_diagnostic_lifetime(scheme, false, true); });
            check::scenario(scheme + ": neutral transport, filtered-current work and step-event lifetime",
                            [&] { neutral_transport_and_step_bookkeeping(scheme); });
        }
        for (const std::string scheme : {"ecsim", "ecsim_corr"}) {
            check::scenario(scheme + ": read-only energy measurement of charged state",
                            [&] { energy_measurements_preserve_charged_state(scheme); });
            check::scenario(scheme + ": initial density uses the same charge shape as the step",
                            [&] { initial_density_uses_the_scheme_charge_shape(scheme); });
        }
        for (bool from_wall : {true, false}) {
            check::scenario(std::string("Corr secondary emission at the ") +
                                (from_wall ? "wall crossing" : "mirror image") + ": birth current and grid charge",
                            [&] { wall_birth_current_carries_the_secondary_charge(from_wall); });
        }
        check::scenario(
            "Corr step with secondary emission at the wall and at the mirror image: Gauss law and energy", [] {
                const std::pair<double, double> wall = wall_birth_keeps_gauss_law_over_a_corr_step(true);
                const std::pair<double, double> mirror = wall_birth_keeps_gauss_law_over_a_corr_step(false);
                // Same ions, same secondary energies: only the birth field differs, and it is booked.
                check::near(wall.first, mirror.first, 1e-3 * std::abs(wall.second), "birth field energy is a source");
            });
        check::scenario("Corr velocity correction: electric work, invalid energy and unchanged failed state",
                        velocity_correction_adds_current_work_and_rejects_invalid_energy);
        check::scenario("Corr acceleration matches the instantaneous trajectory current for all Yee components",
                        corr_acceleration_matches_trajectory_current);
        check::scenario("Corr split grid and diffusion", split_grid_and_diffusion);
        check::scenario("Corr oblique field work", split_oblique_work);
        check::scenario("Corr masked absorption", split_masked_absorption);
        check::scenario("Corr split_local: periodic energy balance and local target absorption",
                        [] { check_corr_work(CorrBoundary::Periodic); });
        check::scenario("Corr split_local: open Z walls energy balance", [] { check_corr_work(CorrBoundary::Open); });
        check::scenario("Corr split_local: open cylinder wall energy balance",
                        [] { check_corr_work(CorrBoundary::Cylinder); });
        check::scenario("Corr split_local: biased plate work",
                        [] {   // Both corrections see the same deposited current and field solve on step one.
                            const double global = check_corr_work(CorrBoundary::Biased, false);
                            const double local = check_corr_work(CorrBoundary::Biased);
                            check::near(local, global, 1e-11,
                                        "same prescribed-plate field residual before trajectories diverge");
                        });
        check::scenario("Corr split_local: reflecting Z wall energy balance",
                        [] { check_corr_work(CorrBoundary::Reflecting); });
        check::scenario("Corr split_local: sparse cold beam and invalid config rejection",
                        split_local_handles_sparse_cold_and_invalid_config);
        check::scenario("Corr split_local: current boundary adjoint and wall-born secondaries",
                        split_adjoint_and_wall_emission);
    });
}
