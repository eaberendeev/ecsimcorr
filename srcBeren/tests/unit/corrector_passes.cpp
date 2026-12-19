// ECSIM-Corr corrector passes: the velocity push is repeated with the predicted
// field moved towards (E^n+E^{n+1})/2. Each pass must shrink that mismatch and
// keep the energy balance and the charge continuity of the single-pass scheme.
// The quadratic point predictor must shrink it without a pass.

#include <array>
#include <cmath>
#include <memory>
#include <random>
#include <stdexcept>

#include "diagnostics/Diagnostic.h"
#include "raw_gather_reference.h"
#include "simulation/ecsim_corr/algorithms_ecsim_corr.h"
#include "simulation/ecsim_corr/drift_response.h"
#include "simulation/ecsim_corr/simulation_ecsim_corr.h"
#include "test_support.h"

namespace {
constexpr int STEPS = 3;

// A magnetized thermal plasma with Omega_e dt = 0.4 on cells of ten skin depths.
// er0_mode empty: periodic box; otherwise an open ZMAX wall and er0 on ZMIN.
nlohmann::json settings(int corrector_passes, bool quadratic_predictor = false, const std::string& er0_mode = "") {
    nlohmann::json config = {{"Scheme", "ecsim_corr"},
                             {"Dt", 2.0},
                             {"NumCellsX", 8},
                             {"NumCellsY", 2},
                             {"NumCellsZ", 2},
                             {"Dx", 10.0},
                             {"Dy", 10.0},
                             {"Dz", 10.0},
                             {"StartFromTime", 0},
                             {"StartTimeStep", 0},
                             {"LastTimestep", STEPS},
                             {"n0", 1e10},
                             {"k_particles_reservation", 0},
                             {"Collisions", nlohmann::json::array()},
                             {"CorrectorPasses", corrector_passes},
                             {"QuadraticPointPredictor", quadratic_predictor}};
    config["Boundary_conditions"] = nlohmann::json::parse(
        R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])");
    if (!er0_mode.empty()) {
        config["Boundary_conditions"] = nlohmann::json::parse(
            R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"open":[{"face":"ZMAX"}]}])");
        config["Boundary_conditions"].push_back({{"er0",
                                                  {{"face", "ZMIN"},
                                                   {"inner_radius", 5.0},
                                                   {"width", 10.0},
                                                   {"potential_drop", 0.1},
                                                   {"mode", er0_mode}}}});
    }
    config["ExternalFieldB"] = nlohmann::json::parse(R"([{"uniform_field":{"value":[0,0,0.2]}}])");
    config["diagnostics"]["outputs"] = nlohmann::json::parse(R"([{"type":"charge_continuity","interval":1}])");
    return config;
}

nlohmann::json thermal_species(const std::string& name, double charge, double mass) {
    nlohmann::json species = check::species(name, charge, mass, 1, 16);
    species["distribution"] = nlohmann::json::parse(R"([{
        "type": "initial", "sampling": "halton_quiet", "density": 1.0,
        "dist_space": {"type": "rectangle", "center": [40, 10, 10], "half_length": [40, 10, 10]},
        "dist_pulse": {"type": "gaussian", "mean": [0, 0, 0], "sigma": [1, 1, 1]}}])");
    return species;
}

// |(E^n+E^{n+1})/2 - E'| of each component after the last of STEPS steps.
Vector3R field_mismatch_after_run(int corrector_passes, bool quadratic_predictor = false,
                                  const std::string& er0_mode = "") {
    const nlohmann::json particles = {
        {"particles", nlohmann::json::array({thermal_species("Electrons", -1, 1), thermal_species("Ions", 1, 100)})}};
    char program[] = "corrector_passes";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation =
        build_simulation(settings(corrector_passes, quadratic_predictor, er0_mode), particles, 1, argv);
    SimulationEcsimCorr& corr = dynamic_cast<SimulationEcsimCorr&>(*simulation);
    simulation->init();
    for (int step = 1; step <= STEPS; ++step) {
        simulation->prepare_step(step);
        simulation->make_step(step);
        Diagnostics values(simulation->species);
        corr.diagnostic_values(values);
        const double kinetic = values.values.at("Electrons") + values.values.at("Ions");
        check::require(kinetic > 0, "the plasma must carry kinetic energy");
        // The work at the walls is balanced separately (wall trajectory work).
        if (er0_mode.empty())
            check::near(values.values.at("energyConserve") / kinetic, 0, 1e-12, "energy balance of the corrected step");
        check::require(values.charge_continuity.has_value(), "continuity was requested on every step");
        check::near(values.charge_continuity->linf, 0, 1e-12, "charge continuity of the corrected step");
        for (const ElectricDirichletEntry& entry : corr.bc_handler.electric_dirichlet(corr.domain))
            check::near(corr.fieldEp[entry.row], entry.value, 0, "the predicted field keeps the er0 Dirichlet values");
    }
    const Field3d mismatch = 0.5 * (corr.fieldE + corr.fieldEn) - corr.fieldEp;
    Vector3R norms(0, 0, 0);
    const Vector3I size = mismatch.sizes();
    for (int i = 0; i < size.x(); ++i)
        for (int j = 0; j < size.y(); ++j)
            for (int k = 0; k < size.z(); ++k)
                for (int d = 0; d < 3; ++d) norms[d] += mismatch(i, j, k, d) * mismatch(i, j, k, d);
    for (int d = 0; d < 3; ++d) norms[d] = std::sqrt(norms[d]);
    return norms;
}

void passes_shrink_field_mismatch() {
    std::array<double, 3> mismatch;
    for (int passes = 0; passes < 3; ++passes) mismatch[passes] = field_mismatch_after_run(passes).norm();
    check::require(mismatch[0] > 1e-8, "the single-pass scheme must leave a predicted-field mismatch to remove");
    check::require(mismatch[1] < 0.3 * mismatch[0], "the first corrector pass must shrink the field mismatch");
    check::require(mismatch[2] < 0.3 * mismatch[1], "the second corrector pass must shrink the field mismatch");
}

void quadratic_predictor_shrinks_field_mismatch() {
    const double linear = field_mismatch_after_run(0).norm();
    const double quadratic = field_mismatch_after_run(0, true).norm();
    check::require(quadratic < 0.3 * linear, "the quadratic point predictor must shrink the field mismatch");
}

// Next to an open wall and er0 the correction keeps the Dirichlet rows and
// reduces the mismatch of the components along the walls. Ez keeps the
// current of the particles absorbed during the step, which a point current
// does not carry (a corrector pass does).
void quadratic_predictor_at_walls() {
    for (const std::string mode : {"solv", "overwrite"}) {
        const Vector3R linear = field_mismatch_after_run(0, false, mode);
        const Vector3R quadratic = field_mismatch_after_run(0, true, mode);
        for (int d = 0; d < 2; ++d)
            check::require(quadratic[d] < 0.5 * linear[d],
                           "er0 " + mode + ": the quadratic point predictor must shrink the mismatch along the walls");
    }
}

// The trial current is added in colored cell tiles without atomics; each
// particle deposited on its own stencil and added in turn must give the same
// current. Odd tile counts and z tiles are covered by the box sizes.
void tiled_trial_current_matches_particle_deposit() {
    for (const Vector3I& cells : {Vector3I(9, 7, 10), Vector3I(4, 4, 4), Vector3I(13, 5, 3)}) {
        Domain domain;
        domain.init(cells, Vector3R(0.5, 0.7, 0.6));
        ParticlesArray sp(check::species("Electrons", -1, 1, 1, 6), domain);
        std::mt19937_64 rng(11);
        std::uniform_real_distribution<double> unit(0.0, 1.0);
        std::normal_distribution<double> normal(0.0, 0.2);
        const Vector3R size = domain.cell_size();
        for (int p = 0; p < 6 * cells.x() * cells.y() * cells.z(); ++p)
            sp.add_particle(Particle(Vector3R(cells.x() * size.x() * unit(rng), cells.y() * size.y() * unit(rng),
                                              cells.z() * size.z() * unit(rng)),
                                     Vector3R(normal(rng), normal(rng), normal(rng))));
        Field3d electric(domain.size(), 3), magnetic(domain.size(), 3);
        for (int i = 0; i < domain.size().x(); ++i)
            for (int j = 0; j < domain.size().y(); ++j)
                for (int k = 0; k < domain.size().z(); ++k)
                    for (int d = 0; d < 3; ++d) {
                        electric(i, j, k, d) = normal(rng);
                        magnetic(i, j, k, d) = normal(rng);
                    }
        const double dt = 1.2;
        Field3d tiled(domain.size(), 3), expected(domain.size(), 3);
        tiled.setZero();
        expected.setZero();
        deposit_trial_point_current<ShapeType::Quadratic>(sp, electric, magnetic, dt, tiled);

        const double qm = sp.charge() / sp.mass();
        for (int cell = 0; cell < sp.cells().capacity(); ++cell)
            for (const Particle& particle : sp.cells()(cell)) {
                const Vector3R coord = domain.to_cell_coordinates(particle.coord);
                const Vector3I point = checked_floor_index(coord);
                const Stencil3D<4> shape = make_deposition_stencil<Shape2>(coord);
                const Stencil3D<2> no = make_linear_stencil_at(coord, point);
                const Stencil3D<2> sh =
                    make_linear_stencil_at(coord, linear_half_shifted_origin(coord, point), Vector3R::Constant(0.5));
                Particle trial = particle;
                borisPusher::update_vEB(trial, qm, gather_quadratic_electric(electric, shape, sh),
                                        interpolateB(magnetic, no, sh), dt);
                CurrentBuffer<4> buffer;
                buffer.zero();
                decompose_quadratic_point_current(
                    shape, sh, 0.5 * sp.charge() * sp.mpw() * (particle.velocity + trial.velocity), buffer);
                flush_current_buffer(expected, buffer, to_storage_index(shape.origin));
            }
        check::require(
            (tiled.data() - expected.data()).cwiseAbs().maxCoeff() <= 1e-13 * expected.data().cwiseAbs().maxCoeff(),
            "tiled trial current equals the particle-by-particle deposit");
    }
}

void negative_pass_count_is_rejected() {
    char program[] = "corrector_passes";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation =
        build_simulation(settings(-1), {{"particles", nlohmann::json::array()}}, 1, argv);
    bool rejected = false;
    try {
        simulation->init();
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    check::require(rejected, "CorrectorPasses = -1 must be rejected");
}

void slow_orbits() {
    for (double strength : {10., 50., 100.}) {
        const auto uniform = [strength](const Vector3R&) {
            return corr_drift::Fields{{0.2, 0, 0.01}, {0, 0, strength}, {}, {}};
        };
        const corr_drift::Orbit orbit = corr_drift::push({}, 0.1, 0.01, -1, 1, 1, uniform);
        check::vector(orbit.displacement, {0, -0.2 / strength, 0.095}, 1e-14, "electric drift and midpoint motion");
        check::near(orbit.parallel, 0.09, 1e-14, "parallel acceleration");
        const auto gradient = [strength](const Vector3R& x) {
            return corr_drift::Fields{{}, {0, 0, strength + x.x()}, {1, 0, 0}, {}};
        };
        const corr_drift::Orbit grad = corr_drift::push({}, 0, 0.01, -1, 1, 1, gradient);
        check::near(grad.displacement.y(), -0.01 / strength, 1e-14, "electron grad-B sign");
    }
    // Frozen local curvature and twist. For u=0.2, m=2, q=-1,
    // B*_parallel=10-0.4*0.5 and v_y=-2*u^2*0.25/B*_parallel.
    const auto curved = [](const Vector3R&) { return corr_drift::Fields{{}, {0, 0, 10}, {}, {0, 0.25, 0.5}}; };
    const corr_drift::Orbit bend = corr_drift::push({}, 0.2, 0, -1, 2, 1, curved);
    check::vector(bend.displacement, {0, -0.02 / 9.8, 0.2}, 1e-14, "curvature drift and field twist");
    // On the mirror axis B=100+z^2, mu=0.005, omega_bounce=0.1.
    // Implicit midpoint rotates by 2 atan(omega_bounce dt / 2) per step.
    const auto mirror = [](const Vector3R& x) {
        return corr_drift::Fields{{}, {0, 0, 100 + x.z() * x.z()}, {0, 0, 2 * x.z()}, {}};
    };
    for (double dt : {4., 2., 1., 0.5, 0.25}) {
        Vector3R point{};
        double speed = 0.1;
        const double frequency = 2 * std::atan(0.05 * dt) / dt;
        for (int step = 1; step * dt <= 128; ++step) {
            const corr_drift::Orbit orbit = corr_drift::push(point, speed, 0.005, -1, 1, dt, mirror);
            point += orbit.displacement;
            speed = orbit.parallel;
            check::near(point.z(), std::sin(step * dt * frequency), 1e-11, "mirror bounce phase");
            check::near(speed * speed + 0.01 * point.z() * point.z(), 0.01, 1e-12, "mirror energy");
        }
        std::cout << "quadratic mirror dt " << dt << " relative frequency error " << 1 - frequency / 0.1 << "\n";
    }

    // xPIC ex11. A constant parallel force reverses the electron at t=100.
    const auto parallel_field = [](const Vector3R&) { return corr_drift::Fields{{0, 0, 4e-4}, {0, 0, 1}, {}, {}}; };
    double speed = 0.04;
    Vector3R point{};
    for (int step = 1; step <= 30; ++step) {
        const corr_drift::Orbit orbit = corr_drift::push(point, speed, 0.02, -1, 1, 10, parallel_field);
        point += orbit.displacement;
        speed = orbit.parallel;
        const double time = 10. * step;
        check::near(speed, 0.04 - 4e-4 * time, 1e-14, "parallel reversal");
        check::near(point.z(), time * (0.04 - 2e-4 * time), 1e-13, "parallel trajectory");
        check::near(0.5 * (speed * speed - 0.04 * 0.04), -4e-4 * point.z(), 1e-15, "parallel work");
    }
}

void periodic_drift() {
    nlohmann::json config = settings(0);
    config["DriftKinetic"] = true;
    config["ExternalFieldB"][0]["uniform_field"]["value"] = {0, 0, 50};
    config["ExternalFieldE"] = nlohmann::json::parse(R"([{"uniform_field":{"value":[0,1,0]}}])");
    const nlohmann::json particles = {
        {"particles", nlohmann::json::array({check::species("Minus", -1), check::species("Plus", 1)})}};
    char program[] = "periodic_drift";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation = build_simulation(config, particles, 1, argv);
    SimulationEcsimCorr& corr = dynamic_cast<SimulationEcsimCorr&>(*simulation);
    corr.init();
    // Equal opposite charges cancel the grid source. The guiding centers
    // cross the long periodic axis without sampling their Larmor orbits.
    for (const Species::value_type& entry : corr.species)
        entry.second->add_particle(Particle({79.99, 3, 19.99}, {0.1, 0.2, 0.1}));
    for (int step = 1; step <= 64; ++step) {
        corr.prepare_step(step);
        corr.make_step(step);
        const Vector3R expected{std::fmod(79.99 + 0.04 * step, 80.), 3, std::fmod(19.99 + 0.2 * step, 20.)};
        for (const Species::value_type& entry : corr.species) {
            const ParticlesArray& sp = *entry.second;
            check::equal(sp.get_total_num_of_particles(), int64_t(1), "periodic marker count");
            for (int cell = 0; cell < sp.size(); ++cell)
                for (const Particle& p : sp(cell))
                    check::vector(p.coord, expected, 1e-11, "periodic E cross B displacement");
        }
    }
}

// The two divergence-free Fourier modes give Bz=100-20 cos(kz)
// on x=4. Opposite charges on axis cancel the transport current.
// The continuum bounce obeys the pendulum equation for k z.
nlohmann::json mirror_settings() {
    nlohmann::json config = settings(0);
    config["Dt"] = 1.;
    config["DriftKinetic"] = true;
    config["NumCellsX"] = 32;
    config["NumCellsZ"] = 32;
    config["Dx"] = 0.25;
    config["Dz"] = 0.25;
    config["ExternalFieldB"] = nlohmann::json::parse(R"([
        {"uniform_field":{"value":[0,0,100]}},
        {"cosine_field":{"amplitude":[-10,0,10],"mode":[1,0,1]}},
        {"cosine_field":{"amplitude":[10,0,10],"mode":[1,0,-1]}}])");
    return config;
}

void grid_mirror() {
    const nlohmann::json config = mirror_settings();
    const nlohmann::json particles = {
        {"particles", nlohmann::json::array({check::species("Minus", -1), check::species("Plus", 1)})}};
    char program[] = "grid_mirror";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation = build_simulation(config, particles, 1, argv);
    SimulationEcsimCorr& corr = dynamic_cast<SimulationEcsimCorr&>(*simulation);
    corr.init();
    for (const Species::value_type& entry : corr.species)
        entry.second->add_particle(Particle({4, 3, 0}, {0.2, 0, 0.05}));
    const ParticlesArray& sp = *corr.species.at("Minus");
    const double k = std::acos(-1.) / 4;
    const double mu = 0.2 * 0.2 / (2 * 80);
    const double turn = std::acos(1 - 0.05 * 0.05 / (2 * mu * 20)) / k;
    const double time = std::comp_ellint_1(std::sin(0.5 * k * turn)) / (k * std::sqrt(mu * 20));
    double previous = 0.05;
    for (int step = 1; step <= 36; ++step) {
        corr.prepare_step(step);
        corr.make_step(step);
        for (int cell = 0; cell < sp.size(); ++cell) {
            for (const Particle& p : sp(cell)) {
                check::near(p.velocity.squaredNorm(), 0.0425, 1e-12, "mirror energy on the mesh");
                if (p.velocity.z() <= 0) {
                    const double crossing = step - 1 + previous / (previous - p.velocity.z());
                    // Resolve the bounce to one slow step and the turning
                    // position to the order of linear interpolation in B.
                    check::near(crossing, time, 1.0, "mirror time");
                    check::near(p.coord.z(), turn, turn * std::pow(k * 0.25, 2), "mirror position");
                    std::cout << "DK mirror time " << crossing << " expected " << time << "\n";
                    return;
                }
                previous = p.velocity.z();
            }
        }
    }
    throw std::runtime_error("no mirror reflection");
}

void drift_balance(bool nonuniform) {
    nlohmann::json config = settings(1);
    config["DriftKinetic"] = true;
    config["ExternalFieldB"][0]["uniform_field"]["value"] = {0, 0, 50};
    const nlohmann::json particles = {
        {"particles", nlohmann::json::array({thermal_species("Electrons", -1, 1), thermal_species("Ions", 1, 2)})}};
    if (nonuniform) {
        config["ExternalFieldB"].push_back(
            nlohmann::json::parse(R"({"cosine_field":{"amplitude":[0,0,5],"mode":[1,0,0]}})"));
        config["ExternalFieldE"] = nlohmann::json::parse(R"([{"uniform_field":{"value":[0,0.1,0.001]}}])");
    }
    char program[] = "drift_balance";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation = build_simulation(config, particles, 1, argv);
    SimulationEcsimCorr& corr = dynamic_cast<SimulationEcsimCorr&>(*simulation);
    corr.init();
    ParticlesArray& electrons = *corr.species.at("Electrons");
    electrons.add_particle(Particle({2, 3, 19.99}, {0.1, 0.2, 0.1}));
    const int64_t count = electrons.get_total_num_of_particles();
    // Independent scalar quadratic (S2) interpolation of Bz on x-shifted Yee faces.
    const auto perpendicular = [&](bool moment) {
        double sum = 0;
        for (int cell = 0; cell < electrons.size(); ++cell)
            for (const Particle& p : electrons(cell)) {
                const double u = p.coord.x() / 10 - 0.5;
                const int center = static_cast<int>(std::floor(u + 0.5));
                const double d = u - center;
                const double phase = std::acos(-1.) / 4;
                const double w0 = 0.5 * (0.5 - d) * (0.5 - d);
                const double w1 = 0.75 - d * d;
                const double w2 = 0.5 * (0.5 + d) * (0.5 + d);
                const double wave = w0 * std::cos((center - 0.5) * phase) + w1 * std::cos((center + 0.5) * phase) +
                                    w2 * std::cos((center + 1.5) * phase);
                const double strength = nonuniform ? 50 + 5 * wave : 50;
                sum += 0.5 * (p.velocity.x() * p.velocity.x() + p.velocity.y() * p.velocity.y()) /
                       (moment ? strength : 1.);
            }
        return sum;
    };
    const double initial = perpendicular(true);
    const double initial_energy = perpendicular(false);
    const double initial_kinetic = electrons.get_kinetic_energy();
    for (int step = 1; step <= STEPS; ++step) {
        corr.prepare_step(step);
        corr.make_step(step);
        Diagnostics values(corr.species);
        corr.diagnostic_values(values);
        const double kinetic = values.values.at("Electrons") + values.values.at("Ions");
        const double error = values.values.at("energyConserve") / kinetic;
        check::require(values.charge_continuity.has_value(), "missing drift continuity");
        std::cout << "DK energy " << error << " continuity " << values.charge_continuity->linf << " mu relative "
                  << perpendicular(true) / initial - 1 << "\n";
        check::near(error, 0, 1e-12, "drift energy balance");
        check::near(values.charge_continuity->linf, 0, 1e-12, "drift charge continuity");
        check::near(perpendicular(true) / initial, 1, 1e-12, "parallel correction preserves magnetic moment");
        if (nonuniform && step == 1) {
            check::require(std::abs(perpendicular(false) - initial_energy) > 1e-10, "magnetic energy must change");
            check::require(std::abs(electrons.get_kinetic_energy() - initial_kinetic) > 1e-10, "nonzero electron work");
        }
        check::require(electrons.get_total_num_of_particles() == count, "periodic crossing preserves markers");
    }
}

const Particle& single_marker(const ParticlesArray& sp) {
    check::equal(sp.get_total_num_of_particles(), int64_t(1), "one marker");
    for (int cell = 0; cell < sp.size(); ++cell)
        if (!sp(cell).empty())
            return sp(cell).front();
    throw std::runtime_error("marker lost");
}

void hybrid_loss_cone() {
    // At Bmin=80, Bmax=120 and v_perp=0.2 the critical |u| is sqrt(0.02).
    // The dilute pair keeps space-charge perturbations small, while the
    // electron and ion currents still enter the common field solve.
    for (double speed : {0.05, 0.17}) {
        nlohmann::json config = mirror_settings();
        config["DriftKinetic"] = {"Electrons"};
        const nlohmann::json particles = {
            {"particles", nlohmann::json::array({check::species("Electrons", -1, 1, 1e-8, 1),
                                                 check::species("Ions", 1, 1836, 1e-8, 1)})}};
        char program[] = "hybrid_mirror";
        char* argv[] = {program};
        std::unique_ptr<Simulation> simulation = build_simulation(config, particles, 1, argv);
        SimulationEcsimCorr& corr = dynamic_cast<SimulationEcsimCorr&>(*simulation);
        corr.init();
        ParticlesArray& electrons = *corr.species.at("Electrons");
        electrons.add_particle(Particle({4, 3, 0}, {0.2, 0, speed}));
        corr.species.at("Ions")->add_particle(Particle({4, 3, 0}, {0, 0, 0.001}));
        bool classified = false;
        for (int step = 1; step <= 45; ++step) {
            corr.prepare_step(step);
            corr.make_step(step);
            const Particle& p = single_marker(electrons);
            if (p.velocity.z() <= 0 || p.coord.z() >= 4) {
                const bool trapped = speed * speed < 0.02;
                check::require((p.velocity.z() <= 0) == trapped && (p.coord.z() < 4) == trapped, "mirror loss cone");
                std::cout << "hybrid mirror u=" << speed << " step=" << step << " z=" << p.coord.z() << "\n";
                classified = true;
                break;
            }
        }
        check::require(classified, "hybrid marker must reflect or reach the throat");
    }
}

// xPIC ex9 aligned geometry. A transverse guiding center stays at fixed x,
// so its drift in the continuous cosine field is constant for all 30 steps.
void nonlinear_gradient() {
    const double k = 2 * std::acos(-1.) / 20;
    const double x = 20. / 6;
    const double strength = 1 + 0.2 * std::cos(k * x);
    const double mu = 0.5 * 0.5 * 0.5 / strength;
    const double expected = 300 * mu * 0.2 * k * std::sin(k * x) / strength;
    for (int cells : {16, 32, 64, 128}) {
        nlohmann::json config = settings(1);
        config["NumCellsX"] = cells;
        config["Dx"] = 20. / cells;
        config["ExternalFieldB"] = nlohmann::json::parse(R"([
            {"uniform_field":{"value":[0,0,1]}},
            {"cosine_field":{"amplitude":[0,0,0.2],"mode":[1,0,0]}}])");
        char program[] = "gradient";
        char* argv[] = {program};
        std::unique_ptr<Simulation> simulation =
            build_simulation(config, {{"particles", nlohmann::json::array()}}, 1, argv);
        SimulationEcsimCorr& corr = dynamic_cast<SimulationEcsimCorr&>(*simulation);
        corr.init();
        const corr_drift::Guide guide(corr.domain, corr.bc_handler, corr.fieldBInit);
        const auto sample = [&](const Vector3R& position) { return guide.sample(corr.fieldE, position); };
        Vector3R point{x, 1, 0.75};
        for (int step = 1; step <= 30; ++step) {
            const corr_drift::Orbit orbit = corr_drift::push(point, 0, mu, -1, 1, 10, sample);
            point += orbit.displacement;
        }
        const double relative = (point.y() - 1) / expected - 1;
        std::cout << "grad B cells " << cells << " relative error " << relative << "\n";
        // Centered cell difference and linear interpolation both have O((k dx)^2) error.
        check::near(relative, 0, std::pow(k * 20 / cells, 2), "nonlinear magnetic drift");
    }
}

void measure_bounce(int cells, double dt) {
    const double k = std::acos(-1.) / 4;
    const double mu = 0.2 * 0.2 / (2 * 80);
    const double modulus = 0.05 / (2 * std::sqrt(mu * 20));
    const double period = 4 * std::comp_ellint_1(modulus) / (k * std::sqrt(mu * 20));
    const double spacing = 8. / cells;
    nlohmann::json config = mirror_settings();
    config["CorrectorPasses"] = 1;
    config["NumCellsX"] = cells;
    config["NumCellsZ"] = cells;
    config["Dx"] = spacing;
    config["Dz"] = spacing;
    config["Dt"] = dt;
    config["DriftKinetic"] = {"Electrons"};
    const nlohmann::json particles = {{"particles", nlohmann::json::array({check::species("Electrons", -1, 1, 1e-8, 1),
                                                                           check::species("Ions", 1, 1836, 1e-8, 1)})}};
    char program[] = "hybrid_bounce";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation = build_simulation(config, particles, 1, argv);
    SimulationEcsimCorr& corr = dynamic_cast<SimulationEcsimCorr&>(*simulation);
    corr.init();
    ParticlesArray& electrons = *corr.species.at("Electrons");
    electrons.add_particle(Particle({4, 3, 0}, {0.2, 0, 0.05}));
    corr.species.at("Ions")->add_particle(Particle({4, 3, 0}, {0, 0, 0.001}));
    double previous = 0;
    double crossing = 0;
    for (int step = 1; step * dt <= 128; ++step) {
        corr.prepare_step(step);
        try {
            corr.make_step(step);
        } catch (const std::runtime_error&) {
            std::cerr << "bounce failure at t=" << step * dt << " dt=" << dt << " cells=" << cells << "\n";
            throw;
        }
        const Particle& p = single_marker(electrons);
        const double z = std::remainder(p.coord.z(), 8.);
        if (previous < 0 && z >= 0) {
            check::require(crossing == 0 && p.velocity.z() > 0, "one upward crossing");
            crossing = dt * (step - 1 - previous / (z - previous));
        }
        previous = z;
    }
    std::cout << "hybrid bounce cells " << cells << " dt " << dt << " period " << crossing << " expected " << period
              << "\n";
    // Same spatial truncation scale as the first-turn test.
    check::near(crossing, period, period * std::pow(k * spacing, 2), "full hybrid bounce");
}

void hybrid_bounce() {
    for (double dt : {4., 2., 1., 0.5, 0.25}) measure_bounce(32, dt);
}

// At rest in a uniform guide the frozen matrix is the derivative of
// the actual trajectory current. A nonuniform probe distinguishes the
// transverse shapes even where several stencil nodes share a periodic owner.
void hybrid_response() {
    const nlohmann::json particles = {{"particles", nlohmann::json::array({check::species("Reduced", -2, 3, 0.7, 4),
                                                                           check::species("Kinetic", 1, 7, 1.4, 4)})}};
    for (int transverse : {1, 2, 6}) {
        nlohmann::json config = settings(1);
        config["NumCellsY"] = transverse;
        config["NumCellsZ"] = transverse;
        config["DriftKinetic"] = {"Reduced"};
        config["ExternalFieldB"][0]["uniform_field"]["value"] = {0.6, -0.3, 0.7};
        char program[] = "hybrid_response";
        char* argv[] = {program};
        std::unique_ptr<Simulation> simulation = build_simulation(config, particles, 1, argv);
        SimulationEcsimCorr& corr = dynamic_cast<SimulationEcsimCorr&>(*simulation);
        corr.init();
        ParticlesArray& reduced = *corr.species.at("Reduced");
        ParticlesArray& kinetic = *corr.species.at("Kinetic");
        const Domain& domain = corr.domain;
        const double dt = 2;
        const double width = 10. * transverse;
        for (const Vector3R& point : {Vector3R(0.1, 0.4, 0.7), Vector3R(79.9, width - 0.1, width - 0.6),
                                      Vector3R(15.7, 6.3, 2.8), Vector3R(48.2, 3.6, width - 1.3)}) {
            reduced.add_particle(Particle(point, {}));
            kinetic.add_particle(Particle(point + Vector3R(0.01, 0.05, 0.03), {}));
        }
        EcsimFieldSystem& system = corr.field_system;
        const corr_drift::Guide guide(domain, corr.bc_handler, corr.fieldBInit);
        std::map<std::string, corr_drift::Paths> paths;
        corr_drift::Paths& path = paths["Reduced"];
        corr_drift::assemble_response(system, corr.species, paths, domain, guide, dt);
        Field3d probe(system.unknowns());
        for (int i = 0; i < system.unknowns(); ++i) probe[i] = std::sin(1.7 * i) + 0.4 * std::cos(2.8 * i);
        const auto current = [&](double scale) {
            Field3d field(domain.size(), 3);
            system.prolong(probe, field);
            field *= scale;
            corr_drift::deposit_paths(reduced, guide, field, dt, corr.bc_handler.path_policy(reduced, domain), nullptr,
                                      path, true);
            Field3d total(domain.size(), 3);
            total.setZero();
            trial_push_and_deposit<SHAPE_CH>(kinetic, field, corr.fieldBInit, dt, total,
                                             corr.bc_handler.path_policy(kinetic, domain));
            total *= 0.5;
            total += reduced.currentOnGrid;
            corr.bc_handler.apply_to_fields(total, FieldType::CURRENT, domain);
            return system.restrict(total);
        };
        // Centered difference balances O(eps^2) and roundoff/eps.
        constexpr double eps = 1e-5;
        const Field3d plus = current(eps);
        const Field3d minus = current(-eps);
        const Field reference = dt / (4 * eps) * (plus.data() - minus.data());
        const Field actual = system.L * probe.data();
        check::require(reference.norm() > 0.01, "nonzero response");
        check::near((actual - reference).norm() / reference.norm(), 0, 1e-7, "hybrid current derivative");
    }
}

void hybrid_step() {
    nlohmann::json config = settings(1);
    config["DriftKinetic"] = {"Electrons"};
    config["ExternalFieldB"][0]["uniform_field"]["value"] = {0, 0, 50};
    const nlohmann::json electron = check::species("Electrons", -1, 1, 1, 1);
    const nlohmann::json particles = {
        {"particles", nlohmann::json::array({electron, check::species("Ions", 1, 1836, 1, 1)})}};
    char program[] = "hybrid_step";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation = build_simulation(config, particles, 1, argv);
    SimulationEcsimCorr& corr = dynamic_cast<SimulationEcsimCorr&>(*simulation);
    corr.init();
    ParticlesArray& electrons = *corr.species.at("Electrons");
    ParticlesArray& ions = *corr.species.at("Ions");
    const Vector3R start{0.25, 4, 6};
    electrons.add_particle(Particle(start, {0.2, 0, 0.05}));
    ions.add_particle(Particle(start, {0.02, 0, 0}));
    const double mu = 0.5 * 0.2 * 0.2 / 50;
    for (int step = 1; step <= 8; ++step) {
        corr.prepare_step(step);
        corr.make_step(step);
        const Particle& p = single_marker(electrons);
        // Independent scalar quadratic B-spline gather on periodic Yee faces.
        const auto sample_b_s2 = [&](const Field3d& field, const Vector3R& pos) {
            const Vector3R r = pos / 10.;
            const int n[3] = {8, 2, 2};
            Vector3R result(0, 0, 0);
            for (int c = 0; c < 3; ++c) {
                int idx[3][3];
                double w[3][3];
                for (int a = 0; a < 3; ++a) {
                    const double u = r[a] - (a == c ? 0.0 : 0.5);
                    const int center = static_cast<int>(std::floor(u + 0.5));
                    const double d = u - center;
                    w[a][0] = 0.5 * (0.5 - d) * (0.5 - d);
                    w[a][1] = 0.75 - d * d;
                    w[a][2] = 0.5 * (0.5 + d) * (0.5 + d);
                    for (int m = 0; m < 3; ++m) {
                        int wrapped = (center - 1 + m) % n[a];
                        if (wrapped < 0)
                            wrapped += n[a];
                        idx[a][m] = wrapped + GHOST_CELLS;
                    }
                }
                double sum = 0;
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                        for (int k = 0; k < 3; ++k)
                            sum += w[0][i] * w[1][j] * w[2][k] * field(idx[0][i], idx[1][j], idx[2][k], c);
                result[c] = sum;
            }
            return result;
        };
        const Field3d total_b = corr.fieldBInit + corr.fieldBn;
        const Vector3R b = sample_b_s2(total_b, p.coord);
        const Vector3R perp = p.velocity - p.velocity.dot(b) * b / b.squaredNorm();
        check::near(0.5 * perp.squaredNorm() / b.norm(), mu, 1e-14, "mu in accepted total field");
        Diagnostics values(corr.species);
        corr.diagnostic_values(values);
        const double error =
            values.values.at("energyConserve") / (values.values.at("Electrons") + values.values.at("Ions"));
        check::require(values.charge_continuity.has_value(), "missing hybrid continuity");
        std::cout << "hybrid energy " << error << " continuity " << values.charge_continuity->linf << "\n";
        check::near(error, 0, 1e-12, "hybrid energy");
        check::near(values.charge_continuity->linf, 0, 1e-12, "hybrid continuity");
        if (step != 1)
            continue;
        // A dilute ion rotates by the Boris angle up to O(dt E / m).
        // Bound its displacement error using the maximum predicted field.
        const double t = 50. / 1836;
        const Vector3R rotated{0.02 * (1 - t * t) / (1 + t * t), -0.04 * t / (1 + t * t), 0};
        const double bound = 2 * std::sqrt(3.) * corr.fieldEp.data().cwiseAbs().maxCoeff() / 1836;
        check::require(bound < 1e-4, "ion orbit test resolves the rotation");
        check::vector(single_marker(ions).coord, start + Vector3R(0.02, 0, 0) + rotated, bound + 1e-13,
                      "ion half paths");

        // Subtract a scalar reference path. The remaining current is curl_B M
        // of the endpoint-averaged quadratic dipole density with betatron_direction.
        ParticlesArray reference(electron, corr.domain);
        reference.add_particle(Particle(start, (p.coord - start) / 2.));
        Field3d free(corr.domain.size(), 3);
        free.setZero();
        coupling::drift_and_deposit_current_reference<SHAPE_CH>(reference, 2, free,
                                                                corr.bc_handler.path_policy(reference, corr.domain));
        corr.bc_handler.apply_to_fields(free, FieldType::CURRENT, corr.domain);
        const Field3d curl = electrons.currentOnGrid - free;
        const Field3d trial_bend = corr.fieldBInit + (corr.fieldB - 2.0 * (corr.maxwell.curlE * corr.fieldEp));
        const Vector3R dir0 =
            corr_drift::betatron_direction(sample_b_s2(corr.fieldBInit, start), sample_b_s2(trial_bend, start));
        const Vector3R dir1 =
            corr_drift::betatron_direction(sample_b_s2(corr.fieldBInit, p.coord), sample_b_s2(trial_bend, p.coord));
        const auto s2_periodic = [](double u, int index, int period) {
            double total = 0;
            for (int shift = -1; shift <= 1; ++shift) total += Shape2(u - (index + shift * period));
            return total;
        };
        const auto moment_at = [&](int i, int j, int k, int c) {
            const Vector3R r0 = start / 10.;
            const Vector3R r1 = p.coord / 10.;
            const double ox = c == 0 ? 0.0 : 0.5;
            const double oy = c == 1 ? 0.0 : 0.5;
            const double oz = c == 2 ? 0.0 : 0.5;
            const double w0 =
                s2_periodic(r0.x() - ox, i, 8) * s2_periodic(r0.y() - oy, j, 2) * s2_periodic(r0.z() - oz, k, 2);
            const double w1 =
                s2_periodic(r1.x() - ox, i, 8) * s2_periodic(r1.y() - oy, j, 2) * s2_periodic(r1.z() - oz, k, 2);
            return -0.5 * mu * (dir0[c] * w0 + dir1[c] * w1);
        };
        double magnetic_work = 0;
        double field_work = 0;
        for (int i = 0; i < 8; ++i)
            for (int j = 0; j < 2; ++j)
                for (int k = 0; k < 2; ++k) {
                    const int x = i + GHOST_CELLS;
                    const int y = j + GHOST_CELLS;
                    const int z = k + GHOST_CELLS;
                    const int im = (i + 7) % 8;
                    const int jm = (j + 1) % 2;
                    const int km = (k + 1) % 2;
                    check::near(curl(x, y, z, 0),
                                (moment_at(i, j, k, 2) - moment_at(i, jm, k, 2)) / 10 -
                                    (moment_at(i, j, k, 1) - moment_at(i, j, km, 1)) / 10,
                                1e-14, "curl M x");
                    check::near(curl(x, y, z, 1),
                                (moment_at(i, j, k, 0) - moment_at(i, j, km, 0)) / 10 -
                                    (moment_at(i, j, k, 2) - moment_at(im, j, k, 2)) / 10,
                                1e-14, "curl M y");
                    check::near(curl(x, y, z, 2),
                                (moment_at(i, j, k, 1) - moment_at(im, j, k, 1)) / 10 -
                                    (moment_at(i, j, k, 0) - moment_at(i, jm, k, 0)) / 10,
                                1e-14, "curl M z");
                    for (int d = 0; d < 3; ++d) {
                        magnetic_work -= moment_at(i, j, k, d) * corr.fieldBn(x, y, z, d);
                        field_work += curl(x, y, z, d) * corr.fieldEn(x, y, z, d);
                    }
                }
        check::require(std::abs(magnetic_work) > 1e-14, "nonzero magnetization work");
        check::near(field_work, magnetic_work, 1e-15, "dt E_mid curl M = -M delta B");
    }
}

void invalid_drift_species() {
    for (const nlohmann::json& selection :
         nlohmann::json::parse(R"([[],["Typo"],["Gas"],["Electrons","Electrons"]])")) {
        nlohmann::json config = settings(0);
        config["DriftKinetic"] = selection;
        const nlohmann::json particles = {
            {"particles", nlohmann::json::array({check::species("Electrons"), check::species("Gas", 0)})}};
        char program[] = "invalid_drift";
        char* argv[] = {program};
        bool rejected = false;
        try {
            std::unique_ptr<Simulation> simulation = build_simulation(config, particles, 1, argv);
            simulation->init();
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        check::require(rejected, "invalid DriftKinetic selection");
    }
}

void discrete_gradient_and_betatron() {
    nlohmann::json config = settings(1);
    config["NumCellsX"] = 6;
    config["NumCellsY"] = 6;
    config["NumCellsZ"] = 6;
    config["Dx"] = 1.0;
    config["Dy"] = 1.0;
    config["Dz"] = 1.0;
    config["DriftKinetic"] = {"Electrons"};
    const nlohmann::json particles = {{"particles", nlohmann::json::array({check::species("Electrons", -1, 1, 1, 1)})}};
    char program[] = "discrete_grad";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation = build_simulation(config, particles, 1, argv);
    SimulationEcsimCorr& corr = dynamic_cast<SimulationEcsimCorr&>(*simulation);
    corr.init();
    const Domain& domain = corr.domain;
    const Vector3I size = domain.size();
    Field3d b_start(size, 3);
    Field3d b_end(size, 3);
    Field3d e_mid(size, 3);
    // Construct a genuinely 3D, non-uniform magnetic field and a large Faraday
    // rotation dB = -dt curl_E E_mid with |dB_perp| ~ 0.3 |B|.
    const double two_pi = 2.0 * std::acos(-1.0);
    for (int i = 0; i < size.x(); ++i)
        for (int j = 0; j < size.y(); ++j)
            for (int k = 0; k < size.z(); ++k) {
                const double x = (i - GHOST_CELLS) * two_pi / 6.0;
                const double y = (j - GHOST_CELLS) * two_pi / 6.0;
                const double z = (k - GHOST_CELLS) * two_pi / 6.0;
                b_start(i, j, k, 0) = 0.25 * std::sin(y + z);
                b_start(i, j, k, 1) = 0.2 * std::cos(x - z);
                b_start(i, j, k, 2) = 1.0 + 0.15 * std::cos(x) + 0.1 * std::sin(y) + 0.12 * std::cos(z);
                e_mid(i, j, k, 0) = 0.18 * std::sin(z) + 0.09 * std::cos(y);
                e_mid(i, j, k, 1) = -0.15 * std::cos(x + z);
                e_mid(i, j, k, 2) = 0.12 * std::sin(x - y);
            }
    const double dt = 2.0;
    const Field3d delta_b = -dt * (corr.maxwell.curlE * e_mid);
    b_end = b_start + delta_b;
    const Field3d b_mid = 0.5 * (b_start + b_end);
    const corr_drift::Guide guide(domain, corr.bc_handler, b_mid, &b_start, &b_end);
    const Field3d zero_e(size, 3);
    const Vector3R start(1.37, 2.81, 4.19);
    const Vector3R start_r = guide.wrapped_cell_coordinate(start);
    const corr_drift::MagneticPoint pt0 = guide.magnetic_point(start);
    const corr_drift::StrengthPair p0 = guide.evaluate_pair(pt0);
    // Test both large knot-crossing displacements and tiny displacements.
    for (const Vector3R& dr : {Vector3R(0.63, -0.47, 0.58), Vector3R(1e-11, -3e-12, 2e-11), Vector3R(0.4, 0.0, 0.0)}) {
        const corr_drift::Fields f = guide.sample_step(zero_e, start, dr, start_r, pt0, p0);
        const corr_drift::StrengthPair p1 = guide.evaluate_pair(guide.magnetic_point(start + dr));
        const double expected_spatial = 0.5 * (corr_drift::strength_difference(p0.start, p1.start) +
                                               corr_drift::strength_difference(p0.end, p1.end));
        check::near(f.grad_strength.dot(dr), expected_spatial, 1e-14, "Itoh-Abe discrete gradient identity");
    }
    // Verify exact betatron work under large transverse B rotation:
    // dt <E_mid, curl_B M> = -<dB, M> = mu * delta_B_temporal to machine precision.
    const Vector3R dr(0.42, -0.31, 0.27);
    const Vector3R end = start + dr;
    const corr_drift::StrengthPair p1 = guide.evaluate_pair(guide.magnetic_point(end));
    const double mu = 0.7;
    Field3d moment(size, 3);
    moment.setZero();
    corr_drift::deposit_moment(moment, guide.deposit_point(start),
                               (-0.5 * mu) * corr_drift::betatron_direction(p0.start, p0.end));
    corr_drift::deposit_moment(moment, guide.deposit_point(end),
                               (-0.5 * mu) * corr_drift::betatron_direction(p1.start, p1.end));
    corr.bc_handler.apply_to_fields(moment, FieldType::CURRENT, domain);
    const Field3d curl_m = corr.maxwell.curlB * moment;
    const IndexRange active = corr.bc_handler.active_range(domain.grid);
    const double work_e = dt * dot_product_sum(e_mid, curl_m, active);
    const double work_b = -dot_product_sum(delta_b, moment, active);
    const double expected_temporal = mu * 0.5 * ((p0.end.norm() - p0.start.norm()) + (p1.end.norm() - p1.start.norm()));
    check::require(std::abs(expected_temporal) > 1e-3, "nonzero betatron heating under rotation");
    check::near(work_e, work_b, 1e-14, "periodic curl_B / curl_E adjointness under rotation");
    check::near(work_b, expected_temporal, 1e-14, "exact betatron work to all orders in delta B");

    // Near-aligned velocity and zero-mu encoding in finish_paths.
    ParticlesArray& electrons = *corr.species.at("Electrons");
    const Vector3R b_at = guide.magnetic(start).normalized();
    const Vector3R tiny_perp = b_at.cross(Vector3R(1, 0, 0)).normalized();
    electrons.add_particle(Particle(start, 0.3 * b_at + 1e-14 * tiny_perp));
    electrons.add_particle(Particle(start, 0.2 * b_at));
    corr_drift::Paths paths;
    paths.first.assign(electrons.size() + 1, 0);
    for (int c = 0; c < electrons.size(); ++c) paths.first[c + 1] = paths.first[c] + electrons(c).size();
    paths.endpoints = {{start, 0.3, 0.05}, {start, 0.2, 0.0}};
    const double b_strength = guide.magnetic(start).norm();
    const double delta_k = 0.05 * b_strength - 0.5 * 1e-28;
    corr_drift::finish_paths(electrons, paths, guide, delta_k);
    int seen = 0;
    for (int c = 0; c < electrons.size(); ++c)
        for (const Particle& p : electrons(c)) {
            if (seen == 0) {
                check::near(p.velocity.dot(b_at), 0.3, 1e-13, "near-aligned finish_paths preserves parallel speed");
                const Vector3R vp = p.velocity - p.velocity.dot(b_at) * b_at;
                check::near(0.5 * vp.squaredNorm() / b_strength, 0.05, 1e-13, "near-aligned finish_paths preserves mu");
            } else {
                check::near(p.velocity.dot(b_at), 0.2, 1e-14, "zero-mu finish_paths preserves parallel speed");
                const Vector3R vp = p.velocity - p.velocity.dot(b_at) * b_at;
                check::near(vp.norm(), 0.0, 1e-15, "zero-mu finish_paths keeps zero perpendicular speed");
            }
            ++seen;
        }
    check::equal(seen, 2, "two finish_paths markers");
}

void mirror_second_reflection() {
    // Previously failed at t=87.5 (second turn) due to mirror-force work defect.
    nlohmann::json config = mirror_settings();
    config["NumCellsX"] = 64;
    config["NumCellsZ"] = 64;
    config["Dx"] = 8.0 / 64.0;
    config["Dz"] = 8.0 / 64.0;
    config["Dt"] = 0.5;
    config["DriftKinetic"] = true;
    const nlohmann::json particles = {
        {"particles", nlohmann::json::array({check::species("Minus", -1), check::species("Plus", 1)})}};
    char program[] = "mirror_64";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation = build_simulation(config, particles, 1, argv);
    SimulationEcsimCorr& corr = dynamic_cast<SimulationEcsimCorr&>(*simulation);
    corr.init();
    for (const Species::value_type& entry : corr.species)
        entry.second->add_particle(Particle({4, 3, 0}, {0.2, 0, 0.05}));
    const ParticlesArray& sp = *corr.species.at("Minus");
    const double k = std::acos(-1.) / 4;
    const double mu = 0.2 * 0.2 / (2 * 80);
    const double period = 4 * std::comp_ellint_1(0.05 / (2 * std::sqrt(mu * 20))) / (k * std::sqrt(mu * 20));
    double previous = 0;
    double crossing = 0;
    for (int step = 1; step <= 256; ++step) {
        corr.prepare_step(step);
        corr.make_step(step);
        const Particle& p = single_marker(sp);
        check::near(p.velocity.squaredNorm(), 0.0425, 1e-12, "64-cell mirror energy across both reflections");
        const double z = std::remainder(p.coord.z(), 8.);
        if (previous < 0 && z >= 0)
            crossing = 0.5 * (step - 1 - previous / (z - previous));
        previous = z;
    }
    check::near(crossing, period, period * std::pow(k * (8.0 / 64.0), 2), "64-cell full mirror bounce period");
}

void scenarios() {
    check::scenario("Itoh-Abe discrete gradient, betatron rotation work and near-aligned axis",
                    discrete_gradient_and_betatron);
    check::scenario("64-cell mirror full bounce across both reflections", mirror_second_reflection);
    check::scenario("Hybrid current derivative", hybrid_response);
    check::scenario("Nonlinear grad B on Yee faces", nonlinear_gradient);
    check::scenario("Hybrid mirror loss cone", hybrid_loss_cone);
    check::scenario("Hybrid Boris and guiding centers with magnetization", hybrid_step);
    check::scenario("Hybrid species selection rejects invalid names", invalid_drift_species);
    check::scenario("Drift-kinetic mirror on the Yee grid", grid_mirror);
    check::scenario("Drift-kinetic periodic E cross B", periodic_drift);
    check::scenario("Drift-kinetic slow orbits", slow_orbits);
    check::scenario("Drift-kinetic corrected step", [] { drift_balance(false); });
    check::scenario("Drift-kinetic electric and magnetic work", [] { drift_balance(true); });
    check::scenario("ECSIM-Corr: corrector passes shrink the predicted-field mismatch", passes_shrink_field_mismatch);
    check::scenario("ECSIM-Corr: the quadratic point predictor shrinks the predicted-field mismatch",
                    quadratic_predictor_shrinks_field_mismatch);
    check::scenario("ECSIM-Corr: the quadratic point predictor next to an open wall and er0",
                    quadratic_predictor_at_walls);
    check::scenario("ECSIM-Corr: the tiled trial current equals a particle-by-particle deposit",
                    tiled_trial_current_matches_particle_deposit);
    check::scenario("ECSIM-Corr: a negative corrector pass count is rejected", negative_pass_count_is_rejected);
}
}   // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--bounce-scan")
        return check::run(hybrid_bounce);
    if (argc == 4 && std::string(argv[1]) == "--bounce")
        return check::run([&]() {
            const int cells = std::stoi(argv[2]);
            const double dt = std::stod(argv[3]);
            check::require(cells >= 4 && cells % 2 == 0 && dt > 0 && dt <= 4 && dt >= 0.01,
                           "use an even grid and a resolved bounce step");
            measure_bounce(cells, dt);
        });
    if (argc != 1) {
        std::cerr << "usage: corrector_passes [--bounce-scan | --bounce CELLS DT]\n";
        return 2;
    }
    return check::run(scenarios);
}
