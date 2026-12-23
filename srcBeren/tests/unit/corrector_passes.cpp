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
#include "simulation/ecsim_corr/algorithms_ecsim_corr.h"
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
                                  const std::string& er0_mode = "", bool image_z = false) {
    const nlohmann::json particles = {
        {"particles", nlohmann::json::array({thermal_species("Electrons", -1, 1), thermal_species("Ions", 1, 100)})}};
    char program[] = "corrector_passes";
    char* argv[] = {program};
    auto config = settings(corrector_passes, quadratic_predictor, er0_mode);
    if (image_z) {
        config["ImageZ"] = true;
        config["ImageZZeroGather"] = true;
        config["NumCellsZ"] = 4;
        config["Boundary_conditions"][0] = nlohmann::json::parse(R"({"open":[{"face":"XMIN"},{"face":"XMAX"}]})");
        config["Boundary_conditions"][1] = nlohmann::json::parse(R"({"open":[{"face":"YMIN"},{"face":"YMAX"}]})");
    }
    std::unique_ptr<Simulation> simulation = build_simulation(config, particles, 1, argv);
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
        if (er0_mode.empty()) {
            check::near(values.values.at("energyConserve") / kinetic, 0, 1e-12, "energy balance of the corrected step");
        }
        check::require(values.charge_continuity.has_value(), "continuity was requested on every step");
        check::near(values.charge_continuity->linf, 0, 1e-12, "charge continuity of the corrected step");
        for (const ElectricDirichletEntry& entry : corr.bc_handler.electric_dirichlet(corr.domain)) {
            check::near(corr.fieldEp[entry.row], entry.value, 0, "the predicted field keeps the er0 Dirichlet values");
        }
    }
    const Field3d mismatch = 0.5 * (corr.fieldE + corr.fieldEn) - corr.fieldEp;
    Vector3R norms(0, 0, 0);
    const Vector3I size = mismatch.sizes();
    for (int i = 0; i < size.x(); ++i) {
        for (int j = 0; j < size.y(); ++j) {
            for (int k = 0; k < size.z(); ++k) {
                for (int d = 0; d < 3; ++d) {
                    norms[d] += mismatch(i, j, k, d) * mismatch(i, j, k, d);
                }
            }
        }
    }
    for (int d = 0; d < 3; ++d) {
        norms[d] = std::sqrt(norms[d]);
    }
    return norms;
}

void passes_shrink_field_mismatch() {
    std::array<double, 3> mismatch;
    for (int passes = 0; passes < 3; ++passes) {
        mismatch[passes] = field_mismatch_after_run(passes).norm();
    }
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
        for (int d = 0; d < 2; ++d) {
            check::require(quadratic[d] < 0.5 * linear[d],
                           "er0 " + mode + ": the quadratic point predictor must shrink the mismatch along the walls");
        }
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
        for (int p = 0; p < 6 * cells.x() * cells.y() * cells.z(); ++p) {
            sp.add_particle(Particle(Vector3R(cells.x() * size.x() * unit(rng), cells.y() * size.y() * unit(rng),
                                              cells.z() * size.z() * unit(rng)),
                                     Vector3R(normal(rng), normal(rng), normal(rng))));
        }
        Field3d electric(domain.size(), 3), magnetic(domain.size(), 3);
        for (int i = 0; i < domain.size().x(); ++i) {
            for (int j = 0; j < domain.size().y(); ++j) {
                for (int k = 0; k < domain.size().z(); ++k) {
                    for (int d = 0; d < 3; ++d) {
                        electric(i, j, k, d) = normal(rng);
                        magnetic(i, j, k, d) = normal(rng);
                    }
                }
            }
        }
        const double dt = 1.2;
        Field3d tiled(domain.size(), 3), expected(domain.size(), 3);
        tiled.setZero();
        expected.setZero();
        deposit_trial_point_current<ShapeType::Quadratic>(sp, electric, magnetic, dt, tiled);

        const double qm = sp.charge() / sp.mass();
        for (int cell = 0; cell < sp.cells().capacity(); ++cell) {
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
        }
        check::require(
            (tiled.data() - expected.data()).cwiseAbs().maxCoeff() <= 1e-13 * expected.data().cwiseAbs().maxCoeff(),
            "tiled trial current equals the particle-by-particle deposit");
    }
}

void expect_rejected(const nlohmann::json& config, const std::string& reason) {
    char program[] = "corrector_passes";
    char* argv[] = {program};
    std::unique_ptr<Simulation> simulation =
        build_simulation(config, {{"particles", nlohmann::json::array()}}, 1, argv);
    bool rejected = false;
    try {
        simulation->init();
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    check::require(rejected, reason);
}

void scenarios() {
    check::scenario("ImageZ keeps continuity and prescribed fields through a corrector pass",
                    [] { field_mismatch_after_run(1, true, "solv", true); });
    check::scenario("ECSIM-Corr: corrector passes shrink the predicted-field mismatch", passes_shrink_field_mismatch);
    check::scenario("ECSIM-Corr: the quadratic point predictor shrinks the predicted-field mismatch",
                    quadratic_predictor_shrinks_field_mismatch);
    check::scenario("ECSIM-Corr: the quadratic point predictor next to an open wall and er0",
                    quadratic_predictor_at_walls);
    check::scenario("ECSIM-Corr: the tiled trial current equals a particle-by-particle deposit",
                    tiled_trial_current_matches_particle_deposit);
    check::scenario("ECSIM-Corr: a negative corrector pass count is rejected",
                    [] { expect_rejected(settings(-1), "CorrectorPasses = -1 must be rejected"); });
    check::scenario("ImageZ requires matching flags and absorbing end faces", [] {
        auto config = settings(0);
        config["NumCellsZ"] = 4;
        config["ImageZ"] = true;
        config["Boundary_conditions"] = nlohmann::json::parse(R"([{"open":[{"face":"ZMIN"},{"face":"ZMAX"}]}])");
        expect_rejected(config, "mirror gather is unsupported");
        config["ImageZZeroGather"] = true;
        config["Boundary_conditions"][0]["open"].erase(1);
        expect_rejected(config, "missing upper electrode");
    });
}
}   // namespace

int main() {
    return check::run(scenarios);
}
