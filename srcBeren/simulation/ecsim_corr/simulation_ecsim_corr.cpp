// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim_corr.h"

#include <functional>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

#include "algorithms_ecsim_corr.h"
#include "coupling/current.h"
#include "diagnostics/DensityMeasurements.h"
#include "diagnostics/Diagnostic.h"
#include "diagnostics/EnergyMeasurements.h"
#include "fields/Coil.h"
#include "fields/Damping.h"
#include "fields/solverSLE.h"
#include "grid/domain.h"
#include "io/recovery.h"
#include "io/text_input.h"
#include "particles/particle_array.h"
#include "runtime/log_macros.h"
#include "runtime/profiler.h"
#include "simulation/ecsim/algorithms_ecsim.h"
#include "utils/containers.h"

void SimulationEcsimCorr::init_fields() {
    SimulationEcsimBase::init_fields();
    corrector_passes_ = system_config.value("CorrectorPasses", 0);
    if (corrector_passes_ < 0)
        throw std::invalid_argument("CorrectorPasses must not be negative");
    quadratic_point_predictor_ = system_config.value("QuadraticPointPredictor", false);
    fieldJe.resize(domain.size(), 3);
    fieldJe.setZero();
}

void SimulationEcsimCorr::prepare_step(int timestep) {
    SimulationEcsimBase::prepare_step(timestep);
    fieldJe.setZero();
}

SimulationEcsimCorr::SecondHalfStepResults SimulationEcsimCorr::advance_velocities_and_deposit_second_half_current() {
    RECORD_TIMER;
    const double dt = dt_;

    fieldBFull = fieldB + fieldBInit;
    Field3d fieldE_full = fieldEp + fieldE_external;

    SecondHalfStepResults second_half_step;
    for (auto& kv : charged_species) {
        auto& sp = kv.second.get();
        auto& result = second_half_step[sp.name()];
        fused_push_and_deposit<SHAPE_CH>(sp, fieldE_full, fieldBFull, dt, 0.5 * dt, sp.currentOnGrid,
                                         result.predictor_power,
                                         bc_handler.path_policy(sp, domain, &result.boundary_events));
        sp.currentOnGrid *= 0.5;
        bc_handler.apply_to_fields(sp.currentOnGrid, FieldType::CURRENT, domain);
    }

    return second_half_step;
}

SimulationEcsimCorr::MidpointStates SimulationEcsimCorr::save_midpoint_states() const {
    RECORD_TIMER;
    MidpointStates states;
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        const ParticlesArray& sp = kv.second.get();
        states.emplace(kv.first, MidpointState{sp.cells(), sp.currentOnGrid});
    }
    return states;
}

void SimulationEcsimCorr::restore_midpoint_states(const MidpointStates& states) {
    RECORD_TIMER;
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        ParticlesArray& sp = kv.second.get();
        const MidpointState& state = states.at(kv.first);
        sp.cells() = state.cells;
        sp.currentOnGrid = state.current;
    }
}

namespace {
// Point current of a trial Boris push from the midpoint particles, deposited
// with the compatible weights (linear along the component, quadratic across).
void deposit_compatible_point_current(const ParticlesArray& species, const Field3d& electric, const Field3d& magnetic,
                                      double dt, Field3d& current) {
    const Domain& domain = species.get_domain();
    const GridNodeView<const Field3d> e(electric);
    const GridNodeView<const Field3d> b(magnetic);
    const Array3D<std::vector<Particle>>& cells = species.cells();
    const double weight = species.charge() * species.mpw();
    const double qm = species.charge() / species.mass();
#pragma omp parallel for schedule(dynamic, 64)
    for (int bin = 0; bin < cells.capacity(); ++bin) {
        const std::vector<Particle>& particles = cells(bin);
        if (particles.empty())
            continue;
        const Vector3I cell = checked_floor_index(domain.to_cell_coordinates(particles.front().coord));
        const Vector3I origin = deposition_origin(cell);
        CurrentBuffer<4> buffer;
        buffer.zero();
        for (const Particle& first : particles) {
            const Vector3R coord = domain.to_cell_coordinates(first.coord);
            const Stencil3D<2> no = make_linear_stencil_at(coord, cell);
            const Stencil3D<2> sh =
                make_linear_stencil_at(coord, linear_half_shifted_origin(coord, cell), Vector3R::Constant(0.5));
            const Stencil3D<3> quadratic = make_point_stencil<ShapeType::Quadratic>(coord);
            Particle last = first;
            borisPusher::update_vEB(last, qm, gather_quadratic_electric(e, quadratic, sh), interpolateB(b, no, sh), dt);
            const Vector3R value = (0.5 * weight) * (first.velocity + last.velocity);
            for (int d = 0; d < 3; ++d) {
                const Axis along = static_cast<Axis>(d);
                const Axis across_a = static_cast<Axis>((d + 1) % 3);
                const Axis across_b = static_cast<Axis>((d + 2) % 3);
                Vector3I index;
                for (int i = 0; i < 2; ++i) {
                    index[along] = sh.node(i, along) - origin[along];
                    for (int j = 0; j < 3; ++j) {
                        index[across_a] = quadratic.node(j, across_a) - origin[across_a];
                        for (int k = 0; k < 3; ++k) {
                            index[across_b] = quadratic.node(k, across_b) - origin[across_b];
                            buffer(index.x(), index.y(), index.z(), d) +=
                                value[d] * sh(i, along) * quadratic(j, across_a) * quadratic(k, across_b);
                        }
                    }
                }
            }
        }
        flush_current_buffer(current, buffer, to_storage_index(origin));
    }
}
}   // namespace

// The predictor current Jp and the response L use the linear shape, while the
// particles feel the compatible quadratic-across force. The mismatch acts as a
// hyper-resistivity on the transverse field. One quasi-Newton step replaces the
// linear point current by the compatible one, with I-M+L as the approximate
// derivative; the trajectory current and the scheme's conservation are untouched.
void SimulationEcsimCorr::refine_quadratic_point_predictor(const Operator& predictor, bool check) {
    RECORD_TIMER;
    const double dt = dt_;
    const std::function<Field3d()> residual = [&]() -> Field3d {
        const Field3d electric = fieldEp + fieldE_external;
        Field3d current = Field3d::Zero(domain.size(), 3);
        for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species)
            deposit_compatible_point_current(entry.second.get(), electric, fieldBFull, dt, current);
        bc_handler.apply_to_fields(current, FieldType::CURRENT, domain);
        return 0.5 * dt * field_system.restrict(fieldJp - current) + field_system.L * field_system.restrict(electric);
    };
    const Field3d rhs = residual();
    const double before = rhs.norm();
    if (before == 0)
        return;
    Field3d zero = rhs;
    zero.setZero();
    Field3d update = zero;
    const double error = solve_linear_system<BicgstabSolver<Field3d>>(predictor, rhs, update, zero);
    Field3d correction(domain.size(), 3);
    field_system.prolong(update, correction);
    fieldEp += correction;
    bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
    LOG_STEP("  quadratic predictor: initial residual=" << before << " solver error=" << error << "\n");
    if (check) {
        const Field3d after = residual() - predictor * update;
        LOG_STEP("  quadratic predictor check: relative residual=" << after.norm() / before << "\n");
    }
}

// Particles are pushed by the predicted field E', while E^{n+1} follows from
// their Esirkepov current, so E' differs from (E^n+E^{n+1})/2. One quasi-Newton
// step towards equality, with the ECSIM response L standing for the derivative
// of that current: (I-M+L) dE = (I-M) ((E^n+E^{n+1})/2 - E').
void SimulationEcsimCorr::refine_predicted_field() {
    RECORD_TIMER;
    // Solved on the field unknowns, like the predictor; fixed components keep E'.
    const Field3d mismatch = field_system.restrict(0.5 * (fieldE + fieldEn) - fieldEp);
    const Field3d rhs = field_system.IM * mismatch;
    if (rhs.norm() == 0.0)
        return;
    const Operator A = parallelSparseSum(field_system.IM, field_system.L);
    Field3d solution = mismatch;
    const double err = solve_linear_system<BicgstabSolver<Field3d>>(A, rhs, solution, mismatch);
    LOG_STEP("  corrector pass: |E_mid-E'|=" << mismatch.norm() << " solver error=" << err << "\n");
    Field3d correction(domain.size(), 3);
    field_system.prolong(solution, correction);
    fieldEp = fieldEp + correction;
    bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
}

// v^n -> v^{n+1} in the predicted field, x^{n+1/2} -> x^{n+1}, then E^{n+1}
// from the current deposited along both half-paths.
SimulationEcsimCorr::SecondHalfStepResults SimulationEcsimCorr::push_velocities_and_solve_endpoint_field() {
    SecondHalfStepResults second_half_step = advance_velocities_and_deposit_second_half_current();
    collect_current(fieldJe);
    solve_electric_field_from_deposited_current(fieldEn, fieldE, fieldB, fieldJe, dt_);
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);
    return second_half_step;
}

// First half: x^n -> x^{n+1/2}; v^n is unchanged except at walls.
void SimulationEcsimCorr::drift_half_step_and_assemble_response() {
    RECORD_TIMER;
    const double dt = dt_;

    fieldBFull = fieldB + fieldBInit;

    for (auto& kv : charged_species) {
        auto& sp = kv.second.get();
        ParticleBoundaryEvents events;
        coupling::drift_and_deposit_current<SHAPE_CH>(sp, 0.5 * dt, sp.currentOnGrid,
                                                      bc_handler.path_policy(sp, domain, &events));
        // Apply the x^n -> x^{n+1/2} decisions before redistribution changes
        // particle addresses. The snapshots are not used after this call.
        bc_handler.apply_to_particles(sp, species, domain, &events);
        sp.update_cells(domain);
    }

    // L and the predicted current J(x_{n+1/2}, v_n) in one pass.
    assembleLmat2(dt);

    // Discrete filtered-current power <E0,Jp_raw>, measured before the mask.
    filtered_current_power_ = dot_product_sum(fieldE0, fieldJp, bc_handler.active_range(domain.grid));
    bc_handler.apply_to_fields(fieldJp, FieldType::CURRENT, domain);

    bc_handler.apply_to_operator(field_system.L, domain, field_system.storage_index);
}

// The deposited paths already fixed absorption/reflection. Rescale first,
// then apply those saved decisions before redistributing particles.
void SimulationEcsimCorr::correct_particle_energy_and_apply_boundaries(SecondHalfStepResults& second_half_step) {
    RECORD_TIMER;
    const double dt = dt_;

    for (auto& kv : charged_species) {
        auto& sp = kv.second.get();
        auto& result = second_half_step.at(sp.name());
        // Only velocities may change here. Apply the decisions made at the
        // crossing velocity before discarding the address snapshots.
        rescale_velocities_for_energy_balance(sp, dt, result.predictor_power);
        bc_handler.apply_to_particles(sp, species, domain, &result.boundary_events);
        second_half_step.erase(sp.name());
        sp.update_cells(domain);
    }
}

void SimulationEcsimCorr::make_step(const int timestep) {
    RECORD_TIMER_PARAMS(timestep);

    const double dt = dt_;
    // rho^n is sampled after this step's injection, before either half-drift.
    // No density grid is allocated on unchecked steps.
    continuity_.reset();
    const bool check_continuity = charge_continuity_requested(timestep);
    std::optional<Field3d> charge_before;
    if (check_continuity)
        charge_before = measure_charge_density(species, domain, bc_handler, diagnostic_density_shape());
    advance_neutral_particles(dt);

    drift_half_step_and_assemble_response();

    // --- solve A*E'_{n+1/2}=f(E_n, B_n, J(x_{n+1/2})).
    const Operator& predictor = predict_electric_field(fieldEp, fieldE, fieldE_external, fieldB, fieldJp);
    bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
    if (quadratic_point_predictor_)
        refine_quadratic_point_predictor(predictor, timestep == system_config.value("StartTimeStep", 0) + 1);

    // Keep outgoing particles in the same storage until correction and
    // application of these saved decisions. Field solves do not move particles.
    const MidpointStates midpoint = corrector_passes_ > 0 ? save_midpoint_states() : MidpointStates();
    SecondHalfStepResults second_half_step = push_velocities_and_solve_endpoint_field();
    for (int pass = 0; pass < corrector_passes_; ++pass) {
        refine_predicted_field();
        restore_midpoint_states(midpoint);
        second_half_step = push_velocities_and_solve_endpoint_field();
    }

    correct_particle_energy_and_apply_boundaries(second_half_step);

    // calculate fieldB
    maxwell.advance_magnetic_field(fieldBn, fieldB, fieldE, fieldEn, dt_);
    bc_handler.apply_to_fields(fieldBn, FieldType::MAGNETIC, domain);

    if (check_continuity) {
        const Field3d charge_after = measure_charge_density(species, domain, bc_handler, diagnostic_density_shape());
        continuity_ = measure_charge_continuity(*charge_before, charge_after, fieldJe, maxwell.divE, dt);
    }

    // Secondaries did not contribute to this step's current/response.
    // Make them visible to endpoint diagnostics and the next step.
    bc_handler.flush_species(species);
}

void SimulationEcsimCorr::prepare_diagnostic_currents() {
    // Corr retains the deposited path current. Recomputing point current after
    // velocity rescaling/collisions would change its temporal level and work.
}

void SimulationEcsimCorr::diagnostic_values(Diagnostics& diagnostic) const {
    diagnostic.charge_continuity = continuity_;
    measure_corr_energy(diagnostic, species, energy_fields(), bc_handler.active_range(domain.grid), dt_, dampingEnergy_,
                        filtered_current_power_);
}
