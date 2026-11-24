// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim_corr.h"

#include <iostream>
#include <map>
#include <string>

#include "algorithms_ecsim_corr.h"
#include "coupling/current.h"
#include "diagnostics/DensityMeasurements.h"
#include "diagnostics/Diagnostic.h"
#include "diagnostics/EnergyMeasurements.h"
#include "fields/Coil.h"
#include "fields/Damping.h"
#include "grid/domain.h"
#include "io/recovery.h"
#include "io/text_input.h"
#include "particles/particle_array.h"
#include "runtime/log_macros.h"
#include "runtime/profiler.h"
#include "simulation/ecsim/algorithms_ecsim.h"
#include "simulation/ecsim/cuda_options.h"
#include "utils/containers.h"

#ifdef BEREN_ENABLE_CUDA
#include "cuda_trajectory.h"
#endif

namespace {
bool uses_cuda_trajectory() {
    const static bool enabled = ecsim_cuda::stage_enabled("BEREN_CUDA_TRAJECTORY");
    return enabled;
}
}   // namespace

void SimulationEcsimCorr::init_fields() {
    SimulationEcsimBase::init_fields();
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
    [[maybe_unused]] const bool cuda_trajectory = uses_cuda_trajectory();

    fieldBFull = fieldB + fieldBInit;
    Field3d fieldE_full = fieldEp + fieldE_external;

    SecondHalfStepResults second_half_step;
    for (auto& kv : charged_species) {
        auto& sp = kv.second.get();
        auto& result = second_half_step[sp.name()];
        const PathPolicy policy = bc_handler.path_policy(sp, domain, &result.boundary_events);
        const bool pushed = push_velocities_on_gpu(sp, fieldE_full, fieldBFull, &result.predictor_power);
#ifdef BEREN_ENABLE_CUDA
        if (cuda_trajectory) {
            if (pushed)
                ecsim_cuda::drift_and_deposit(sp, 0.5 * dt, sp.currentOnGrid, policy);
            else
                ecsim_cuda::push_and_deposit(sp, fieldE_full, fieldBFull, dt, 0.5 * dt, sp.currentOnGrid,
                                              result.predictor_power, policy);
        } else
#endif
        if (pushed)
            coupling::drift_and_deposit_current<SHAPE_CH>(sp, 0.5 * dt, sp.currentOnGrid, policy);
        else
            fused_push_and_deposit<SHAPE_CH>(sp, fieldE_full, fieldBFull, dt, 0.5 * dt, sp.currentOnGrid,
                                             result.predictor_power, policy);
        sp.currentOnGrid *= 0.5;
        bc_handler.apply_to_fields(sp.currentOnGrid, FieldType::CURRENT, domain);
    }

    return second_half_step;
}

// First half: x^n -> x^{n+1/2}; v^n is unchanged except at walls.
void SimulationEcsimCorr::drift_half_step_and_assemble_response() {
    RECORD_TIMER;
    const double dt = dt_;
    const bool fused_predictor = ecsim_response::uses_cuda_response();
    [[maybe_unused]] const bool cuda_trajectory = uses_cuda_trajectory();

    fieldBFull = fieldB + fieldBInit;

    for (auto& kv : charged_species) {
        auto& sp = kv.second.get();
        ParticleBoundaryEvents events;
        const PathPolicy policy = bc_handler.path_policy(sp, domain, &events);
#ifdef BEREN_ENABLE_CUDA
        if (cuda_trajectory)
            ecsim_cuda::drift_and_deposit(sp, 0.5 * dt, sp.currentOnGrid, policy);
        else
#endif
            coupling::drift_and_deposit_current<SHAPE_CH>(sp, 0.5 * dt, sp.currentOnGrid, policy);
        // Apply the x^n -> x^{n+1/2} decisions before redistribution changes
        // particle addresses. The snapshots are not used after this call.
        bc_handler.apply_to_particles(sp, species, domain, &events);
        sp.update_cells(domain);

        // +++ get J(x_{n+1/2},v_n)_predict

        if (!fused_predictor)
            algorithmsECSIM::predict_current<SHAPE>(sp, fieldBFull, fieldJp, dt);
    }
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
    if (resident_step(true)) {
        if (check_continuity) {
            collect_current(fieldJe);
            const Field3d charge_after = measure_charge_density(species, domain, bc_handler, diagnostic_density_shape());
            continuity_ = measure_charge_continuity(*charge_before, charge_after, fieldJe, maxwell.divE, dt);
        }
        return;
    }
    advance_neutral_particles(dt);

    drift_half_step_and_assemble_response();

    // --- solve A*E'_{n+1/2}=f(E_n, B_n, J(x_{n+1/2})).
    predict_electric_field(fieldEp, fieldE, fieldE_external, fieldB, fieldJp);
    bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);

    // Keep outgoing particles in the same storage until correction and
    // application of these saved decisions. Field solves do not move particles.
    auto second_half_step = advance_velocities_and_deposit_second_half_current();

    collect_current(fieldJe);

    solve_electric_field_from_deposited_current(fieldEn, fieldE, fieldB, fieldJe, dt);
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);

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
