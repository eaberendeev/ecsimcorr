// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim_corr.h"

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
#include "split_local_correction.h"
#include "utils/containers.h"

void SimulationEcsimCorr::init() {
    const std::string correction = system_config.value("EnergyCorrection", std::string("global"));
    if (correction != "global" && correction != "split_local") {
        throw std::invalid_argument("EnergyCorrection must be global or split_local");
    }
    split_local_correction_ = (correction == "split_local");
    local_correction_block_size_ = system_config.value("LocalCorrectionBlockSize", 4);
    if (local_correction_block_size_ < 1) {
        throw std::invalid_argument("LocalCorrectionBlockSize must be at least 1");
    }
    SimulationEcsimBase::init();
}

void SimulationEcsimCorr::init_fields() {
    SimulationEcsimBase::init_fields();
    corrector_passes_ = system_config.value("CorrectorPasses", 0);
    if (corrector_passes_ < 0) {
        throw std::invalid_argument("CorrectorPasses must not be negative");
    }
    quadratic_point_predictor_ = system_config.value("QuadraticPointPredictor", false);
    fieldJe.resize(domain.size(), 3);
    fieldJe.setZero();
    if (corrector_passes_ > 0) {
        trial_current_.resize(domain.size(), 3);
    }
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
        fused_push_and_deposit<SHAPE_CH>(sp, fieldE_full, fieldBFull, dt, sp.currentOnGrid, result.predictor_power,
                                         bc_handler.path_policy(sp, domain, &result.boundary_events));
        sp.currentOnGrid *= 0.5;
        bc_handler.apply_to_fields(sp.currentOnGrid, FieldType::CURRENT, domain);
    }

    return second_half_step;
}

// A corrector pass deposits the second half-paths in E' like
// advance_velocities_and_deposit_second_half_current, but leaves the particles
// at x^{n+1/2}, v^n and their first half-path current in currentOnGrid.
// fieldJe receives the averaged current of both half-paths.
void SimulationEcsimCorr::deposit_trial_current() {
    RECORD_TIMER;
    fieldBFull = fieldB + fieldBInit;
    const Field3d fieldE_full = fieldEp + fieldE_external;

    fieldJe.setZero();
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        const ParticlesArray& sp = kv.second.get();
        trial_current_ = sp.currentOnGrid;
        trial_push_and_deposit<SHAPE_CH>(sp, fieldE_full, fieldBFull, dt_, trial_current_,
                                         bc_handler.path_policy(sp, domain));
        trial_current_ *= 0.5;
        bc_handler.apply_to_fields(trial_current_, FieldType::CURRENT, domain);
        fieldJe += trial_current_;
    }
}

// Residual of (I-M) E' = E^n + dt/2 (curl B - J_q) on the unknowns, with J_q the
// trial point current at E'+E_external and the predictor's Dirichlet rows and
// fixed components. It includes what the linear solve and the walls left in E'.
Field3d SimulationEcsimCorr::quadratic_point_residual() {
    const double dt = dt_;
    const Field3d electric = fieldEp + fieldE_external;
    Field3d current(domain.size(), 3);
    current.setZero();
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species) {
        deposit_trial_point_current<SHAPE_CH>(entry.second.get(), electric, fieldBFull, dt, current);
    }
    bc_handler.apply_to_fields(current, FieldType::CURRENT, domain);
    Field3d storage_rhs = fieldE + 0.5 * dt * (maxwell.curlB * fieldB - current);
    return restrict_field_rhs(storage_rhs) - field_system.IM * field_system.restrict(fieldEp);
}

// Particles are pushed by the predicted field E', while E^{n+1} follows from
// their Esirkepov current, so E' differs from (E^n+E^{n+1})/2. One quasi-Newton
// step towards equality, with the ECSIM response L standing for the derivative
// of that current: (I-M+L) dE = (I-M) ((E^n+E^{n+1})/2 - E'). E^{n+1} itself is
// not needed: (I-M) E^{n+1} = b on the field unknowns, so the right-hand side is
// (I-M) (E^n/2 - E') + b/2.
void SimulationEcsimCorr::refine_predicted_field(const Operator& A) {
    RECORD_TIMER;
    const Field3d endpoint = field_system.restrict_rhs(endpoint_rhs(fieldE, fieldB, fieldJe, dt_));
    const Field3d rhs = field_system.IM * field_system.restrict(0.5 * fieldE - fieldEp) + 0.5 * endpoint;
    if (rhs.norm() == 0.0) {
        return;
    }
    Field3d solution(field_system.unknowns());
    solution.setZero();
    const double err = solve_linear_system<BicgstabSolver<Field3d>>(A, rhs, solution, solution);
    LOG_STEP("  corrector pass: |(I-M)(E_mid-E')|=" << rhs.norm() << " solver error=" << err << "\n");
    Field3d correction(domain.size(), 3);
    field_system.prolong(solution, correction);
    fieldEp = fieldEp + correction;
    bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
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
        if (split_local_correction_) {
            std::vector<AbsorbedPath>& absorbed = absorbed_first_half_[sp.name()];
            absorbed.clear();
            events.for_each([&](const Particle& p, const ParticleFateResult& fate) {
                if (fate.fate == ParticleFate::Removed) {
                    absorbed.push_back({p, fate.face});
                }
            });
        }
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

void SimulationEcsimCorr::correct_energy_split_local(ParticlesArray& sort, double dt, double predictor_power,
                                                     const Field3d& corrected, const Field3d& predictor,
                                                     const Field3d& work_field, const Field3d& field_diff) {
    RECORD_TIMER;
    if (sort.is_neutral()) {
        return;
    }

    const double target =
        dt * (dot_product_sum(corrected, sort.currentOnGrid, bc_handler.active_range(domain.grid)) - predictor_power);
    const PathPolicy policy = bc_handler.path_policy(sort, domain);
    const ecsimCorrSplitLocal::Result result = ecsimCorrSplitLocal::correct_with_diff<ShapeKernel<SHAPE_CH>::weight>(
        sort, predictor, fieldBFull, field_diff, dt, policy, bc_handler, local_correction_block_size_,
        current_timestep_);

    // First-half absorbed particles: attribute the work on their x^n -> wall
    // half-path to that wall's lost energy so it does not pollute survivors.
    double absorbed_work = 0.0;
    const double half_dt = 0.5 * dt;
    const Vector3R charge_factors = sort.charge() * domain.cell_size() / (6.0 * half_dt) * sort.mpw();
    std::vector<AbsorbedPath>& absorbed = absorbed_first_half_[sort.name()];
    for (const AbsorbedPath& path : absorbed) {
        const Vector3R start = path.particle.coord - half_dt * path.particle.velocity;
        const double work = 0.5 * dt *
                            ecsimCorrSplitLocal::single_path_work<ShapeKernel<SHAPE_CH>::weight>(
                                work_field, start, path.particle, domain, policy, charge_factors);
        sort.step_state.add_loss_energy(path.face, work);
        absorbed_work += work;
    }
    absorbed.clear();

    const double desired_kinetic = result.kinetic_before + target - absorbed_work;
    const double remainder = desired_kinetic - result.kinetic_after;
    if (result.kinetic_after > 0.0 && remainder != 0.0) {
        const double ratio = 1.0 + remainder / result.kinetic_after;
        if (!std::isfinite(ratio) || ratio <= 0.0) {
            throw std::runtime_error("Invalid split-local remainder factor for " + sort.name() +
                                     ": ratio=" + std::to_string(ratio));
        }
        const double lambda = std::sqrt(ratio);
#pragma omp parallel for schedule(dynamic, sort.omp_granularity())
        for (int cell = 0; cell < sort.size(); ++cell) {
            std::vector<Particle>& particles = sort(cell);
            for (Particle& p : particles) {
                p.velocity = lambda * p.velocity;
            }
        }
    }

    local_statistics_.target += target;
    local_statistics_.path_local += result.path_local + absorbed_work;
    local_statistics_.block_local += result.block_local;
    local_statistics_.remainder += remainder;
    local_statistics_.pooled += result.pooled;
    LOG_STEP("  split_local " << sort.name() << ": target=" << target << " path=" << result.path_local
                              << " absorbed=" << absorbed_work << " block=" << result.block_local << " rem=" << remainder
                              << " pooled=" << result.pooled << "\n");
}

// The deposited paths already fixed absorption/reflection. Rescale first,
// then apply those saved decisions before redistributing particles.
void SimulationEcsimCorr::correct_particle_energy_and_apply_boundaries(SecondHalfStepResults& second_half_step) {
    RECORD_TIMER;
    const double dt = dt_;
    local_statistics_ = {};
    Field3d corrected;
    Field3d predictor;
    Field3d work_field;
    Field3d field_diff;
    if (split_local_correction_) {
        corrected = 0.5 * (fieldE + fieldEn) + fieldE_external;
        // Only path work sees the current mask. The inverse Boris push
        // needs exactly the unmasked field used by the final committed push.
        work_field.resize(domain.size(), 3);
        work_field = corrected;
        bc_handler.prepare_current_work_field(work_field, domain);
        predictor = fieldEp + fieldE_external;
        field_diff = work_field - predictor;
    }

    for (std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        ParticlesArray& sp = kv.second.get();
        SpeciesSecondHalfStep& result = second_half_step.at(sp.name());
        // Only velocities may change here. Apply the decisions made at the
        // crossing velocity before discarding the address snapshots.
        if (split_local_correction_) {
            correct_energy_split_local(sp, dt, result.predictor_power, corrected, predictor, work_field, field_diff);
        } else {
            rescale_velocities_for_energy_balance(sp, dt, result.predictor_power);
        }
        bc_handler.apply_to_particles(sp, species, domain, &result.boundary_events);
        second_half_step.erase(sp.name());
        sp.update_cells(domain);
    }
}

void SimulationEcsimCorr::make_step(const int timestep) {
    RECORD_TIMER_PARAMS(timestep);
    current_timestep_ = timestep;

    const double dt = dt_;
    // rho^n is sampled after this step's injection, before either half-drift.
    // No density grid is allocated on unchecked steps.
    continuity_.reset();
    const bool check_continuity = charge_continuity_requested(timestep);
    std::optional<Field3d> charge_before;
    if (check_continuity) {
        charge_before = measure_charge_density(species, domain, bc_handler, diagnostic_density_shape());
    }
    advance_neutral_particles(dt);

    drift_half_step_and_assemble_response();

    {
        // --- solve A*E'_{n+1/2}=f(E_n, B_n, J(x_{n+1/2})); A lives through the passes.
        const Operator& A = predict_electric_field(fieldEp, fieldE, fieldE_external, fieldB, fieldJp);
        bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
        // The predictor current Jp and the response L use the linear shape, while the
        // particles feel the compatible quadratic-across force. The mismatch acts as a
        // hyper-resistivity on the transverse field. One quasi-Newton step replaces the
        // linear point current by the compatible one, with I-M+L as the approximate
        // derivative; the trajectory current and the scheme's conservation are untouched.
        if (quadratic_point_predictor_) {
            const Field3d residual = quadratic_point_residual();
            Field3d update(field_system.unknowns());
            update.setZero();
            const double error = solve_linear_system<BicgstabSolver<Field3d>>(A, residual, update, update);
            Field3d correction(domain.size(), 3);
            field_system.prolong(update, correction);
            fieldEp += correction;
            bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
            LOG_STEP("  quadratic predictor: initial residual=" << residual.norm() << " solver error=" << error
                                                                << "\n");
        }
        for (int pass = 0; pass < corrector_passes_; ++pass) {
            deposit_trial_current();
            refine_predicted_field(A);
        }
    }

    // Keep outgoing particles in the same storage until correction and
    // application of these saved decisions. Field solves do not move particles.
    SecondHalfStepResults second_half_step = advance_velocities_and_deposit_second_half_current();
    collect_current(fieldJe);
    solve_electric_field_from_deposited_current(fieldEn, fieldE, fieldB, fieldJe, dt_);
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);

    correct_particle_energy_and_apply_boundaries(second_half_step);

    // calculate fieldB
    maxwell.advance_magnetic_field(fieldBn, fieldB, fieldE, fieldEn, dt_);
    bc_handler.apply_to_fields(fieldBn, FieldType::MAGNETIC, domain);

    if (check_continuity) {
        const Field3d charge_after = measure_charge_density(species, domain, bc_handler, diagnostic_density_shape());
        // The secondaries are not in charge_after yet; their birth current is not in fieldJe.
        continuity_ = measure_charge_continuity(*charge_before, charge_after, fieldJe, maxwell.divE, dt);
    }

    // Secondaries did not contribute to this step's current/response.
    // Make them visible to endpoint diagnostics and the next step.
    add_wall_birth_field();
    bc_handler.flush_species(species);
}

// Secondaries born on a wall carry its charge back into the domain: their
// birth current enters E^{n+1} as an impulse, -dt J_birth, so div E holds
// their charge in the same step. The change of field energy is a source,
// like the kinetic energy of the secondaries.
void SimulationEcsimCorr::add_wall_birth_field() {
    RECORD_TIMER;
    birth_field_energy_ = 0;
    if (!has_wall_births(bc_handler.pending_secondaries())) {
        return;
    }
    Field3d current(domain.size(), 3);
    current.setZero();
    deposit_wall_birth_current(bc_handler.pending_secondaries(), species, domain, dt_, current);
    bc_handler.apply_to_fields(current, FieldType::CURRENT, domain);
    const IndexRange irange = bc_handler.active_range(domain.grid);
    const double energy_before = 0.5 * dot_product_sum(fieldEn, fieldEn, irange);
    fieldEn -= dt_ * current;
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);
    birth_field_energy_ = 0.5 * dot_product_sum(fieldEn, fieldEn, irange) - energy_before;
}

void SimulationEcsimCorr::prepare_diagnostic_currents() {
    // Corr retains the deposited path current. Recomputing point current after
    // velocity rescaling/collisions would change its temporal level and work.
}

void SimulationEcsimCorr::diagnostic_values(Diagnostics& diagnostic) const {
    diagnostic.charge_continuity = continuity_;
    measure_corr_energy(diagnostic, species, energy_fields(), bc_handler.active_range(domain.grid), dt_, dampingEnergy_,
                        filtered_current_power_, birth_field_energy_);
    if (split_local_correction_) {
        diagnostic.addValue("corrTarget", local_statistics_.target);
        diagnostic.addValue("corrPathLocal", local_statistics_.path_local);
        diagnostic.addValue("corrBlockLocal", local_statistics_.block_local);
        diagnostic.addValue("corrRemainder", local_statistics_.remainder);
        diagnostic.addValue("corrPooled", static_cast<double>(local_statistics_.pooled));
    }
}
