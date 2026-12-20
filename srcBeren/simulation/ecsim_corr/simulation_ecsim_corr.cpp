// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim_corr.h"

#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

#include "algorithms_ecsim_corr.h"
#include "coupling/current.h"
#include "diagnostics/DensityMeasurements.h"
#include "diagnostics/Diagnostic.h"
#include "diagnostics/EnergyMeasurements.h"
#include "drift_coupling.h"
#include "drift_response.h"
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
    if (corrector_passes_ < 0) {
        throw std::invalid_argument("CorrectorPasses must not be negative");
    }
    quadratic_point_predictor_ = system_config.value("QuadraticPointPredictor", false);
    drift_paths_.clear();
    const nlohmann::json selection = system_config.value("DriftKinetic", nlohmann::json(false));
    magnetic_feedback_ = selection.is_array();
    if (magnetic_feedback_) {
        if (selection.empty()) {
            throw std::invalid_argument("DriftKinetic needs at least one species");
        }
        for (const nlohmann::json& name : selection) {
            if (!name.is_string() || !drift_paths_.try_emplace(name.get<std::string>()).second) {
                throw std::invalid_argument("DriftKinetic requires unique species names");
            }
        }
    } else if (!selection.is_boolean()) {
        throw std::invalid_argument("DriftKinetic requires a boolean or array of charged species names");
    }
    drift_kinetic_ = magnetic_feedback_ || selection.get<bool>();
    if (drift_kinetic_) {
        if (bc_handler.has_reflecting_condition()) {
            throw std::invalid_argument("DriftKinetic does not support reflecting wall conditions");
        }
        if (system_config.contains("Collider") || system_config.value("DampingType", "None") != "None") {
            throw std::invalid_argument("DriftKinetic excludes Collider and field damping");
        }
        if (quadratic_point_predictor_ ||
            (system_config.contains("Collisions") && !system_config.at("Collisions").empty())) {
            throw std::invalid_argument("DriftKinetic excludes collisions and QuadraticPointPredictor");
        }
        if (!(fieldBInit.norm() > 0) || !fieldBInit.data().allFinite()) {
            throw std::invalid_argument("DriftKinetic requires ExternalFieldB");
        }
    }
    fieldJe.resize(domain.size(), 3);
    fieldJe.setZero();
    if (magnetic_feedback_) {
        magnetization_.resize(domain.size(), 3);
        mag_current_.resize(domain.size(), 3);
        trial_B_mid_.resize(domain.size(), 3);
        trial_B_end_.resize(domain.size(), 3);
    }
    if (magnetic_feedback_ || (!drift_kinetic_ && corrector_passes_ > 0)) {
        trial_current_.resize(domain.size(), 3);
    }
}

void SimulationEcsimCorr::init_particles(const nlohmann::json& config) {
    Simulation::init_particles(config);
    if (drift_kinetic_ && !magnetic_feedback_) {
        for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species) {
            drift_paths_.try_emplace(entry.first);
        }
    }
    for (const std::pair<const std::string, corr_drift::Paths>& entry : drift_paths_) {
        if (!charged_species.contains(entry.first)) {
            throw std::invalid_argument("Unknown or neutral DriftKinetic species: " + entry.first);
        }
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
    double err = 0.0;
    if (drift_kinetic_) {
        // Hall response is skew-symmetric and staggered across Yee edges:
        // diagonal scaling equilibrates parallel/transverse equations without
        // mixing half-cell-shifted Ex/Ey/Ez components.
        if (!gmres_preconditioner_ready_) {
            gmres_preconditioner_.compute(A);
            gmres_preconditioner_ready_ = true;
        }
        solvers::GmresOptions options;
        options.rtol = SLE_SOLVER_TOLERANCE;
        options.restart = std::min<int>(100, static_cast<int>(A.rows()));
        options.max_iterations = SLE_SOLVER_MAX_ITERATIONS;
        options.preconditioner = solvers::RightPreconditioner::Fixed;
        options.reorthogonalize = false;
        options.check_true_residual = true;
        const auto multiply = [&A](const Eigen::VectorXd& v, Eigen::VectorXd& out) {
            const int rows = static_cast<int>(A.rows());
            out.resize(rows);
            if (A.nonZeros() < 32768) {
                out.noalias() = A * v;
                return;
            }
            const double* values = A.valuePtr();
            const int* inner = A.innerIndexPtr();
            const int* outer = A.outerIndexPtr();
#pragma omp parallel for schedule(dynamic, 128)
            for (int row = 0; row < rows; ++row) {
                double sum = 0.0;
                for (int p = outer[row]; p < outer[row + 1]; ++p) sum += values[p] * v[inner[p]];
                out[row] = sum;
            }
        };
        const auto precondition = [this](const Eigen::VectorXd& v, Eigen::VectorXd& out) {
            gmres_preconditioner_.apply(v, out);
        };
        const solvers::GmresResult result =
            solvers::solve_gmres(rhs.data(), solution.data(), options, multiply, precondition, gmres_workspace_);
        err = result.relative_residual;
        if (!result.ok || !result.converged || !(err <= SLE_SOLVER_TOLERANCE)) {
            std::ostringstream message;
            message << "drift response solve failed after " << result.iterations << " iterations, relative residual "
                    << err;
            throw std::runtime_error(message.str());
        }
    } else {
        err = solve_linear_system<BicgstabSolver<Field3d>>(A, rhs, solution, solution);
    }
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

    for (std::pair<const std::string, SpeciesSecondHalfStep>& entry : second_half_step) {
        ParticlesArray& sp = charged_species.at(entry.first).get();
        SpeciesSecondHalfStep& result = entry.second;
        // Only velocities may change here. Apply the decisions made at the
        // crossing velocity before discarding the address snapshots.
        rescale_velocities_for_energy_balance(sp, dt, result.predictor_power);
        bc_handler.apply_to_particles(sp, species, domain, &result.boundary_events);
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
    if (check_continuity) {
        charge_before = measure_charge_density(species, domain, bc_handler, diagnostic_density_shape());
    }
    advance_neutral_particles(dt);

    if (drift_kinetic_) {
        advance_guiding_centers();
    } else {
        advance_full_orbits();
        advance_magnetic_field();
    }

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

void SimulationEcsimCorr::advance_full_orbits() {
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
}

void SimulationEcsimCorr::advance_magnetic_field() {
    maxwell.advance_magnetic_field(fieldBn, fieldB, fieldE, fieldEn, dt_);
    bc_handler.apply_to_fields(fieldBn, FieldType::MAGNETIC, domain);
}

// The ECSIM/drift response preconditions the field iteration. Each residual
// uses the actual paths of both populations at the same trial electric field
// and the Faraday-consistent trial magnetic field B' = B^n - dt curl_E E'.
void SimulationEcsimCorr::advance_guiding_centers() {
    RECORD_TIMER;
    filtered_current_power_ = 0.0;
    if (magnetic_feedback_) {
        fieldBFull = fieldBInit + fieldB;
    } else {
        fieldBFull = fieldBInit;
    }
    const corr_drift::Guide start_guide(domain, bc_handler, fieldBFull);
    SecondHalfStepResults kinetic;
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species) {
        ParticlesArray& sp = entry.second.get();
        if (drift_paths_.contains(entry.first)) {
            continue;
        }
        // Keep the first half current unchanged until the last pass.
        ParticleBoundaryEvents events;
        coupling::drift_and_deposit_current<SHAPE_CH>(sp, 0.5 * dt_, sp.currentOnGrid,
                                                      bc_handler.path_policy(sp, domain, &events));
        bc_handler.apply_to_particles(sp, species, domain, &events);
        sp.update_cells(domain);
        kinetic.try_emplace(entry.first);
    }
    corr_drift::assemble_response(field_system, species, drift_paths_, domain, start_guide, dt_,
                                  &drift_response_scratch_);
    bc_handler.apply_to_operator(field_system.L, domain, field_system.storage_index);
    const Operator& matrix = field_system.predictor_matrix();
    gmres_preconditioner_ready_ = false;
    // Evaluate the intercept J(E0) with prescribed boundary electrodes and the
    // external field. E^n remains in the Maxwell RHS.
    fieldEp = fieldE0;
    std::map<std::string, ParticleBoundaryEvents> drift_events;
    for (int pass = -1;; ++pass) {
        const bool commit = pass == corrector_passes_;
        const Field3d electric = fieldEp + fieldE_external;
        const bool update_magnetic = magnetic_feedback_ && pass >= 0;
        if (update_magnetic) {
            // Faraday update at the trial midpoint electric field E':
            // B'_end = B^n - dt curl_E E', B'_mid = (B^n + B'_end)/2.
            trial_B_end_ = fieldB - dt_ * (maxwell.curlE * fieldEp);
            bc_handler.apply_to_fields(trial_B_end_, FieldType::MAGNETIC, domain);
            trial_B_mid_ = fieldBInit + 0.5 * (fieldB + trial_B_end_);
            trial_B_end_ += fieldBInit;
        }
        const Field3d& pass_B_mid = update_magnetic ? trial_B_mid_ : fieldBFull;
        const corr_drift::Guide pass_guide =
            update_magnetic ? corr_drift::Guide(domain, bc_handler, trial_B_mid_, &fieldBFull, &trial_B_end_)
                            : start_guide;
        fieldJe.setZero();
        for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species) {
            ParticlesArray& sp = entry.second.get();
            const auto path = drift_paths_.find(entry.first);
            if (path != drift_paths_.end()) {
                ParticleBoundaryEvents* events = commit ? &drift_events[entry.first] : nullptr;
                corr_drift::deposit_paths(sp, pass_guide, electric, dt_, bc_handler.path_policy(sp, domain, events),
                                          magnetic_feedback_ ? &magnetization_ : nullptr, path->second, pass == -1,
                                          commit);
                bc_handler.apply_to_fields(sp.currentOnGrid, FieldType::CURRENT, domain);
                if (magnetic_feedback_) {
                    // Fold periodic aliases of M on magnetic faces without
                    // applying electric masks, zero outside magnetic faces,
                    // take curl_B M, then mask only non-periodic walls so
                    // periodic axes are never double-folded.
                    bc_handler.apply_periodic_to_fields(magnetization_, FieldType::CURRENT, domain);
                    bc_handler.apply_to_fields(magnetization_, FieldType::MAGNETIC, domain);
                    mag_current_ = maxwell.curlB * magnetization_;
                    bc_handler.apply_nonperiodic_to_fields(mag_current_, FieldType::CURRENT, domain);
                    sp.currentOnGrid += mag_current_;
                }
                fieldJe += sp.currentOnGrid;
            } else {
                Field3d& current = commit ? sp.currentOnGrid : trial_current_;
                if (commit) {
                    SpeciesSecondHalfStep& result = kinetic.at(entry.first);
                    fused_push_and_deposit<SHAPE_CH>(sp, electric, pass_B_mid, dt_, current, result.predictor_power,
                                                     bc_handler.path_policy(sp, domain, &result.boundary_events));
                } else {
                    current = sp.currentOnGrid;
                    trial_push_and_deposit<SHAPE_CH>(sp, electric, pass_B_mid, dt_, current,
                                                     bc_handler.path_policy(sp, domain));
                }
                current *= 0.5;
                bc_handler.apply_to_fields(current, FieldType::CURRENT, domain);
                fieldJe += current;
            }
        }
        if (commit) {
            break;
        }
        refine_predicted_field(matrix);
    }
    solve_electric_field_from_deposited_current(fieldEn, fieldE, fieldB, fieldJe, dt_);
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);
    advance_magnetic_field();
    if (magnetic_feedback_) {
        fieldBFull = fieldBInit + fieldBn;
    }
    const corr_drift::Guide final_guide(domain, bc_handler, fieldBFull);
    const Field3d midpoint = 0.5 * (fieldE + fieldEn) + fieldE_external;
    for (std::pair<const std::string, corr_drift::Paths>& entry : drift_paths_) {
        ParticlesArray& sp = charged_species.at(entry.first).get();
        // J includes curl M, hence its work already includes -M dot delta B.
        const double work = dt_ * dot_product_sum(midpoint, sp.currentOnGrid, bc_handler.active_range(domain.grid));
        corr_drift::finish_paths(sp, entry.second, final_guide, work);
        bc_handler.apply_to_particles(sp, species, domain, &drift_events.at(entry.first));
        sp.update_cells(domain);
    }
    correct_particle_energy_and_apply_boundaries(kinetic);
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
}
