// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim_corr.h"

#include <cmath>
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
#include "simulation/ecsim/cuda/cuda_options.h"
#include "trajectory_work.h"
#include "utils/containers.h"

#ifdef BEREN_ENABLE_CUDA
#include "simulation/ecsim_corr/cuda/cuda_trajectory.h"
#endif

namespace {
bool uses_cuda_trajectory() {
    const static bool enabled = ecsim_cuda::stage_enabled("BEREN_CUDA_TRAJECTORY");
    return enabled;
}
}   // namespace

void SimulationEcsimCorr::init_fields() {
    SimulationEcsimBase::init_fields();
    corrector_passes_ = system_config.value("CorrectorPasses", 0);
    if (corrector_passes_ < 0) {
        throw std::invalid_argument("CorrectorPasses must not be negative");
    }
    response_tolerance_ = system_config.value("ResponseSolverTolerance", SLE_SOLVER_TOLERANCE);
    if (!(response_tolerance_ > 0.0 && response_tolerance_ < 1.0)) {
        throw std::invalid_argument("ResponseSolverTolerance must lie in (0, 1)");
    }
    const std::string correction = system_config.value("EnergyCorrection", std::string("global"));
    if (correction != "global" && correction != "local") {
        throw std::invalid_argument("EnergyCorrection must be global or local");
    }
    local_correction_ = correction == "local";
    // Resident CUDA runs the corrector passes on the device; the staged CUDA stages do not.
    const bool resident = envOptions::getenvParsed<bool>("BEREN_ECSIM_RESIDENT", false);
    const bool staged = uses_cuda_trajectory() || ecsim_cuda::stage_enabled("BEREN_CUDA_PARTICLE_PUSH") ||
                        ecsim_response::uses_cuda_response();
    if (corrector_passes_ > 0 && staged && !resident) {
        throw std::invalid_argument("ECSIM-Corr corrector passes need CPU particles or resident CUDA");
    }
    if (local_correction_ && (resident || staged)) {
        throw std::invalid_argument("ECSIM-Corr local energy correction requires CPU particles");
    }
    quadratic_point_predictor_ = system_config.value("QuadraticPointPredictor", false);
    if (quadratic_point_predictor_ && staged && !resident) {
        throw std::invalid_argument("ECSIM-Corr QuadraticPointPredictor needs CPU particles or resident CUDA");
    }
    if (bc_handler.path_policy().active()) {
        current_mask_.resize(domain.size(), 3);
        current_mask_.data().setOnes();
        bc_handler.apply_to_fields(current_mask_, FieldType::CURRENT, domain);
    }
    fieldJe.resize(domain.size(), 3);
    fieldJe.setZero();
    if (corrector_passes_ > 0) {
        trial_current_.resize(domain.size(), 3);
    }
}

void SimulationEcsimCorr::prepare_step(int timestep) {
    SimulationEcsimBase::prepare_step(timestep);
    if (!resident_fields_lazy()) {
        fieldJe.setZero();
    }
}

SimulationEcsimCorr::SecondHalfStepResults SimulationEcsimCorr::advance_velocities_and_deposit_second_half_current() {
    RECORD_TIMER;
    const double dt = dt_;

    [[maybe_unused]] const bool cuda_trajectory = uses_cuda_trajectory();

    fieldBFull = fieldB + fieldBInit;
    const Field3d fieldE_full = smoothed_field(fieldEp) + fieldE_external;

    SecondHalfStepResults second_half_step;
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& kv : charged_species) {
        ParticlesArray& sp = kv.second.get();
        SpeciesSecondHalfStep& result = second_half_step[sp.name()];
        const PathPolicy policy = bc_handler.path_policy(sp, domain, &result.boundary_events);
        const bool pushed = push_velocities_on_gpu(sp, fieldE_full, fieldBFull, true, &result.predictor_power);
#ifdef BEREN_ENABLE_CUDA
        if (cuda_trajectory) {
            if (pushed) {
                ecsim_cuda::drift_and_deposit(sp, 0.5 * dt, sp.currentOnGrid, policy);
            } else {
                ecsim_cuda::push_and_deposit(sp, fieldE_full, fieldBFull, dt, 0.5 * dt, sp.currentOnGrid,
                                             result.predictor_power, policy);
            }
        } else
#endif
            if (pushed)
            coupling::drift_and_deposit_current<SHAPE_CH>(sp, 0.5 * dt, sp.currentOnGrid, policy);
        else {
            fused_push_and_deposit<SHAPE_CH>(sp, fieldE_full, fieldBFull, dt, sp.currentOnGrid, result.predictor_power,
                                             policy);
        }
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
    const Field3d fieldE_full = smoothed_field(fieldEp) + fieldE_external;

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
    RECORD_TIMER;
    const double dt = dt_;
    const Field3d electric = smoothed_field(fieldEp) + fieldE_external;
    Field3d current(domain.size(), 3);
    current.setZero();
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species) {
        deposit_trial_point_current<SHAPE_CH>(entry.second.get(), electric, fieldBFull, dt, current);
    }
    bc_handler.apply_to_fields(current, FieldType::CURRENT, domain);
    smoothing_.apply_storage(current);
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
    const double err = smoothing_.active() ? solve_smoothed_predictor(rhs, solution, response_tolerance_)
                                           : solve_field(A, rhs, solution, response_tolerance_);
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
    [[maybe_unused]] const bool cuda_trajectory = uses_cuda_trajectory();

    fieldBFull = fieldB + fieldBInit;

    for (auto& kv : charged_species) {
        auto& sp = kv.second.get();
        ParticleBoundaryEvents events;
        const PathPolicy policy = bc_handler.path_policy(sp, domain, &events);
#ifdef BEREN_ENABLE_CUDA
        if (cuda_trajectory) {
            ecsim_cuda::drift_and_deposit(sp, 0.5 * dt, sp.currentOnGrid, policy);
        } else
#endif
            coupling::drift_and_deposit_current<SHAPE_CH>(sp, 0.5 * dt, sp.currentOnGrid, policy);
        std::vector<AbsorbedPath>& absorbed = absorbed_first_half_[sp.name()];
        absorbed.clear();
        const std::function<void(const Particle&, const Vector3R&, const ParticleCurrentPath&)> save =
            [&absorbed](const Particle&, const Vector3R& start, const ParticleCurrentPath& path) {
                absorbed.push_back({start, path});
            };
        events.for_each_absorbed_path(save);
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
    smoothing_.apply_storage(fieldJp);

    bc_handler.apply_to_operator(field_system.L, domain, field_system.storage_index);
}

Field3d SimulationEcsimCorr::path_work_field(const Field3d& corrected) const {
    // Adjoint of current folding: each source edge sees its periodic owner.
    const Vector3I size = domain.size();
    Field3d field(size, 3);
    const bool masked = current_mask_.capacity() != 0;
#pragma omp parallel for collapse(3)
    for (int i = 0; i < size.x(); ++i) {
        for (int j = 0; j < size.y(); ++j) {
            for (int k = 0; k < size.z(); ++k) {
                const int x = bc_handler.is_periodic(0) ? domain.grid.periodic_node_owner(i, 0) : i;
                const int y = bc_handler.is_periodic(1) ? domain.grid.periodic_node_owner(j, 1) : j;
                const int z = bc_handler.is_periodic(2) ? domain.grid.periodic_node_owner(k, 2) : k;
                for (int d = 0; d < 3; ++d) {
                    field(i, j, k, d) = masked && current_mask_(x, y, z, d) == 0 ? 0 : corrected(x, y, z, d);
                }
            }
        }
    }
    return field;
}

namespace {
double correct_local_paths(ParticlesArray& species, const Field3d& work_field, const Field3d& predictor,
                           const Field3d& magnetic, double dt, const BoundaryConditionHandler& boundaries,
                           ParticleBoundaryEvents& absorbed, const Vector3R& scale) {
    const Domain& domain = species.get_domain();
    const double half_dt = dt / 2;
    const double mass = species.mass(), mpw = species.mpw(), qm = species.charge() / mass;
    const PathPolicy policy = boundaries.path_policy(species, domain);
    absorbed.sort_for_lookup();
    double work_applied = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : work_applied)
    for (int i = 0; i < species.size(); ++i) {
        for (Particle& particle : species(i)) {
            if (!domain.contains(particle.coord)) {
                const ParticleFateResult* fate = absorbed.find(particle);
                if (fate && fate->fate == ParticleFate::Removed) {
                    continue;
                }
            }
            const Vector3R middle = particle.coord - half_dt * particle.velocity;
            Particle first = corr_work::before_push(particle, middle, domain, predictor, magnetic, qm, dt);
            Vector3R start;
            if (!corr_work::rewind_drift(first, half_dt, start, domain, boundaries, policy)) {
                continue;
            }

            const ParticleCurrentPath leg1 =
                current_particle_path(start, first, domain, policy, shape_support_radius<corr_work::shape>());
            const ParticleCurrentPath leg2 =
                current_particle_path(middle, particle, domain, policy, shape_support_radius<corr_work::shape>());
            const double work = corr_work::measure(work_field, domain, start, leg1, scale).particle +
                                corr_work::measure(work_field, domain, middle, leg2, scale).particle;
            const double before = get_energy_particle(first.velocity, mass, mpw);
            const double after = get_energy_particle(particle.velocity, mass, mpw);
            // Keep the Boris direction and apply only this marker's energy defect.
            const double target = std::max(0.0, before + work);
            if (after > 0) {
                particle.velocity *= std::sqrt(target / after);
                work_applied += target - after;
            } else if (before > 0) {
                particle.velocity = first.velocity * std::sqrt(target / before);
                work_applied += target;
            }
        }
    }
    return work_applied;
}
}   // namespace

void SimulationEcsimCorr::correct_particle_energy_and_apply_boundaries(SecondHalfStepResults& second_half_step) {
    RECORD_TIMER;
    const double dt = dt_;
    // With FieldSmoothing the particles did work against S E_mid with their own current.
    const Field3d corrected = smoothed_field(0.5 * (fieldE + fieldEn)) + fieldE_external;
    const IndexRange range = bc_handler.active_range(domain.grid);
    bool trace_paths = local_correction_;
    for (const SecondHalfStepResults::value_type& entry : second_half_step) {
        trace_paths = trace_paths || entry.second.boundary_events.has_absorbed_path() ||
                      !absorbed_first_half_.at(entry.first).empty();
    }
    const Field3d work_field = trace_paths ? path_work_field(corrected) : Field3d();
    const Field3d predictor = trace_paths ? fieldEp + fieldE_external : Field3d();
    wall_transfer_ = 0;
    local_work_residual_ = 0;

    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species) {
        ParticlesArray& sp = entry.second.get();
        SpeciesSecondHalfStep& result = second_half_step.at(sp.name());
        const double mass = sp.mass(), mpw = sp.mpw(), qm = sp.charge() / mass;
        const Vector3R scale = (sp.charge() * mpw / 6) * domain.cell_size();
        std::array<double, ALL_FACES.size()> added_loss{};
        double wall = 0, outgoing_correction = 0;
        for (const AbsorbedPath& absorbed : absorbed_first_half_.at(sp.name())) {
            const corr_work::Work work = corr_work::measure(work_field, domain, absorbed.start, absorbed.path, scale);
            outgoing_correction += work.particle;
            added_loss[static_cast<size_t>(absorbed.path.crossing.face)] += work.particle;
            wall += work.wall;
        }
        const PathPolicy policy = bc_handler.path_policy(sp, domain);
        const std::function<void(const Particle&, const Vector3R&, const ParticleCurrentPath&)> account =
            [&](const Particle& particle, const Vector3R& middle, const ParticleCurrentPath& path) {
                Particle first = corr_work::before_push(particle, middle, domain, predictor, fieldBFull, qm, dt);
                const double predictor_work =
                    get_energy_particle(particle.velocity, mass, mpw) - get_energy_particle(first.velocity, mass, mpw);
                const corr_work::Work second = corr_work::measure(work_field, domain, middle, path, scale);
                Vector3R start;
                double physical = second.particle;
                if (!corr_work::rewind_drift(first, 0.5 * dt, start, domain, bc_handler, policy)) {
                    throw std::runtime_error("Cannot reconstruct the first drift of an absorbed particle");
                }
                const ParticleCurrentPath first_path =
                    current_particle_path(start, first, domain, policy, shape_support_radius<corr_work::shape>());
                physical += corr_work::measure(work_field, domain, start, first_path, scale).particle;
                outgoing_correction += physical - predictor_work;
                added_loss[static_cast<size_t>(path.crossing.face)] += physical - predictor_work;
                wall += second.wall;
            };
        result.boundary_events.for_each_absorbed_path(account);

        const double target = dt * (dot_product_sum(corrected, sp.currentOnGrid, range) - result.predictor_power) -
                              outgoing_correction - wall;
        if (local_correction_) {
            local_work_residual_ += target - correct_local_paths(sp, work_field, predictor, fieldBFull, dt, bc_handler,
                                                                 result.boundary_events, scale);
        }

        bc_handler.apply_to_particles(sp, species, domain, &result.boundary_events);
        for (Face face : ALL_FACES) {
            const double work = added_loss[static_cast<size_t>(face)];
            if (work != 0) {
                sp.step_state.boundary[face].lost_energy += work;
            }
        }
        if (!local_correction_) {
            rescale_kinetic_energy(sp, target);
        }
        wall_transfer_ += wall;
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
    ChargeContinuityResidual resident_norms{};
    if (resident_step(true, corrector_passes_, check_continuity ? &resident_norms : nullptr, response_tolerance_,
                      &wall_transfer_, quadratic_point_predictor_)) {
        birth_field_energy_ = 0;
        if (!resident_fields_lazy()) {
            collect_current(fieldJe);
        }
        if (check_continuity) {
            continuity_ = resident_norms;
        }
        return;
    }
    std::optional<Field3d> charge_before;
    if (check_continuity) {
        charge_before = measure_charge_density(species, domain, bc_handler, diagnostic_density_shape());
    }
    advance_neutral_particles(dt);

    drift_half_step_and_assemble_response();

    {
        // --- solve A*E'_{n+1/2}=f(E_n, B_n, J(x_{n+1/2})); A lives through the passes.
        const Operator& A =
            predict_electric_field(fieldEp, fieldE, fieldE_external, fieldB, fieldJp, response_tolerance_);
        bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
        // The predictor current Jp and the response L use the linear shape, while the
        // particles feel the compatible quadratic-across force. The mismatch acts as a
        // hyper-resistivity on the transverse field. One quasi-Newton step replaces the
        // linear point current by the compatible one, with I-M+L as the approximate
        // derivative; the trajectory current and the scheme's conservation are untouched.
        if (quadratic_point_predictor_) {
            const Field3d residual = quadratic_point_residual();
            if (residual.norm() != 0.0) {
                Field3d update(field_system.unknowns());
                update.setZero();
                const double error = smoothing_.active()
                                         ? solve_smoothed_predictor(residual, update, response_tolerance_)
                                         : solve_field(A, residual, update, response_tolerance_);
                Field3d correction(domain.size(), 3);
                field_system.prolong(update, correction);
                fieldEp += correction;
                bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
                LOG_STEP("  quadratic predictor: initial residual=" << residual.norm() << " solver error=" << error
                                                                    << "\n");
            }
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
                        filtered_current_power_, birth_field_energy_, wall_transfer_, resident_moments(),
                        resident_field_energies());
    if (local_correction_) {
        diagnostic.addValue("energyLocalWorkResidual", local_work_residual_);
    }
}
