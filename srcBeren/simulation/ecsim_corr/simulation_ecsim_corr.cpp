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
#include "guiding_center.h"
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
    drift_kinetic_ = system_config.value("DriftKinetic", false);
    if (drift_kinetic_) {
        for (int axis = 0; axis < 3; ++axis)
            if (!bc_handler.is_periodic(axis))
                throw std::invalid_argument("DriftKinetic requires periodic boundaries");
        if (system_config.contains("CylinderDomain") || system_config.contains("Collider") ||
            system_config.value("DampingType", "None") != "None" || fieldE0.norm() != 0)
            throw std::invalid_argument(
                "DriftKinetic requires a periodic box without damping, collisions or electrodes");
        if (quadratic_point_predictor_ ||
            (system_config.contains("Collisions") && !system_config.at("Collisions").empty()))
            throw std::invalid_argument("DriftKinetic excludes collisions and QuadraticPointPredictor");
        if (!(fieldBInit.norm() > 0) || !fieldBInit.data().allFinite())
            throw std::invalid_argument("DriftKinetic requires ExternalFieldB");
    }
    fieldJe.resize(domain.size(), 3);
    fieldJe.setZero();
    if (!drift_kinetic_ && corrector_passes_ > 0)
        trial_current_.resize(domain.size(), 3);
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
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species)
        deposit_trial_point_current<SHAPE_CH>(entry.second.get(), electric, fieldBFull, dt, current);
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
    if (rhs.norm() == 0.0)
        return;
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

    if (drift_kinetic_) {
        advance_guiding_centers();
    } else {
        advance_full_orbits();
    }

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

// Fixed guide field experiment. The ordinary ECSIM response is only a
// preconditioner. Each residual uses a fresh guiding-center trajectory current.
void SimulationEcsimCorr::advance_guiding_centers() {
    fieldBFull = fieldBInit;
    assembleLmat2(dt_);
    const Operator& matrix = field_system.predictor_matrix();
    fieldEp = fieldE;
    // A uniform guide needs no off-axis gathers for grad |B| and curl b.
    const Vector3R guide{fieldBInit[0], fieldBInit[1], fieldBInit[2]};
    bool uniform = true;
    for (Eigen::Index i = 3; i < fieldBInit.data().size(); ++i)
        if (fieldBInit.data()[i] != guide[static_cast<int>(i % 3)]) {
            uniform = false;
            break;
        }
    const auto magnetic = [&](const Vector3R& position) {
        if (uniform)
            return guide;
        const Vector3R x = domain.to_cell_coordinates(bc_handler.wrap_periodic(position, domain));
        const Vector3I origin = checked_floor_index(x);
        const Vector3R value =
            interpolateB(fieldBInit, make_linear_stencil_at(x, origin),
                         make_linear_stencil_at(x, linear_half_shifted_origin(x, origin), Vector3R::Constant(0.5)));
        if (!(value.norm() > 0) || !std::isfinite(value.norm()))
            throw std::runtime_error("DriftKinetic requires nonzero finite ExternalFieldB");
        return value;
    };

    // Retain the endpoint decomposition until the field work is known.
    // No rebinning or insertion is allowed while these addresses are live.
    struct Endpoint {
        Particle* particle;
        Vector3R position;
        Vector3R parallel;
        Vector3R perpendicular;
    };

    struct Balance {
        std::vector<Endpoint> endpoints;
        double parallel_energy = 0;
        double energy_change = 0;
    };

    std::map<std::string, Balance> balances;
    for (int pass = -1; pass <= corrector_passes_; ++pass) {
        const bool commit = pass == corrector_passes_;
        const Field3d electric = fieldEp + fieldE_external;
        const auto sample = [&](const Vector3R& position) {
            const Vector3R x = domain.to_cell_coordinates(bc_handler.wrap_periodic(position, domain));
            const Vector3I origin = checked_floor_index(x);
            const Vector3R e =
                interpolateE(electric, make_linear_stencil_at(x, origin),
                             make_linear_stencil_at(x, linear_half_shifted_origin(x, origin), Vector3R::Constant(0.5)));
            corr_drift::Fields result{e, magnetic(position), {}, {}};
            if (uniform)
                return result;
            for (int axis = 0; axis < 3; ++axis) {
                Vector3R unit{};
                unit[axis] = 1;
                const double h = domain.cell_size(axis);
                const Vector3R plus = magnetic(position + 0.5 * h * unit);
                const Vector3R minus = magnetic(position - 0.5 * h * unit);
                result.grad_strength[axis] = (plus.norm() - minus.norm()) / h;
                result.curl_direction += unit.cross(plus.normalized() - minus.normalized()) / h;
            }
            return result;
        };
        for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species) {
            ParticlesArray& sp = entry.second.get();
            Balance& balance = balances[entry.first];
            if (commit)
                balance.endpoints.reserve(sp.get_total_num_of_particles());
            sp.currentOnGrid.setZero();
            const PathPolicy policy = bc_handler.path_policy(sp, domain, nullptr);
            const Vector3R scale = (sp.charge() * sp.mpw() / (6 * dt_)) * domain.cell_size();
            constexpr ShapeFunction shape = ShapeKernel<SHAPE_CH>::weight;
            for (int cell = 0; cell < sp.size(); ++cell) {
                for (Particle& p : sp(cell)) {
                    const Vector3R initial = magnetic(p.coord);
                    const Vector3R b = initial.normalized();
                    const double u = p.velocity.dot(b);
                    const Vector3R transverse = p.velocity - u * b;
                    const double mu = 0.5 * sp.mass() * transverse.squaredNorm() / initial.norm();
                    const corr_drift::Orbit orbit =
                        corr_drift::push(p.coord, u, mu, sp.charge(), sp.mass(), dt_, sample);
                    for (int axis = 0; axis < 3; ++axis)
                        if (!(std::abs(orbit.displacement[axis]) < domain.cell_size(axis)))
                            throw std::runtime_error("DriftKinetic displacement reaches one cell, reduce Dt");
                    Particle end = p;
                    end.coord += orbit.displacement;
                    const Stencil3D<4> start = make_deposition_stencil<shape, 4>(domain.to_cell_coordinates(p.coord));
                    visit_current_path<shape>(
                        start, p.coord, end, domain, policy, [&](const Stencil3D<4>& a, const Stencil3D<4>& z, bool) {
                            CurrentBuffer<4> buffer;
                            buffer.zero();
                            decompose_esirkepov_current(a, z, scale.x(), scale.y(), scale.z(), buffer);
                            flush_current_buffer(sp.currentOnGrid, buffer, to_storage_index(a.origin), domain.grid,
                                                 policy.periodic);
                        });
                    if (!commit)
                        continue;
                    const Vector3R final_field = magnetic(end.coord);
                    const Vector3R direction = final_field.normalized();
                    // Carry an arbitrary transverse direction to encode mu in the
                    // existing velocity record. It has no gyrophase dynamics.
                    Vector3R axis = transverse - transverse.dot(direction) * direction;
                    if (axis.norm() < 1e-14)
                        axis = direction.cross(std::abs(direction.x()) < 0.8 ? Vector3R(1, 0, 0) : Vector3R(0, 1, 0));
                    const Vector3R perpendicular =
                        std::sqrt(2 * mu * final_field.norm() / sp.mass()) * axis.normalized();
                    balance.endpoints.push_back({&p, end.coord, orbit.parallel * direction, perpendicular});
                    const double factor = 0.5 * sp.mpw() * sp.mass();
                    balance.parallel_energy += factor * orbit.parallel * orbit.parallel;
                    balance.energy_change += factor * (orbit.parallel - u) * (orbit.parallel + u) +
                                             sp.mpw() * mu * (final_field.norm() - initial.norm());
                }
            }
            bc_handler.apply_to_fields(sp.currentOnGrid, FieldType::CURRENT, domain);
        }
        collect_current(fieldJe);
        if (!commit)
            refine_predicted_field(matrix);
        else
            break;
    }
    solve_electric_field_from_deposited_current(fieldEn, fieldE, fieldB, fieldJe, dt_);
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);
    const Field3d midpoint = 0.5 * (fieldE + fieldEn) + fieldE_external;
    for (const std::pair<const std::string, std::reference_wrapper<ParticlesArray>>& entry : charged_species) {
        ParticlesArray& sp = entry.second.get();
        const Balance& balance = balances.at(entry.first);
        const double work = dt_ * dot_product_sum(midpoint, sp.currentOnGrid, bc_handler.active_range(domain.grid));
        const double defect = work - balance.energy_change;
        double lambda = 1;
        if (balance.parallel_energy > 0)
            lambda = std::sqrt(1 + defect / balance.parallel_energy);
        else if (std::abs(defect) > 1e-13 || !std::isfinite(defect))
            throw std::runtime_error("DriftKinetic has no parallel energy for correction");
        if (!std::isfinite(lambda) || lambda <= 0)
            throw std::runtime_error("DriftKinetic invalid parallel energy correction, reduce Dt");
        for (const Endpoint& end : balance.endpoints) {
            end.particle->coord = end.position;
            end.particle->velocity = lambda * end.parallel + end.perpendicular;
        }
        bc_handler.apply_to_particles(sp, species, domain);
        sp.update_cells(domain);
    }
}

// Secondaries born on a wall carry its charge back into the domain: their
// birth current enters E^{n+1} as an impulse, -dt J_birth, so div E holds
// their charge in the same step. The change of field energy is a source,
// like the kinetic energy of the secondaries.
void SimulationEcsimCorr::add_wall_birth_field() {
    RECORD_TIMER;
    birth_field_energy_ = 0;
    if (!has_wall_births(bc_handler.pending_secondaries()))
        return;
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
