// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2024, for licensing details see the LICENSE file

#pragma once

#ifndef SIMULATION_ECSIM_CORR_H
#define SIMULATION_ECSIM_CORR_H

#include <map>
#include <string>

#include "drift_response.h"
#include "fields/block_jacobi.h"
#include "fields/gmres.h"
#include "grid/domain.h"
#include "guiding_center.h"
#include "particles/particle_array.h"
#include "simulation/ecsim/simulation_ecsim_base.h"
#include "simulation/simulation.h"
#include "utils/containers.h"

// Corr uses the ECSIM predictor, but owns both half-paths and the correction.
class SimulationEcsimCorr : public SimulationEcsimBase {
   public:
    using SimulationEcsimBase::SimulationEcsimBase;
    void init_fields() override;
    void init_particles(const nlohmann::json& config) override;
    void prepare_step(int timestep) override;
    // Current averaged over both half-paths; reset before each Corr step.
    Field3d fieldJe;
    void make_step(const int timestep) override;

    ShapeType diagnostic_density_shape() const override {
        return SHAPE_CH;
    }

    void rescale_velocities_for_energy_balance(ParticlesArray& sort, const double dt, double predictor_power);
    void diagnostic_values(Diagnostics& diagnostic) const override;
    // Storage right-hand side b of (I-M) E^{n+1} = b for the deposited current J.
    Field3d endpoint_rhs(const Field3d& E, const Field3d& B, const Field3d& J, const double dt);
    void solve_electric_field_from_deposited_current(Field3d& En, const Field3d& E, const Field3d& B, const Field3d& J,
                                                     const double dt);

   private:
    std::optional<ChargeContinuityResidual> continuity_;
    void prepare_diagnostic_currents() override;

    // One species' Boris power and wall decisions belong to the same half-step.
    // Particle addresses in boundary_events remain valid until boundary application;
    // do not reorder, inject or redistribute particles between these two stages.
    struct SpeciesSecondHalfStep {
        double predictor_power = 0;   // sum(q*mpw*v_mid . E_predictor), in code energy/time units
        ParticleBoundaryEvents boundary_events;
    };

    using SecondHalfStepResults = std::map<std::string, SpeciesSecondHalfStep>;

    // One species' current of a corrector pass; species are deposited in turn.
    Field3d trial_current_;

    // "CorrectorPasses": extra velocity pushes per step, each with the predicted
    // field moved towards (E^n+E^{n+1})/2. Zero keeps the single-pass scheme.
    int corrector_passes_ = 0;
    bool quadratic_point_predictor_ = false;

    bool drift_kinetic_ = false;
    bool magnetic_feedback_ = false;
    std::map<std::string, corr_drift::Paths> drift_paths_;
    Field3d magnetization_;
    Field3d mag_current_;
    Field3d trial_B_mid_;
    Field3d trial_B_end_;
    corr_drift::ResponseScratch drift_response_scratch_;
    solvers::GmresWorkspace gmres_workspace_;
    solvers::DiagonalPreconditioner gmres_preconditioner_;
    bool gmres_preconditioner_ready_ = false;
    void advance_magnetic_field();
    void advance_guiding_centers();
    void advance_full_orbits();
    void drift_half_step_and_assemble_response();
    void deposit_trial_current();
    Field3d quadratic_point_residual();
    void refine_predicted_field(const Operator& A);
    SecondHalfStepResults advance_velocities_and_deposit_second_half_current();
    void correct_particle_energy_and_apply_boundaries(SecondHalfStepResults& second_half_step);
    void add_wall_birth_field();

    // Field energy added by the birth current of this step's wall secondaries.
    double birth_field_energy_ = 0;
};

#endif
