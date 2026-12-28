// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2024, for licensing details see the LICENSE file

#pragma once

#ifndef SIMULATION_ECSIM_BASE_H
#define SIMULATION_ECSIM_BASE_H

#include <memory>
#include <vector>

#include "diagnostics/IDiagnosticOutput.h"
#include "field_system.h"
#include "fields/Damping.h"
#include "grid/domain.h"
#include "simulation/ecsim/response/response.h"
#include "simulation/simulation.h"
#include "utils/containers.h"

struct EnergyFields;

// Shared field levels, predictor solve and lifecycle of the ECSIM family.
// Each concrete scheme owns its complete temporal sequence and diagnostic current.
// Domain/species live in Simulation; response buffers are recomputable scratch.
class SimulationEcsimBase : public Simulation {
   public:
    SimulationEcsimBase(const nlohmann::json& system_config, const nlohmann::json& particles_config, int argc,
                        char** argv);
    ~SimulationEcsimBase();
    void init_fields() override;
    void init_particles(const nlohmann::json& j) override;
    void prepare_step(const int timestep) override;
    void make_step(const int timestep) override = 0;
    virtual void diagnostic_values(Diagnostics& diagnostic) const = 0;
    void make_diagnostic(const int timestep) override;
    void finalize() override;
    // Returns the predictor matrix I-M+L; it stays valid until the next predictor_matrix() call.
    const Operator& predict_electric_field(Field3d& Ep, const Field3d& E, const Field3d& E_ex, const Field3d& B,
                                           Field3d& J);

    // Response L of the charged species and their predicted current, added to fieldJp.
    void assembleLmat2(double dt);

    EcsimFieldSystem field_system;

    // Reset in prepare_step; accumulated at this scheme's predictor positions.
    Field3d fieldJp;   // Jp(x^{n+1/2}, v^n): field-independent ECSIM response
    // prepare_step copies the previous endpoint into E/B after damping;
    // diagnostics read both endpoints before the next prepare_step.
    Field3d fieldE;            // E^n
    Field3d fieldEn;           // E^{n+1}
    Field3d fieldEp;           // predicted E^{n+1/2}
    Field3d fieldB;            // B^n
    Field3d fieldBn;           // B^{n+1}
    Field3d fieldBInit;        // prescribed, time-independent magnetic field
    Field3d fieldBFull;        // scratch B^n + BInit for particle response
    Field3d fieldE_external;   // prescribed, time-independent electric field

    // энергия полей, поглощённая damping-слоями на текущем шаге
    double dampingEnergy_ = 0;

    // curl(B) computed during predict_electric_field, reused by Corr endpoint RHS in the same step.
    Field3d step_curlB_;
    // Reusable storage-sized scratch for predictor/endpoint RHS and E_full (zero per-step allocs).
    Field3d rhs_scratch_;
    Field3d fieldE_full_scratch_;
    bool has_external_E_ = false;

   protected:
    bool charge_continuity_requested(int timestep);
    virtual void prepare_diagnostic_currents() = 0;
    EnergyFields energy_fields() const;
    // Returns fieldEp directly when no external E is active, or fieldEp + fieldE_external in scratch.
    const Field3d& total_predicted_electric_field();
    // Faraday advance B^{n+1} = B^n - (dt/2) curl(E^n + E^{n+1}) with magnetic BCs and halo sync.
    void advance_magnetic_field();
    // Flush wall-emitted secondaries, exchange cross-rank migrants, and reduce per-step stats.
    void commit_step_secondaries();
    // Clear, deposit instantaneous point current, reduce across halos, and apply nonperiodic BCs.
    void deposit_species_point_current(ParticlesArray& sp);
    Field3d fieldE0;   // поле-шаблон Дирихле: на кольце er0 стоит предписанное значение, вне кольца нули
    // <E0,Jp_raw> before the current mask, in code energy/time units.
    // Overwritten during response assembly each step; dt times this value
    // enters the discrete energy residual. Initially zero, recomputed on restart.
    double filtered_current_power_ = 0.0;

   private:
    // Initialized with the fields; fixed while stepping and reconstructed on restart.
    DampingParameters damping_parameters_;
    // Scratch of assembleLmat2(): storage cells holding charged particles.
    Array3D<int8_t> occupied_cells_;

    void initialize_diagnostic_outputs();
    std::unique_ptr<Diagnostics> diagnostic_ptr_;
    std::vector<std::unique_ptr<IDiagnosticOutput>> outputs_;
    // Lazily allocated global field buffers used ONLY when global-field
    // diagnostics/recovery are configured alongside local padded fields.
    Field3d diag_fieldEn_;
    Field3d diag_fieldBn_;
    Field3d diag_fieldE_external_;
    Field3d diag_fieldBInit_;
    bool diag_uses_global_buffers_ = false;
};

#endif
