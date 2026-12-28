#pragma once

#include <initializer_list>

#include "diagnostics/Diagnostic.h"
#include "diagnostics/IDiagnosticOutput.h"
#include "fields/local_field_ops.h"
#include "simulation/simulation.h"
#include "utils/memory.h"
#include "whitney_pic.h"

class SimulationSymplectic : public Simulation {
   public:
    using Simulation::Simulation;
    void init() override;
    void init_fields() override;
    void init_particles(const nlohmann::json& j) override;
    void prepare_step(int timestep) override;
    void make_step(int timestep) override;
    void make_diagnostic(int timestep) override;
    void finalize() override;

    // sum(F^2)/2 over one physical copy of the periodic mesh.
    double field_energy(const Field3d& field) const;

    // div E - rho with the Whitney nodal charge of every charged species.
    Field3d gauss_defect() const;

    // Completes the pending particle flows of the last step, so that E, B, x and v all
    // belong to its time; adds their current to the species current of the step.
    void synchronize();

    // E, B and the neutrals belong to the integer time n of the last step. The charged
    // particles lack its electric kick and last kinetic flows until the next step or
    // synchronize(); recovery stores this state. Self-consistent B includes the initial
    // uniform magnetic flux; ExternalFieldB is kept apart. Ghost nodes always hold the
    // periodic images of the physical nodes.
    Field3d electric;
    Field3d magnetic;

   private:
    // One pass of the charged particles at fixed B: the pending kick, if any, then `flows`.
    void particle_pass(std::initializer_list<symplectic::AxisFlow> flows);
    void magnetic_flow(double dt);
    // HB(dt/2) HE(dt) HB(dt/2) without the kick. Leaves the E of the kick in kick_field_.
    void field_flow();
    // The E of the pending kick from the state after the field flow, as after a restart.
    void restore_kick_field();
    // Reduce per-rank step state and fold injection + neutral wall losses into boundary_energy_.
    void commit_step_boundary_energy();
    // Energies, Gauss defect and div B of the current state.
    void diagnostic_values(Diagnostics& values) const;

    local_fields::LocalFieldGrid local_grid_;
    Operator curlB_local_;
    Operator curlE_local_;

    // Dt of the step whose kick and last kinetic flows are pending; 0 when synchronous.
    double pending_dt_ = 0;
    // A curl or the path-integrated current of one species inside one pass; never checkpointed.
    Field3d scratch_;
    // E of the pending kick: between the two HB.
    Field3d kick_field_;
    Field3d zero_field_;
    Field3d external_magnetic_;
    bool open_ = false;
    Field3d gauss_initial_;
    // Nodes with a complete divergence stencil, for the Gauss defect with open walls.
    SmartPtr<char> gauss_nodes_;
    double energy_initial_ = 0;
    // Energy injected minus energy lost at the walls since the start.
    double boundary_energy_ = 0;
    std::unique_ptr<Diagnostics> diagnostic_;
    std::vector<std::unique_ptr<IDiagnosticOutput>> outputs_;

    // Lazily allocated global buffers used only when global-field outputs are
    // configured alongside local padded MPI fields.
    Field3d diag_electric_;
    Field3d diag_magnetic_;
    Field3d diag_zero_field_;
    Field3d diag_external_magnetic_;
    bool diag_uses_global_buffers_ = false;
};
