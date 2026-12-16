#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "diagnostics/Diagnostic.h"
#include "diagnostics/IDiagnosticOutput.h"
#include "simulation/simulation.h"
#include "whitney_pic.h"

namespace symplectic_cuda {
class State;
}

class SimulationSymplectic : public Simulation {
   public:
    using Simulation::Simulation;
    void init() override;
    void init_fields() override;
    void prepare_step(int timestep) override;
    void make_step(int timestep) override;
    void make_diagnostic(int timestep) override;
    void finalize() override;

    // sum(F^2)/2 over one physical copy of the periodic mesh.
    double field_energy(const Field3d& field) const;

    // div E - rho with the Whitney nodal charge of every charged species.
    Field3d gauss_defect() const;

    // Energies, Gauss defect and div B of the current state.
    void diagnostic_values(Diagnostics& values) const;

    // Completes the pending particle flows of the last step, so that E, B, x and v all
    // belong to its time; adds their current to the species current of the step.
    void synchronize();

    // E, B and the neutrals belong to the integer time n of the last step. The charged
    // particles lack its electric kick and last kinetic flows until the next step or
    // synchronize(); recovery stores this state. Self-consistent B includes the initial
    // uniform magnetic flux; ExternalFieldB is kept apart. Ghost nodes always hold the
    // periodic images of the physical nodes.
    Field3d electric, magnetic;

   private:
    // One pass of the charged particles at fixed B: the pending kick, if any, then `flows`;
    // the particles injected by prepare_step then pass `newborn_flows` alone.
    void particle_pass(const std::vector<symplectic::AxisFlow>& flows,
                       const std::vector<symplectic::AxisFlow>& newborn_flows = {});
    // The pending kick and flows, with their wall losses; synchronize() without the downloads.
    void complete_pending();
    // advance_particles of one charged species with its deposit: E -= J dt, current += J.
    void advance_charged(ParticlesArray& sp, const Field3d* kick, const std::vector<symplectic::AxisFlow>& flows);
    // Kinetic energy the walls absorbed in this step so far, all species.
    double wall_losses() const;
    void magnetic_flow(double dt);
    // scratch_ = curl * field, with the wall conditions of the result type.
    void apply_curl(const ThreadPartitionedSparseMatrix<double>& curl, const Field3d& field, FieldType result);
    // HB(dt/2) HE(dt) HB(dt/2) without the kick. Leaves the E of the kick in kick_field_.
    void field_flow();
    // The E of the pending kick from the state after the field flow, as after a restart.
    void restore_kick_field();
    // BEREN_SYMPLECTIC_CUDA: moves the fields and the charged particles to the device.
    void start_device();
    // Copies the device fields and species currents, or the charged particles, to the host.
    void download_device_fields();
    void download_device_particles();

    // Charged particles injected by prepare_step on the host, until the pass of the step.
    std::map<std::string, std::vector<Particle>> newborn_;
    // Dt of the step whose kick and last kinetic flows are pending; 0 when synchronous.
    double pending_dt_ = 0;
    bool synchronous_diagnostics_ = false;
    // A curl or the path-integrated current of one species inside one pass; never checkpointed.
    Field3d scratch_;
    // E of the pending kick: between the two HB.
    Field3d kick_field_;
    Field3d zero_field_, external_magnetic_;
    bool open_ = false;
    Field3d gauss_initial_;
    // Nodes with a complete divergence stencil, for the Gauss defect with open walls.
    std::vector<char> gauss_nodes_;
    double energy_initial_ = 0;
    // Energy injected minus energy lost at the walls since the start.
    double boundary_energy_ = 0;
    // Device state of the charged species in device_species_; the host keeps the neutrals.
    std::shared_ptr<symplectic_cuda::State> device_;
    std::vector<ParticlesArray*> device_species_;
    bool host_particles_current_ = true;
    std::unique_ptr<Diagnostics> diagnostic_;
    std::vector<std::unique_ptr<IDiagnosticOutput>> outputs_;
};
