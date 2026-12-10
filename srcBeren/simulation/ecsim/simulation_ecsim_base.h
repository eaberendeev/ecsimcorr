// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2024, for licensing details see the LICENSE file

#pragma once

#ifndef SIMULATION_ECSIM_BASE_H
#define SIMULATION_ECSIM_BASE_H

#include <memory>
#include <vector>

#include "diagnostics/EnergyMeasurements.h"
#include "diagnostics/FieldSlices.h"
#include "diagnostics/IDiagnosticOutput.h"
#include "field_smoothing.h"
#include "field_system.h"
#include "fields/Damping.h"
#include "grid/domain.h"
#include "simulation/ecsim/response/response.h"
#include "simulation/simulation.h"
#include "utils/containers.h"

struct EnergyFields;

namespace ecsim_cuda {
class FieldSolver;
class ResidentState;
}   // namespace ecsim_cuda

// Shared field levels, predictor solve and lifecycle of the ECSIM family.
// Each concrete scheme owns its complete temporal sequence and diagnostic current.
// Domain/species live in Simulation; response buffers are recomputable scratch.
class SimulationEcsimBase : public Simulation {
   public:
    SimulationEcsimBase(const nlohmann::json& system_config, const nlohmann::json& particles_config, int argc,
                        char** argv, ResidentParticleSnapshots snapshots = ResidentParticleSnapshots::EveryStep);
    ~SimulationEcsimBase();
    void init_fields() override;
    void prepare_step(const int timestep) override;
    void make_step(const int timestep) override = 0;
    virtual void diagnostic_values(Diagnostics& diagnostic) const = 0;
    void make_diagnostic(const int timestep) override;
    void finalize() override;
    // Right-hand side of (I-M) E = storage_rhs on the unknowns: imposes the er0
    // Dirichlet rows on storage_rhs, whose fixed components then hold E there.
    Field3d restrict_field_rhs(Field3d& storage_rhs) const;
    // Returns the predictor matrix I-M+L; it stays valid until the next predictor_matrix() call.
    const Operator& predict_electric_field(Field3d& Ep, const Field3d& E, const Field3d& E_ex, const Field3d& B,
                                           Field3d& J, double tolerance = SLE_SOLVER_TOLERANCE);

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

   protected:
    bool resident_step(bool correction, int corrector_passes = 0, ChargeContinuityResidual* continuity = nullptr,
                       double response_tolerance = SLE_SOLVER_TOLERANCE, double* wall_work = nullptr,
                       bool quadratic_predictor = false);
    bool download_resident_energy_response(Field3d& response) const;
    const std::map<std::string, ParticleMoments>* resident_moments() const;
    const DeviceFieldEnergies* resident_field_energies() const;
    bool resident_fields_lazy() const;
    double solve_field(const Operator& matrix, const Field3d& rhs, Field3d& solution,
                       double tolerance = SLE_SOLVER_TOLERANCE) const;
    // The predictor with FieldSmoothing, solved by its product.
    double solve_smoothed_predictor(const Field3d& rhs, Field3d& solution,
                                    double tolerance = SLE_SOLVER_TOLERANCE) const;
    // S `field` on the unknowns, copied to the images; fixed components kept.
    Field3d smoothed_field(const Field3d& field) const;
    void init_smoothing();
    FieldSmoothing smoothing_;
    // `compatible_electric`: the ECSIM-Corr force, linear along and quadratic across each component.
    bool push_velocities_on_gpu(ParticlesArray& particles, const Field3d& electric, const Field3d& magnetic,
                                bool compatible_electric, double* predictor_power = nullptr) const;
    bool charge_continuity_requested(int timestep);
    virtual void prepare_diagnostic_currents() = 0;
    EnergyFields energy_fields() const;
    Field3d fieldE0;   // поле-шаблон Дирихле: на кольце er0 стоит предписанное значение, вне кольца нули
    // <E0,Jp_raw> before the current mask, in code energy/time units.
    // Overwritten during response assembly each step; dt times this value
    // enters the discrete energy residual. Initially zero, recomputed on restart.
    double filtered_current_power_ = 0.0;

   private:
    // The corrector's I-M matrix is constant for one initialized simulation.
    mutable std::shared_ptr<ecsim_cuda::FieldSolver> cuda_corrector_;
    std::shared_ptr<ecsim_response::cuda::ResponseAssembly> cuda_response_;
    std::shared_ptr<ecsim_cuda::FieldSolver> cuda_predictor_;
    std::shared_ptr<ecsim_cuda::ResidentState> resident_state_;
    std::vector<ParticlesArray*> resident_species_;
    int resident_species_index(const std::string& name) const;
    const ResidentParticleSnapshots particle_snapshots_;
    std::map<std::string, ParticleMoments> resident_moments_;
    DeviceFieldEnergies resident_field_energies_{};
    bool has_resident_field_energies_ = false;
    bool resident_fields_lazy_ = false;
    bool resident_fields_current_ = true;
    void synchronize_resident_particles();
    void synchronize_resident_fields();
    void synchronize_resident_field_planes(const SliceIndices& planes);
    double solve_predictor(const Field3d& rhs, Field3d& solution, double tolerance);
    // Initialized with the fields; fixed while stepping and reconstructed on restart.
    DampingParameters damping_parameters_;
    // Scratch of assembleLmat2(): storage cells holding charged particles.
    Array3D<int8_t> occupied_cells_;

    void initialize_diagnostic_outputs();
    std::unique_ptr<Diagnostics> diagnostic_ptr_;
    std::vector<std::unique_ptr<IDiagnosticOutput>> outputs_;
};

#endif
