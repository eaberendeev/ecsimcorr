#pragma once

#include <algorithm>
#include <string>
#include <vector>

#include "diagnostics/DiagnosticOutputSettings.h"
#include "diagnostics/IDiagnosticOutput.h"
#include "particles/particle_array.h"
#include "utils/containers.h"

// === Checkpoint / recovery ===
class RecoveryOutput : public IDiagnosticOutput {
    const Field3d& fieldEn_;
    const Field3d& fieldBn_;
    const Species& species_;
    int interval_;
    int initial_step_;

   public:
    RecoveryOutput(const Field3d& fieldEn, const Field3d& fieldBn, const Species& species, int interval,
                   int initial_step);

    bool uses_global_fields() const override {
        return true;
    }

    bool needs_global_fields(int timestep) const override {
        const int effective = (timestep == 0) ? initial_step_ : timestep;
        return effective % interval_ == 0;
    }

    void output(int timestep, const Diagnostics&, const DiagnosticMeasurements&) override;
};

// === 3D field dump at specific timesteps ===
class Fields3DOutput : public IDiagnosticOutput {
    std::vector<OutputField> fields_;
    std::vector<int> timesteps_;

   public:
    Fields3DOutput(const std::vector<OutputField>& fields, const std::vector<int>& timesteps);

    bool uses_global_fields() const override {
        return true;
    }

    bool needs_global_fields(int timestep) const override {
        return std::find(timesteps_.begin(), timesteps_.end(), timestep) != timesteps_.end();
    }

    void output(int timestep, const Diagnostics&, const DiagnosticMeasurements&) override;
};

// === 3D all-field + per-species dump at specific timesteps ===
// Writes fields (E/B/En/Bn/E_ex/B_init) + per-species density/current as 3D binary files
class Full3DAllOutput : public IDiagnosticOutput {
    const Field3d& fieldEn_;
    const Field3d& fieldBn_;
    const Field3d& fieldE_external_;
    const Field3d& fieldBInit_;
    const Species& species_;
    std::vector<int> timesteps_;

   public:
    Full3DAllOutput(const Field3d& fieldEn, const Field3d& fieldBn, const Field3d& fieldE_external,
                    const Field3d& fieldBInit, const Species& species, const std::vector<int>& timesteps);
    void request_measurements(int timestep, DiagnosticMeasurements& measured) const override;

    bool uses_global_fields() const override {
        return true;
    }

    bool needs_global_fields(int timestep) const override {
        return std::find(timesteps_.begin(), timesteps_.end(), timestep) != timesteps_.end();
    }

    bool needs_global_currents(int timestep) const override {
        return std::find(timesteps_.begin(), timesteps_.end(), timestep) != timesteps_.end();
    }

    void output(int timestep, const Diagnostics&, const DiagnosticMeasurements&) override;
};
