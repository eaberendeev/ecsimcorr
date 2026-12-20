#pragma once

#include <string>
#include <vector>

#include "diagnostics/AveragedField2D.h"
#include "diagnostics/DiagnosticMeasurements.h"
#include "diagnostics/DiagnosticOutputSettings.h"
#include "diagnostics/IDiagnosticOutput.h"
#include "grid/domain.h"
#include "particles/particle_array.h"
#include "utils/containers.h"

// === 2D field slices (E, B) ===
class Fields2DOutput : public IDiagnosticOutput {
    std::vector<OutputField> fields_;
    int interval_;

    // Усреднение по окну average_steps_ шагов (0 — выключено)
    int average_steps_ = 0;
    AveragedField2D average_;

    void write_averages(int sequence) const;

   public:
    Fields2DOutput(const Domain& domain, const SliceOutputSettings& settings, const std::vector<OutputField>& fields);

    bool reads_fields(int timestep) const override {
        return average_steps_ > 0 || (interval_ > 0 && timestep % interval_ == 0);
    }

    const SliceIndices* read_field_planes(int timestep) const override {
        return reads_fields(timestep) ? &average_.planes() : nullptr;
    }

    void output(int timestep, const Diagnostics&, const DiagnosticMeasurements&) override;
    void finalize() override;
};

// Density is measured on request; current is prepared by the scheme.
// Second moments are exposed as selected planes, including bulk flow.
enum class SpeciesGridQuantity { Density, Current, SecondMoment };

class Species2DOutput : public IDiagnosticOutput {
   public:
    Species2DOutput(const Species& species, const Domain& domain, const SliceOutputSettings& settings,
                    const std::vector<std::string>& species_names, SpeciesGridQuantity quantity);
    void request_measurements(int timestep, DiagnosticMeasurements& measured) const override;

    bool reads_fields(int timestep) const override {
        return quantity_ == SpeciesGridQuantity::Current &&
               (average_steps_ > 0 || (interval_ > 0 && timestep % interval_ == 0));
    }

    const SliceIndices* read_field_planes(int timestep) const override {
        return reads_fields(timestep) ? &average_.planes() : nullptr;
    }

    void output(int timestep, const Diagnostics&, const DiagnosticMeasurements& measured) override;
    void finalize() override;

   private:
    const Species& species_;
    std::vector<std::string> species_names_;
    int interval_;
    int average_steps_;
    SpeciesGridQuantity quantity_;
    AveragedField2D average_;
    const ParticlesArray& require_species(const std::string& name) const;
    void write_averages(int sequence) const;
};

// Sum only charged species; density is scalar and current has three components.
class TotalGrid2DOutput : public IDiagnosticOutput {
    SliceIndices planes_;
    int interval_;
    TotalGridQuantity quantity_;

   public:
    TotalGrid2DOutput(const Domain& domain, const DiagnosticPlanes& planes, int interval, TotalGridQuantity quantity);
    void request_measurements(int timestep, DiagnosticMeasurements& measured) const override;

    bool reads_fields(int timestep) const override {
        return quantity_ == TotalGridQuantity::Current && timestep % interval_ == 0;
    }

    const SliceIndices* read_field_planes(int timestep) const override {
        return reads_fields(timestep) ? &planes_ : nullptr;
    }

    void output(int timestep, const Diagnostics&, const DiagnosticMeasurements& measured) override;
};
