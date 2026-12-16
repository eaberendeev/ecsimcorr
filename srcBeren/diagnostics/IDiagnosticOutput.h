#pragma once

#include "diagnostics/FieldSlices.h"

class Diagnostics;
class DiagnosticMeasurements;

// === Base class for all configurable diagnostic outputs ===
// Pattern: virtual method + factory, like IDistribution in particles/particle_sources.h
class IDiagnosticOutput {
   public:
    virtual ~IDiagnosticOutput() = default;

    // Register only measurements needed by this output at the current step.
    virtual void request_measurements(int, DiagnosticMeasurements&) const {
    }

    // The scalar values of Diagnostics are read at this step, so they must be measured.
    virtual bool reads_values(int) const {
        return false;
    }

    // The fields or the species currents are read at this step, directly or through the
    // measurements. A scheme that keeps them on a device copies them only for such a step.
    virtual bool reads_fields(int) const {
        return true;
    }

    // When non-null, this output reads fields/currents only on these 2D planes at this step.
    virtual const SliceIndices* read_field_planes(int) const {
        return nullptr;
    }

    // Continuity needs both endpoints of the selected step, before output time.
    virtual bool checks_charge_continuity(int) const {
        return false;
    }

    virtual void output(int timestep, const Diagnostics& values, const DiagnosticMeasurements& measured) = 0;

    // Called once after the simulation loop: flushes residual averaged windows
    // and closes any files. Must be idempotent.
    virtual void finalize() {
    }
};
