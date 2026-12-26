#pragma once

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

    // Continuity needs both endpoints of the selected step, before output time.
    virtual bool checks_charge_continuity(int) const {
        return false;
    }

    // True when this output ever reads global field arrays (controls lazy global buffer allocation).
    virtual bool uses_global_fields() const {
        return false;
    }

    // True when this output reads global field arrays at this step (slices, 3D dumps, probes, recovery).
    virtual bool needs_global_fields(int) const {
        return false;
    }

    // True when this output reads global per-species currentOnGrid arrays.
    virtual bool needs_global_currents(int) const {
        return false;
    }

    virtual void output(int timestep, const Diagnostics& values, const DiagnosticMeasurements& measured) = 0;

    // Called once after the simulation loop: flushes residual averaged windows
    // and closes any files. Must be idempotent.
    virtual void finalize() {
    }
};
