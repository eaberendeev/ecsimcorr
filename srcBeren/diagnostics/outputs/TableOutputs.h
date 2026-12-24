#pragma once

#include <fstream>
#include <string>
#include <vector>

#include "diagnostics/Diagnostic.h"
#include "diagnostics/IDiagnosticOutput.h"

// === Shared table output (energy.txt / boundary.txt) ===
class TableOutput : public IDiagnosticOutput {
   public:
    void output(int timestep, const Diagnostics& energy_diag, const DiagnosticMeasurements&) override;
    void finalize() override;

    bool reads_values(int step) const override {
        return step % interval_ == 0;
    }

    bool needs_global_fields(int) const override {
        return false;
    }

   protected:
    TableOutput(const std::string& filename, double dt, int interval);
    virtual const std::vector<std::string>& column_order(const Diagnostics& diag) const = 0;

   private:
    std::ofstream file_;
    std::string filename_;
    double dt_;
    int interval_;
    bool header_written_;
};

// === Energy balance (energy.txt) ===
class EnergyBalanceOutput : public TableOutput {
   public:
    EnergyBalanceOutput(double dt, int interval) : TableOutput("energy.txt", dt, interval) {
    }

   protected:
    const std::vector<std::string>& column_order(const Diagnostics& diag) const override {
        return diag.valueOrder;
    }
};

// === Boundary stats (boundary.txt) ===
class BoundaryOutput : public TableOutput {
   public:
    BoundaryOutput(double dt, int interval) : TableOutput("boundary.txt", dt, interval) {
    }

   protected:
    const std::vector<std::string>& column_order(const Diagnostics& diag) const override {
        return diag.boundaryOrder;
    }
};

// === Console summary (per-step print) ===
class ConsoleOutput : public IDiagnosticOutput {
    double dt_;
    int time_decimals_;

   public:
    ConsoleOutput(double dt);

    bool reads_values(int) const override {
        return true;
    }

    bool needs_global_fields(int) const override {
        return false;
    }

    void output(int timestep, const Diagnostics& energy_diag, const DiagnosticMeasurements&) override;
};

// Full-grid norms of (rho^{n+1}-rho^n)/dt + div J for selected Corr steps.
class ChargeContinuityOutput : public IDiagnosticOutput {
    std::ofstream file_;
    double dt_;
    int interval_;

   public:
    ChargeContinuityOutput(double dt, int interval);

    bool checks_charge_continuity(int step) const override {
        return step > 0 && step % interval_ == 0;
    }

    bool needs_global_fields(int) const override {
        return false;
    }

    void output(int timestep, const Diagnostics& values, const DiagnosticMeasurements&) override;

    void finalize() override {
        if (file_.is_open()) {
            file_.close();
        }
    }
};
