#include "StateOutputs.h"

#include <algorithm>

#include "diagnostics/DiagnosticMeasurements.h"
#include "io/field_io.h"
#include "io/recovery.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"
#include "utils/util.h"

// ============================================================
//  RecoveryOutput
// ============================================================
RecoveryOutput::RecoveryOutput(const Field3d& fieldEn, const Field3d& fieldBn, const Species& species, int interval,
                               int initial_step)
    : fieldEn_(fieldEn), fieldBn_(fieldBn), species_(species), interval_(interval), initial_step_(initial_step) {
    RECORD_TIMER;
    if (Mpi::is_root()) {
        ensure_directory(".//Recovery");
        ensure_directory(".//Recovery//Fields");
        ensure_directory(".//Recovery//Particles");
    }
}

void RecoveryOutput::output(int timestep, const Diagnostics&, const DiagnosticMeasurements& measurements) {
    RECORD_TIMER;
    if (timestep == 0) {
        timestep = initial_step_;
    }
    if (timestep % interval_ == 0) {
        write_recovery(fieldEn_, fieldBn_, species_, timestep, measurements.pending_dt());
    }
}

// ============================================================
//  Fields3DOutput
// ============================================================
Fields3DOutput::Fields3DOutput(const std::vector<OutputField>& fields, const std::vector<int>& timesteps)
    : fields_(fields), timesteps_(timesteps) {
    RECORD_TIMER;
    if (Mpi::is_root()) {
        ensure_directory(".//Fields");
        ensure_directory(".//Fields//Diag3D");
    }
}

void Fields3DOutput::output(int timestep, const Diagnostics&, const DiagnosticMeasurements&) {
    RECORD_TIMER;
    if (!Mpi::is_root() || std::find(timesteps_.begin(), timesteps_.end(), timestep) == timesteps_.end()) {
        return;
    }
    for (const auto& selected : fields_) {
        const std::string filename =
            ".//Fields//Diag3D//" + std::string(selected.basename) + "_" + std::to_string(timestep) + ".3d";
        if (selected.extra) {
            const Field3d total = *selected.field + *selected.extra;
            write_field_to_file(filename, total);
        } else {
            write_field_to_file(filename, *selected.field);
        }
    }
}

// ============================================================
//  Full3DAllOutput  — full dump at given timesteps
// ============================================================
Full3DAllOutput::Full3DAllOutput(const Field3d& fieldEn, const Field3d& fieldBn, const Field3d& fieldE_external,
                                 const Field3d& fieldBInit, const Species& species, const std::vector<int>& timesteps)
    : fieldEn_(fieldEn),
      fieldBn_(fieldBn),
      fieldE_external_(fieldE_external),
      fieldBInit_(fieldBInit),
      species_(species),
      timesteps_(timesteps) {
    RECORD_TIMER;
    if (Mpi::is_root()) {
        ensure_directory(".//Full3D");
        ensure_directory(".//Full3D//Fields");
        ensure_directory(".//Full3D//Particles");
        for (const auto& kv : species_) {
            ensure_directory(".//Full3D//Particles//" + kv.second->name());
        }
    }
}

void Full3DAllOutput::request_measurements(int timestep, DiagnosticMeasurements& measured) const {
    if (std::find(timesteps_.begin(), timesteps_.end(), timestep) != timesteps_.end()) {
        for (const auto& [name, species] : species_) {
            measured.request_density(name);
        }
    }
}

void Full3DAllOutput::output(int timestep, const Diagnostics&, const DiagnosticMeasurements& measured) {
    RECORD_TIMER;
    if (!Mpi::is_root() || std::find(timesteps_.begin(), timesteps_.end(), timestep) == timesteps_.end()) {
        return;
    }

    std::string tstr = std::to_string(timestep);

    auto dump = [&](const Field3d& f, const std::string& path) { write_field_to_file(path, f); };

    dump(fieldEn_, ".//Full3D//Fields//En_" + tstr + ".3d");
    dump(fieldBn_, ".//Full3D//Fields//Bn_" + tstr + ".3d");
    dump(fieldE_external_, ".//Full3D//Fields//E_ex_" + tstr + ".3d");
    dump(fieldBInit_, ".//Full3D//Fields//B_init_" + tstr + ".3d");

    const Field3d eFull = fieldEn_ + fieldE_external_;
    dump(eFull, ".//Full3D//Fields//E_" + tstr + ".3d");

    const Field3d bFull = fieldBn_ + fieldBInit_;
    dump(bFull, ".//Full3D//Fields//B_" + tstr + ".3d");

    for (const auto& kv : species_) {
        const auto& sp = *kv.second;
        std::string dir = ".//Full3D//Particles//" + sp.name() + "//";
        dump(measured.density(kv.first), dir + "Density_" + tstr + ".3d");
        dump(sp.currentOnGrid, dir + "Current_" + tstr + ".3d");
    }
}
