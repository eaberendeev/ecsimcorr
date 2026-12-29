#include "StateOutputs.h"

#include <algorithm>
#include <set>

#include "diagnostics/DiagnosticMeasurements.h"
#include "io/field_io.h"
#include "io/recovery.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"
#include "utils/util.h"

namespace {
// Full volumes are materialized only by the writer and only on output steps.
Field3d gather_volume(const Field3d& field) {
    Mpi::FieldHalo halo(field.sizes(), {}, GHOST_CELLS);
    Field3d volume;
    if (Mpi::is_root()) {
        volume.resize(field.sizes(), field.nd());
    }
    halo.gather_to_global(field.data().data(), field.origin(), field.alloc_size(), volume.data().data(), field.nd(),
                          /*root_only=*/true);
    return volume;
}

void dump_volume(const Field3d& field, const std::string& path) {
    if (Mpi::num_procs() == 1) {
        write_field_to_file(path, field);
        return;
    }
    const Field3d volume = gather_volume(field);
    if (Mpi::is_root()) {
        write_field_to_file(path, volume);
    }
}
}   // namespace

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
        if (Mpi::num_procs() == 1) {
            write_recovery(fieldEn_, fieldBn_, species_, timestep, measurements.pending_dt());
        } else {
            const Field3d electric = gather_volume(fieldEn_);
            const Field3d magnetic = gather_volume(fieldBn_);
            write_recovery(electric, magnetic, species_, timestep, measurements.pending_dt());
        }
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
    if (std::find(timesteps_.begin(), timesteps_.end(), timestep) == timesteps_.end()) {
        return;
    }
    for (const OutputField& selected : fields_) {
        const std::string filename =
            ".//Fields//Diag3D//" + std::string(selected.basename) + "_" + std::to_string(timestep) + ".3d";
        if (selected.extra) {
            const Field3d total = *selected.field + *selected.extra;
            dump_volume(total, filename);
        } else {
            dump_volume(*selected.field, filename);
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
        for (const Species::value_type& kv : species_) {
            ensure_directory(".//Full3D//Particles//" + kv.second->name());
        }
    }
}

void Full3DAllOutput::request_measurements(int timestep, DiagnosticMeasurements& measured) const {
    if (std::find(timesteps_.begin(), timesteps_.end(), timestep) != timesteps_.end()) {
        for (const Species::value_type& kv : species_) {
            measured.request_density(kv.first);
        }
    }
}

void Full3DAllOutput::output(int timestep, const Diagnostics&, const DiagnosticMeasurements& measured) {
    RECORD_TIMER;
    if (std::find(timesteps_.begin(), timesteps_.end(), timestep) == timesteps_.end()) {
        return;
    }

    const std::string tstr = std::to_string(timestep);

    const std::string base = ".//Full3D//Fields//";
    dump_volume(fieldEn_, base + "En_" + tstr + ".3d");
    dump_volume(fieldBn_, base + "Bn_" + tstr + ".3d");
    dump_volume(fieldE_external_, base + "E_ex_" + tstr + ".3d");
    dump_volume(fieldBInit_, base + "B_init_" + tstr + ".3d");
    dump_volume(fieldEn_ + fieldE_external_, base + "E_" + tstr + ".3d");
    dump_volume(fieldBn_ + fieldBInit_, base + "B_" + tstr + ".3d");
    std::set<std::string> names;
    for (const Species::value_type& kv : species_) {
        names.insert(kv.first);
    }
    for (const std::string& name : names) {
        const ParticlesArray& sp = *species_.at(name);
        const std::string dir = ".//Full3D//Particles//" + sp.name() + "//";
        dump_volume(measured.density(name), dir + "Density_" + tstr + ".3d");
        dump_volume(sp.currentOnGrid, dir + "Current_" + tstr + ".3d");
    }
}
