#pragma once

#include <cassert>
#include <memory>
#include <utility>
#include <vector>

#include "diagnostics/IDiagnosticOutput.h"
#include "fields/local_field_ops.h"
#include "particles/particle_array.h"

namespace simulation_detail {

// RAII guard that temporarily gathers per-species currentOnGrid into global
// buffers on diagnostic steps that write current slices/dumps, restoring the
// local buffers even if an output throws.
struct ScopedGlobalCurrents {
    std::vector<std::pair<ParticlesArray*, Field3d>> saved;

    void gather(const std::vector<ParticlesArray*>& ordered_species, const local_fields::LocalFieldGrid& grid) {
        for (ParticlesArray* sp_ptr : ordered_species) {
            ParticlesArray& sp = *sp_ptr;
            if (sp.currentOnGrid.is_local()) {
                Field3d global_j;
                grid.gather_field(sp.currentOnGrid, global_j);
                saved.emplace_back(&sp, std::move(sp.currentOnGrid));
                sp.currentOnGrid = std::move(global_j);
            } else {
                grid.halo().gather_all_global(sp.currentOnGrid.data().data(), sp.currentOnGrid.origin(),
                                              sp.currentOnGrid.alloc_size(), 3);
            }
        }
    }

    ~ScopedGlobalCurrents() {
        for (std::pair<ParticlesArray*, Field3d>& entry : saved) {
            entry.first->currentOnGrid = std::move(entry.second);
        }
    }
};

// Gather E/B (into lazy global buffers or in-place global buffers) and species
// currents only when an active output needs global data on `timestep`.
inline void prepare_global_diagnostic_data(int timestep, const std::vector<std::unique_ptr<IDiagnosticOutput>>& outputs,
                                           const local_fields::LocalFieldGrid& grid, bool use_global_buffers,
                                           Field3d& local_E, Field3d& local_B, Field3d& diag_E, Field3d& diag_B,
                                           const std::vector<ParticlesArray*>& ordered_species,
                                           ScopedGlobalCurrents& current_guard) {
    if (Mpi::num_procs() <= 1) {
        return;
    }
    bool need_fields = false;
    bool need_currents = false;
    for (const std::unique_ptr<IDiagnosticOutput>& out : outputs) {
        if (out->needs_global_fields(timestep)) {
            assert(out->uses_global_fields() &&
                   "output returned needs_global_fields=true without uses_global_fields=true");
            need_fields = true;
        }
        if (out->needs_global_currents(timestep)) {
            need_currents = true;
        }
    }
    if (need_fields) {
        if (use_global_buffers) {
            grid.gather_field(local_E, diag_E);
            grid.gather_field(local_B, diag_B);
        } else {
            grid.halo().gather_all_global(local_E.data().data(), local_E.origin(), local_E.alloc_size(), 3);
            grid.halo().gather_all_global(local_B.data().data(), local_B.origin(), local_B.alloc_size(), 3);
        }
    }
    if (need_currents) {
        current_guard.gather(ordered_species, grid);
    }
}

}   // namespace simulation_detail
