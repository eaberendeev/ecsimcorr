// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim.h"

#include "algorithms_ecsim.h"
#include "coupling/current.h"
#include "diagnostics/EnergyMeasurements.h"
#include "runtime/profiler.h"

void SimulationEcsim::drift_particles_and_assemble_response() {
    RECORD_TIMER;

    const double dt = dt_;

    field_system.sum_padded(fieldB, fieldBInit, fieldBFull);

    for (ParticlesArray* sp_ptr : ordered_species) {
        ParticlesArray& sp = *sp_ptr;
        //  +++ x_{n-1/2} -> x_{n+1/2}
        sp.move(dt);

        sp.update_cells(domain);
        bc_handler.apply_to_particles(sp, species, domain);
        sp.exchange_pending();
    }

    // L and the predicted current J(x_{n+1/2}, v_n) in one pass.
    assembleLmat2(dt);

    // Discrete filtered-current power <E0,Jp_raw>, measured before the mask.
    filtered_current_power_ = dot_product_sum(fieldE0, fieldJp, bc_handler.active_range(domain.grid));
    bc_handler.apply_nonperiodic_to_fields(fieldJp, FieldType::CURRENT, domain);

    field_system.apply_boundaries_to_L(bc_handler);
}

void SimulationEcsim::advance_particle_velocities() {
    RECORD_TIMER;

    const double dt = dt_;

    const Field3d* e_full = &fieldEp;
    if (has_external_E_) {
        field_system.sum_padded(fieldEp, fieldE_external, fieldE_full_scratch_);
        e_full = &fieldE_full_scratch_;
    }
    for (Species::value_type& kv : species) {
        ParticlesArray& sp = *kv.second;
        // +++ get v'_{n+1} from v_{n} and E'_{n+1/2}
        algorithmsECSIM::predict_velocity<SHAPE>(sp, *e_full, fieldBFull, dt);
    }
}

void SimulationEcsim::make_step([[maybe_unused]] const int timestep) {
    RECORD_TIMER_PARAMS(timestep);

    drift_particles_and_assemble_response();

    // --- solve A*E'_{n+1/2}=f(E_n, B_n, J(x_{n+1/2})).
    predict_electric_field(fieldEp, fieldE, fieldE_external, fieldB, fieldJp);
    bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);

    advance_particle_velocities();

    // calculate fieldEn = 2*fieldEp - fieldE on padded box (both Ep and E have synced halos).
    if (fieldEn.is_local()) {
        const int64_t n = fieldEn.size();
        const double* __restrict__ ep = fieldEp.data().data();
        const double* __restrict__ e0 = fieldE.data().data();
        double* __restrict__ en = fieldEn.data().data();
#pragma omp parallel for simd schedule(static) if (n >= 16384)
        for (int64_t i = 0; i < n; ++i) {
            en[i] = 2.0 * ep[i] - e0[i];
        }
    } else {
        const Vector3I b = field_system.halo().storage_pad_lo();
        const Vector3I e = field_system.halo().storage_pad_hi();
        const int zlen = 3 * (e.z() - b.z());
        const double* __restrict__ ep = fieldEp.data().data();
        const double* __restrict__ e0 = fieldE.data().data();
        double* __restrict__ en = fieldEn.data().data();
#pragma omp parallel for collapse(2) schedule(static)
        for (int i = b.x(); i < e.x(); ++i) {
            for (int j = b.y(); j < e.y(); ++j) {
                const int base = fieldEn.local_flat_index(i, j, b.z(), 0);
#pragma omp simd
                for (int k = 0; k < zlen; ++k) {
                    en[base + k] = 2.0 * ep[base + k] - e0[base + k];
                }
            }
        }
    }
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);

    field_system.advance_magnetic_field_local(fieldBn, fieldB, fieldE, fieldEn, dt_);
    bc_handler.apply_to_fields(fieldBn, FieldType::MAGNETIC, domain);

    // Secondaries did not contribute to this step's current/response.
    // Make them visible to endpoint diagnostics and the next step.
    bc_handler.flush_species(species);
    for (ParticlesArray* sp : ordered_species) {
        sp->exchange_pending();
        sp->reduce_step_state();
    }
}

void SimulationEcsim::prepare_diagnostic_currents() {
    for (ParticlesArray* sp_ptr : ordered_species) {
        ParticlesArray& sp = *sp_ptr;
        sp.currentOnGrid.setZero();
        coupling::deposit_point_current(sp, sp.currentOnGrid);
        field_system.exchange_add_current(sp.currentOnGrid);
        bc_handler.apply_nonperiodic_to_fields(sp.currentOnGrid, FieldType::CURRENT, domain);
    }
}

void SimulationEcsim::diagnostic_values(Diagnostics& diagnostic) const {
    Field3d e_sum;
    field_system.allocate_field(e_sum, 3);
    field_system.sum_padded(fieldE, fieldEn, e_sum);
    Field3d response;
    field_system.allocate_field(response, 3);
    response.setZero();
    field_system.prolong_owned(field_system.apply_response_local(e_sum), response);
    measure_ecsim_energy(diagnostic, species, energy_fields(), response, bc_handler.active_range(domain.grid), dt_,
                         dampingEnergy_, filtered_current_power_);
}
