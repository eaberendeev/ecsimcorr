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

    sum_fields(fieldB, fieldBInit, fieldBFull);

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
        sum_fields(fieldEp, fieldE_external, fieldE_full_scratch_);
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

    // calculate fieldEn = 2*fieldEp - fieldE (both Ep and E have synced halos).
    linear_combine(2.0, fieldEp, -1.0, fieldE, fieldEn);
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
    sum_fields(fieldE, fieldEn, e_sum);
    Field3d response;
    field_system.allocate_field(response, 3);
    response.setZero();
    field_system.prolong_owned(field_system.apply_response_local(e_sum), response);
    measure_ecsim_energy(diagnostic, species, energy_fields(), response, bc_handler.active_range(domain.grid), dt_,
                         dampingEnergy_, filtered_current_power_);
}
