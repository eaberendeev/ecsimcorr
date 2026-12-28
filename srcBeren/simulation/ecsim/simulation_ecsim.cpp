// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "simulation_ecsim.h"

#include "algorithms_ecsim.h"
#include "diagnostics/EnergyMeasurements.h"
#include "runtime/profiler.h"

void SimulationEcsim::drift_particles_and_assemble_response() {
    RECORD_TIMER;

    const double dt = dt_;
    sum_fields(fieldB, fieldBInit, fieldBFull);

    for (ParticlesArray* sp_ptr : ordered_species) {
        ParticlesArray& sp = *sp_ptr;
        // x^{n-1/2} -> x^{n+1/2}
        sp.move(dt);
        sp.update_cells(domain);
        bc_handler.apply_to_particles(sp, species, domain);
        sp.exchange_pending();
    }

    // Response L and predicted current Jp(x^{n+1/2}, v^n) in one pass.
    assembleLmat2(dt);

    // Discrete filtered-current power <E0, Jp_raw>, measured before the mask.
    filtered_current_power_ = dot_product_sum(fieldE0, fieldJp, bc_handler.active_range(domain.grid));
    bc_handler.apply_nonperiodic_to_fields(fieldJp, FieldType::CURRENT, domain);
    field_system.apply_boundaries_to_L(bc_handler);
}

void SimulationEcsim::solve_predicted_electric_field() {
    predict_electric_field(fieldEp, fieldE, fieldE_external, fieldB, fieldJp);
    bc_handler.apply_to_fields(fieldEp, FieldType::ELECTRIC, domain);
}

void SimulationEcsim::advance_particle_velocities() {
    RECORD_TIMER;

    const double dt = dt_;
    const Field3d& e_full = total_predicted_electric_field();
    for (Species::value_type& kv : species) {
        ParticlesArray& sp = *kv.second;
        // v^n -> v^{n+1} in (E'_{n+1/2} + E_ext, B^n + B_ext).
        algorithmsECSIM::predict_velocity<SHAPE>(sp, e_full, fieldBFull, dt);
    }
}

void SimulationEcsim::advance_electric_field_midpoint() {
    // E^{n+1} = 2 E'_{n+1/2} - E^n (both Ep and E already have synced halos).
    linear_combine(2.0, fieldEp, -1.0, fieldE, fieldEn);
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);
}

void SimulationEcsim::make_step([[maybe_unused]] const int timestep) {
    RECORD_TIMER_PARAMS(timestep);

    drift_particles_and_assemble_response();
    solve_predicted_electric_field();
    advance_particle_velocities();
    advance_electric_field_midpoint();
    advance_magnetic_field();
    commit_step_secondaries();
}

void SimulationEcsim::prepare_diagnostic_currents() {
    for (ParticlesArray* sp : ordered_species) {
        deposit_species_point_current(*sp);
    }
}

void SimulationEcsim::diagnostic_values(Diagnostics& diagnostic) const {
    const Field3d response = field_system.compute_response_field(fieldE, fieldEn);
    measure_ecsim_energy(diagnostic, species, energy_fields(), response, bc_handler.active_range(domain.grid), dt_,
                         dampingEnergy_, filtered_current_power_);
}
