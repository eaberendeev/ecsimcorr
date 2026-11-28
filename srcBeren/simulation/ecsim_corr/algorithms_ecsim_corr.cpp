#include <cmath>
#include <stdexcept>

#include "diagnostics/Diagnostic.h"
#include "runtime/log_macros.h"
#include "simulation_ecsim_corr.h"

void SimulationEcsimCorr::rescale_velocities_for_energy_balance(ParticlesArray& sort, const double dt,
                                                                double predictor_power) {
    RECORD_TIMER;
    if (sort.is_neutral())
        return;

    const Field3d fieldEp_corr_full = 0.5 * (fieldE + fieldEn) + fieldE_external;

    const auto& currentOnGrid = sort.currentOnGrid;
    const auto& domain = sort.get_domain();

    const IndexRange irange = bc_handler.active_range(domain.grid);

    const double corrected_field_power = dot_product_sum(fieldEp_corr_full, currentOnGrid, irange);

    const double energyK = sort.get_kinetic_energy();
    if (energyK <= 0.0)
        return;
    // K' is the kinetic energy after the Boris predictor, including particles
    // whose saved wall fate has not yet been applied. Both P values are powers
    // in code energy/time units: P_corr = <(E^n+E^{n+1})/2 + E_ext, J_Esirkepov>,
    // P_pred = sum(q*mpw*(v^n+v')/2 . E_predictor). Scaling v' by lambda gives
    // K_scaled = K' + dt*(P_corr-P_pred), hence lambda^2 = 1+dt*(P_corr-P_pred)/K'.
    // This is the discrete scheme correction; no port-work term is added.
    const double lambda = std::sqrt(1 + dt * (corrected_field_power - predictor_power) / energyK);
    if (!std::isfinite(lambda) || lambda <= 0.0)
        throw std::runtime_error("Invalid velocity correction factor for " + sort.name() +
                                 ": lambda=" + std::to_string(lambda));

    LOG_STEP("  lambda " << sort.name() << "=" << lambda << "\n");

    int64_t totalParticles = 0;
    timer::FlatTimer timerWrap("OMP section wrap");
#pragma omp parallel reduction(+ : totalParticles)
    {
        timer::FlatTimer timerOMP("OMP section", sort.size());
#pragma omp for schedule(dynamic, sort.omp_granularity())
        for (auto pk = 0; pk < sort.size(); ++pk) {
            std::vector<Particle>& currVec = sort(pk);
            totalParticles += currVec.size();
            for (auto& particle : currVec) {
                particle.velocity = lambda * particle.velocity;
            }
        }

        timerOMP.m = sizeof(double) * 3 * totalParticles;
        timerOMP.unit = timer::MeasureUnit::byte;
    }
    timerWrap.m = sizeof(double) * 3 * totalParticles;
    timerWrap.unit = timer::MeasureUnit::byte;
    timerWrap.finish();
}

void SimulationEcsimCorr::solve_electric_field_from_deposited_current(Field3d& En, const Field3d& E, const Field3d& B,
                                                                      const Field3d& J, const double dt) {
    solve_endpoint_field(En, E, endpoint_field_rhs(endpoint_field_without_current(E, B, dt), J, dt));
}

Field3d SimulationEcsimCorr::endpoint_field_without_current(const Field3d& E, const Field3d& B, double dt) const {
    RECORD_TIMER;
    return E + dt * (maxwell.curlB * B) + field_system.M * E;
}

Field3d SimulationEcsimCorr::endpoint_field_rhs(const Field3d& endpoint_without_current, const Field3d& current,
                                               double dt) const {
    RECORD_TIMER;
    Field3d rhs = endpoint_without_current - dt * current;
    impose_dirichlet_rhs(rhs, bc_handler.electric_dirichlet(domain), domain);
    return rhs;
}

void SimulationEcsimCorr::solve_endpoint_field(Field3d& En, const Field3d& E, const Field3d& rhs) {
    RECORD_TIMER;

    Field3d solution = field_system.restrict(E);
    const double err = solve_field(field_system.IM, field_system.restrict_rhs(rhs), solution);
    field_system.prolong(solution, rhs, En);
    LOG_STEP("  corr solver error=" << err << "\n");
}
