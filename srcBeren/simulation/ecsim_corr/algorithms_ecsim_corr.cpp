#include <cmath>
#include <stdexcept>

#include "diagnostics/Diagnostic.h"
#include "fields/solverSLE.h"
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

    rescale_kinetic_energy(sort, dt * (corrected_field_power - predictor_power));
}

void SimulationEcsimCorr::rescale_kinetic_energy(ParticlesArray& sort, double correction) {
    const double energyK = sort.get_kinetic_energy();
    if (energyK <= 0.0)
        return;
    const double lambda = std::sqrt(1 + correction / energyK);
    if (!std::isfinite(lambda) || lambda <= 0.0)
        throw std::runtime_error("Invalid velocity correction factor for " + sort.name() +
                                 ": lambda=" + std::to_string(lambda));

    LOG_STEP("  lambda " << sort.name() << "=" << lambda << "\n");
    if (lambda == 1)
        return;

    int64_t totalParticles = 0;
    timer::FlatTimer timerWrap("OMP section wrap");
#pragma omp parallel reduction(+ : totalParticles)
    {
        timer::FlatTimer timerOMP("OMP section", sort.size());
#pragma omp for schedule(dynamic, sort.omp_granularity())
        for (int pk = 0; pk < sort.size(); ++pk) {
            std::vector<Particle>& currVec = sort(pk);
            totalParticles += currVec.size();
            for (Particle& particle : currVec) particle.velocity = lambda * particle.velocity;
        }

        timerOMP.m = sizeof(double) * 3 * totalParticles;
        timerOMP.unit = timer::MeasureUnit::byte;
    }
    timerWrap.m = sizeof(double) * 3 * totalParticles;
    timerWrap.unit = timer::MeasureUnit::byte;
    timerWrap.finish();
}

Field3d SimulationEcsimCorr::endpoint_rhs(const Field3d& E, const Field3d& B, const Field3d& J, const double dt) {
    RECORD_TIMER;
    // The grid sees the deposited current through FieldSmoothing.
    Field3d rhs = E + dt * (maxwell.curlB * B - smoothed_field(J)) + field_system.M * E;
    // Единая Дирихле-маска er0 (mode "solv") в правой части
    impose_dirichlet_rhs(rhs, bc_handler.electric_dirichlet(domain), domain);
    return rhs;
}

void SimulationEcsimCorr::solve_electric_field_from_deposited_current(Field3d& En, const Field3d& E, const Field3d& B,
                                                                      Field3d& J, const double dt) {
    RECORD_TIMER;

    const Field3d rhs = endpoint_rhs(E, B, J, dt);
    Field3d solution = field_system.restrict(E);
    const double err = solve_field(field_system.IM, field_system.restrict_rhs(rhs), solution);
    field_system.prolong(solution, rhs, En);
    LOG_STEP("  corr solver error=" << err << "\n");
}
