#include <cmath>
#include <stdexcept>

#include "coupling/esirkepov.h"
#include "diagnostics/Diagnostic.h"
#include "fields/solverSLE.h"
#include "particles/particle_path.h"
#include "runtime/log_macros.h"
#include "simulation_ecsim_corr.h"

double SimulationEcsimCorr::velocity_scale(const ParticlesArray& sort, double dt, double predictor_power,
                                           std::optional<double> kinetic) const {
    RECORD_TIMER;
    if (sort.is_neutral()) {
        return 1.0;
    }

    const Field3d fieldEp_corr_full = 0.5 * (fieldE + fieldEn) + fieldE_external;

    const auto& currentOnGrid = sort.currentOnGrid;
    const auto& domain = sort.get_domain();

    const IndexRange irange = bc_handler.active_range(domain.grid);

    const double corrected_field_power = dot_product_sum(fieldEp_corr_full, currentOnGrid, irange);

    const double energyK = kinetic ? *kinetic : sort.get_kinetic_energy();
    if (energyK <= 0.0) {
        return 1.0;
    }
    // K' is the kinetic energy after the Boris predictor, including particles
    // whose saved wall fate has not yet been applied. Both P values are powers
    // in code energy/time units: P_corr = <(E^n+E^{n+1})/2 + E_ext, J_Esirkepov>,
    // P_pred = sum(q*mpw*(v^n+v')/2 . E_predictor). Scaling v' by lambda gives
    // K_scaled = K' + dt*(P_corr-P_pred), hence lambda^2 = 1+dt*(P_corr-P_pred)/K'.
    // This is the discrete scheme correction; no port-work term is added.
    const double lambda = std::sqrt(1 + dt * (corrected_field_power - predictor_power) / energyK);
    if (!std::isfinite(lambda) || lambda <= 0.0) {
        throw std::runtime_error("Invalid velocity correction factor for " + sort.name() +
                                 ": lambda=" + std::to_string(lambda));
    }

    LOG_STEP("  lambda " << sort.name() << "=" << lambda << "\n");

    return lambda;
}

void SimulationEcsimCorr::rescale_velocities_for_energy_balance(ParticlesArray& sort, const double dt,
                                                                double predictor_power, std::optional<double> kinetic) {
    RECORD_TIMER;
    const double lambda = velocity_scale(sort, dt, predictor_power, kinetic);
    if (lambda == 1.0) {
        return;
    }
    int64_t totalParticles = 0;
    timer::FlatTimer timerWrap("OMP section wrap");
    auto& allCells = sort.cells();
#pragma omp parallel reduction(+ : totalParticles)
    {
        timer::FlatTimer timerOMP("OMP section", allCells.local_size());
#pragma omp for schedule(dynamic, 256)
        for (int pk = 0; pk < allCells.local_size(); ++pk) {
            std::vector<Particle>& currVec = allCells.data()[pk];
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

Field3d SimulationEcsimCorr::endpoint_rhs(const Field3d& E, const Field3d& B, const Field3d& J, const double dt) {
    RECORD_TIMER;
    Field3d rhs = E + dt * (maxwell.curlB * B - J) + field_system.M * E;
    // Единая Дирихле-маска er0 (mode "solv") в правой части
    impose_dirichlet_rhs(rhs, bc_handler.electric_dirichlet(domain), domain);
    return rhs;
}

void SimulationEcsimCorr::solve_electric_field_from_deposited_current(Field3d& En, const Field3d& E, const Field3d& B,
                                                                      const Field3d& J, const double dt) {
    RECORD_TIMER;

    const Field3d rhs = endpoint_rhs(E, B, J, dt);
    Field3d solution = field_system.restrict(E);
    const double err = solve_field_system(field_system.IM, field_system.restrict_rhs(rhs), solution, {},
                                          &endpoint_layout_);
    field_system.prolong(solution, rhs, En);
    LOG_STEP("  corr solver error=" << err << "\n");
}

bool has_wall_births(const std::unordered_map<std::string, std::vector<EmittedParticle>>& secondaries) {
    for (const std::pair<const std::string, std::vector<EmittedParticle>>& entry : secondaries) {
        for (const EmittedParticle& born : entry.second) {
            if (born.birth_face != Face::UNAVAILABLE) {
                return true;
            }
        }
    }
    return false;
}

void deposit_wall_birth_current(const std::unordered_map<std::string, std::vector<EmittedParticle>>& secondaries,
                                const std::unordered_map<std::string, std::unique_ptr<ParticlesArray>>& species,
                                const Domain& domain, double dt, Field3d& fieldJ) {
    RECORD_TIMER;
    constexpr ShapeFunction shape = ShapeKernel<SHAPE_CH>::weight;
    constexpr int SMAX = 4;
    for (const std::pair<const std::string, std::vector<EmittedParticle>>& entry : secondaries) {
        const ParticlesArray& sp = *species.at(entry.first);
        const Vector3R q = (sp.charge() * sp.mpw() / (6 * dt)) * domain.cell_size();
        for (const EmittedParticle& born : entry.second) {
            if (born.birth_face != Face::UNAVAILABLE) {
                // The absorbed path of the birth face, run backwards: from beyond
                // the wall to the birth point.
                const Vector3R& birth = born.particle.coord;
                Vector3R start = birth;
                if (born.birth_face == Face::CYLINDER) {
                    start = cylinder_absorbed_path_end(domain, birth, shape_support_radius<shape>());
                } else {
                    snap_path_end_to_plane(born.birth_face, domain, start);
                    extend_absorbed_path_end(born.birth_face, domain, start);
                }
                deposit_absorption_tail<shape, SMAX>(
                    start, birth, domain, [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool) {
                        CurrentBuffer<SMAX> buffer;
                        buffer.zero();
                        decompose_esirkepov_current(a, b, q.x(), q.y(), q.z(), buffer);
                        flush_current_buffer(fieldJ, buffer, to_storage_index(a.origin));
                    });
            }
        }
    }
}
