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

    const auto& currentOnGrid = sort.currentOnGrid;
    const auto& domain = sort.get_domain();
    const IndexRange irange = bc_handler.active_range(domain.grid);

    // Fused <0.5*(E + En) + E_ext, J> over active range with zero temporary Field3d copies.
    double corrected_field_power = 0.0;
    const int ny = domain.size().y();
    const int nz = domain.size().z();
    const double* __restrict__ e0 = fieldE.data().data();
    const double* __restrict__ e1 = fieldEn.data().data();
    const double* __restrict__ eex = fieldE_external.data().data();
    const double* __restrict__ jptr = currentOnGrid.data().data();
    const bool has_eex = fieldE_external.capacity() == fieldE.capacity();
#pragma omp parallel for collapse(2) reduction(+ : corrected_field_power) schedule(static)
    for (int i = irange.start.x(); i < irange.end.x(); ++i) {
        for (int j = irange.start.y(); j < irange.end.y(); ++j) {
            const int base = 3 * ((i * ny + j) * nz + irange.start.z());
            const int len = 3 * (irange.end.z() - irange.start.z());
            double local_sum = 0.0;
            if (has_eex) {
#pragma omp simd reduction(+ : local_sum)
                for (int k = 0; k < len; ++k) {
                    local_sum += (0.5 * (e0[base + k] + e1[base + k]) + eex[base + k]) * jptr[base + k];
                }
            } else {
#pragma omp simd reduction(+ : local_sum)
                for (int k = 0; k < len; ++k) {
                    local_sum += 0.5 * (e0[base + k] + e1[base + k]) * jptr[base + k];
                }
            }
            corrected_field_power += local_sum;
        }
    }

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
    sort.scale_velocities(lambda);
}

Field3d SimulationEcsimCorr::endpoint_rhs(const Field3d& E, const Field3d& B, const Field3d& J, const double dt,
                                          const Field3d* precomputed_curlB) {
    RECORD_TIMER;
    const Field3d curlB_owned = precomputed_curlB ? Field3d() : (maxwell.curlB * B);
    const Field3d& curlB = precomputed_curlB ? *precomputed_curlB : curlB_owned;
    Field3d rhs = field_system.fused_endpoint_rhs(E, curlB, J, dt);
    // Единая Дирихле-маска er0 (mode "solv") в правой части
    impose_dirichlet_rhs(rhs, bc_handler.electric_dirichlet(domain), domain);
    return rhs;
}

void SimulationEcsimCorr::solve_electric_field_from_deposited_current(Field3d& En, const Field3d& E, const Field3d& B,
                                                                      const Field3d& J, const double dt) {
    RECORD_TIMER;

    const Field3d* cached = (curlB_cached_valid_ && &B == &fieldB) ? &curlB_cached_ : nullptr;
    curlB_cached_valid_ = false;
    const Field3d rhs = endpoint_rhs(E, B, J, dt, cached);
    Field3d solution = field_system.restrict(E);
    const double err = field_system.solve_maxwell(field_system.restrict_rhs(rhs), solution);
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
