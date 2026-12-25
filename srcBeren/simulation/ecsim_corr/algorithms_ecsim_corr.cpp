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

    // Fused <0.5*(E + En) + E_ext, J> over owned [lo, hi) ∩ active_range (zero temporaries).
    double corrected_field_power = 0.0;
    const IndexRange sub = owned_subbox(domain.size(), irange);
    const Vector3I b = sub.start;
    const Vector3I e = sub.end;
    if (b.x() < e.x() && b.y() < e.y() && b.z() < e.z()) {
        const double* __restrict__ e0 = fieldE.data().data();
        const double* __restrict__ e1 = fieldEn.data().data();
        const double* __restrict__ eex = fieldE_external.data().data();
        const double* __restrict__ jptr = currentOnGrid.data().data();
        const bool has_eex = has_external_E_ && (fieldE_external.capacity() == fieldE.capacity());
        const int len = 3 * (e.z() - b.z());
#pragma omp parallel for collapse(2) reduction(+ : corrected_field_power) schedule(static)
        for (int i = b.x(); i < e.x(); ++i) {
            for (int j = b.y(); j < e.y(); ++j) {
                const int e0_off = fieldE.local_flat_index(i, j, b.z(), 0);
                const int e1_off = fieldEn.local_flat_index(i, j, b.z(), 0);
                const int j_off = currentOnGrid.local_flat_index(i, j, b.z(), 0);
                double local_sum = 0.0;
                if (has_eex) {
                    const int ex_off = fieldE_external.local_flat_index(i, j, b.z(), 0);
#pragma omp simd reduction(+ : local_sum)
                    for (int k = 0; k < len; ++k) {
                        local_sum += (0.5 * (e0[e0_off + k] + e1[e1_off + k]) + eex[ex_off + k]) * jptr[j_off + k];
                    }
                } else {
#pragma omp simd reduction(+ : local_sum)
                    for (int k = 0; k < len; ++k) {
                        local_sum += 0.5 * (e0[e0_off + k] + e1[e1_off + k]) * jptr[j_off + k];
                    }
                }
                corrected_field_power += local_sum;
            }
        }
    }
    Mpi::allreduce_sum(corrected_field_power);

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
    if (rhs_scratch_.capacity() != E.capacity() || rhs_scratch_.origin() != E.origin()) {
        field_system.allocate_field(rhs_scratch_, E.nd());
    }
    if (cached) {
        field_system.fused_endpoint_rhs_into(E, *cached, J, dt, rhs_scratch_);
    } else {
        Field3d curlB_tmp;
        field_system.allocate_field(curlB_tmp, B.nd());
        Field3d unused_rhs;
        field_system.allocate_field(unused_rhs, E.nd());
        field_system.fused_predictor_rhs(E, B, J, dt, curlB_tmp, unused_rhs);
        field_system.fused_endpoint_rhs_into(E, curlB_tmp, J, dt, rhs_scratch_);
    }
    impose_dirichlet_rhs(rhs_scratch_, bc_handler.electric_dirichlet(domain), domain);
    if (field_system.has_fixed_columns()) {
        field_system.exchange_halo(rhs_scratch_);
    }
    const Field3d rhs_local = field_system.restrict_rhs_local(rhs_scratch_);
    Field3d solution = field_system.restrict_local(E);
    const double err = field_system.solve_maxwell(rhs_local, solution, /*local_vectors=*/true);
    field_system.prolong_local(solution, rhs_scratch_, En);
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
