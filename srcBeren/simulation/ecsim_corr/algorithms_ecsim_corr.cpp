#include <cmath>
#include <stdexcept>

#include "coupling/esirkepov.h"
#include "diagnostics/Diagnostic.h"
#include "fields/solverSLE.h"
#include "particles/particle_path.h"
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
    RECORD_TIMER;

    timer::commonTimer timerRhs("make rhs");
    Field3d rhs = E + dt * (maxwell.curlB * B - J) + field_system.M * E;
    // Единая Дирихле-маска er0 (mode "solv") в правой части
    impose_dirichlet_rhs(rhs, bc_handler.electric_dirichlet(domain), domain);
    timerRhs.finish();

    Field3d solution = field_system.restrict(E);
    const double err = solve_linear_system<BicgstabSolver<Field3d>>(field_system.IM, field_system.restrict_rhs(rhs),
                                                                    solution, solution);
    field_system.prolong(solution, rhs, En);
    LOG_STEP("  corr solver error=" << err << "\n");
}

namespace {

// End of the absorbed path of a particle that left through the wall at birth;
// false when birth is not on a wall face. Every secondary is born inside the
// domain: from_wall models put it on the crossed face (up to a rounding step),
// mirror models a part of a step inside. So the side of the face cannot tell
// them apart, the distance to it does.
bool wall_birth_path_start(const Vector3R& birth, const Domain& domain, double support_radius, Vector3R& start) {
    const Vector3R& box_min = domain.geom.box_min;
    const Vector3R& box_max = domain.geom.box_max;
    const double tolerance = 1e-9 * domain.cell_size().abs_max();
    constexpr std::array<Face, 3> lower{Face::XMIN, Face::YMIN, Face::ZMIN};
    constexpr std::array<Face, 3> upper{Face::XMAX, Face::YMAX, Face::ZMAX};
    start = birth;
    for (int axis = 0; axis < 3; ++axis) {
        if (std::abs(birth[axis] - box_min[axis]) <= tolerance) {
            extend_absorbed_path_end(lower[axis], domain, start);
            return true;
        }
        if (std::abs(birth[axis] - box_max[axis]) <= tolerance) {
            extend_absorbed_path_end(upper[axis], domain, start);
            return true;
        }
    }
    if (!domain.geom.use_cylinder)
        return false;
    const Vector3R& center = domain.geom.cyl_center;
    if (std::abs(std::hypot(birth.x() - center.x(), birth.y() - center.y()) - domain.geom.cyl_radius) > tolerance)
        return false;
    start = cylinder_absorbed_path_end(domain, birth, support_radius);
    return true;
}

}   // namespace

bool deposit_wall_birth_current(const std::unordered_map<std::string, std::vector<Particle>>& secondaries,
                                const std::unordered_map<std::string, std::unique_ptr<ParticlesArray>>& species,
                                const Domain& domain, double dt, Field3d& fieldJ) {
    RECORD_TIMER;
    constexpr ShapeFunction shape = ShapeKernel<SHAPE_CH>::weight;
    constexpr int SMAX = 4;
    bool deposited = false;
    for (const std::pair<const std::string, std::vector<Particle>>& entry : secondaries) {
        const ParticlesArray& sp = *species.at(entry.first);
        const Vector3R q = (sp.charge() * sp.mpw() / (6 * dt)) * domain.cell_size();
        for (const Particle& particle : entry.second) {
            Vector3R start;
            if (wall_birth_path_start(particle.coord, domain, shape_support_radius<shape>(), start)) {
                deposited = true;
                deposit_absorption_tail<shape, SMAX>(
                    start, particle.coord, domain, [&](const Stencil3D<SMAX>& a, const Stencil3D<SMAX>& b, bool) {
                        CurrentBuffer<SMAX> buffer;
                        buffer.zero();
                        decompose_esirkepov_current(a, b, q.x(), q.y(), q.z(), buffer);
                        flush_current_buffer(fieldJ, buffer, to_storage_index(a.origin));
                    });
            }
        }
    }
    return deposited;
}
