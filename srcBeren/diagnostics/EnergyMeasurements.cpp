#include "EnergyMeasurements.h"

#include <algorithm>
#include <vector>

#include "particles/particle_array.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"

namespace {
std::vector<const ParticlesArray*> sorted_species(const Species& species) {
    std::vector<const ParticlesArray*> list;
    list.reserve(species.size());
    for (const Species::value_type& kv : species) {
        list.push_back(kv.second.get());
    }
    std::sort(list.begin(), list.end(),
              [](const ParticlesArray* a, const ParticlesArray* b) { return a->name() < b->name(); });
    return list;
}
}   // namespace

void collect_per_species_diagnostics(Diagnostics& diagnostic, const Species& species, double& kineticEnergy,
                                     double& kineticEnergyNew, double& totalLostEnergy) {
    RECORD_TIMER;
    static const Face all_faces[] = {Face::XMIN, Face::XMAX, Face::YMIN,    Face::YMAX,
                                     Face::ZMIN, Face::ZMAX, Face::CYLINDER};
    static const char* face_names[] = {"XMIN", "XMAX", "YMIN", "YMAX", "ZMIN", "ZMAX", "CYLINDER"};
    static const BoundaryStepEvents zero_stats;
    double totalInjectEnergy = 0;
    double totalEmitEnergy = 0;

    for (const ParticlesArray* sp_ptr : sorted_species(species)) {
        const ParticlesArray& sp = *sp_ptr;
        const ParticleMoments moments = sp.diagnostic_moments();
        diagnostic.addValue(sp.name(), moments.energy());
        diagnostic.addValue(sp.name() + "Particles", static_cast<double>(moments.count));
        diagnostic.addValue(sp.name() + "Inject", sp.step_state.injection_energy);
        diagnostic.addValue(sp.name() + "Z", moments.kinetic.z());
        diagnostic.addValue(sp.name() + "XY", moments.kinetic.x() + moments.kinetic.y());
        kineticEnergy += sp.step_state.kinetic_energy_before_step;
        kineticEnergyNew += diagnostic.values[sp.name()];
        totalInjectEnergy += sp.step_state.injection_energy;

        diagnostic.addBoundary(sp.name() + "_InjectE", sp.step_state.injection_energy);
        diagnostic.addBoundary(sp.name() + "_InjectN", static_cast<double>(sp.step_state.injection_count));

        double sp_lost_energy = 0;
        for (int fi = 0; fi < 7; ++fi) {
            Face f = all_faces[fi];
            const std::unordered_map<Face, BoundaryStepEvents>::const_iterator it = sp.step_state.boundary.find(f);
            const BoundaryStepEvents& s = (it != sp.step_state.boundary.end()) ? it->second : zero_stats;
            std::string prefix = sp.name() + "_" + face_names[fi];
            diagnostic.addBoundary(prefix + "LostE", s.lost_energy);
            diagnostic.addBoundary(prefix + "LostN", static_cast<double>(s.lost_count));
            diagnostic.addBoundary(prefix + "ReflN", static_cast<double>(s.reflected_count));
            diagnostic.addBoundary(prefix + "EmitE", s.emitted_energy);
            diagnostic.addBoundary(prefix + "EmitN", static_cast<double>(s.emitted_count));
            sp_lost_energy += s.lost_energy;
            totalEmitEnergy += s.emitted_energy;
        }
        totalLostEnergy += sp_lost_energy;
    }
    diagnostic.addValue("totalInjectEnergy", totalInjectEnergy);
    diagnostic.addValue("totalEmitEnergy", totalEmitEnergy);
}

namespace {
double measure_field_energy_and_conservation_impl(Diagnostics& diagnostic, const EnergyFields& fields,
                                                  const IndexRange& irange, double dt, double kineticEnergy,
                                                  double kineticEnergyNew, double totalLostEnergy,
                                                  double totalInjectEnergy, double external_field_power,
                                                  double dampingEnergy, double filtered_current_power) {
    RECORD_TIMER;
    diagnostic.addValue("totalLostEnergy", totalLostEnergy);
    diagnostic.addValue("energyDamping", dampingEnergy);

    // In code units, field energy is 1/2 sum_active |F|^2; irange excludes ghost copies.
    // Batch all five owned-box field norms into a single MPI_Allreduce.
    double sums[5] = {
        dot_product_sum_local(fields.En, fields.En, irange),
        dot_product_sum_local(fields.Bn, fields.Bn, irange),
        sum_squared_norm_sum_local(fields.Bn, fields.B_prescribed, irange),
        dot_product_sum_local(fields.E, fields.E, irange),
        dot_product_sum_local(fields.B, fields.B, irange),
    };
    Mpi::allreduce(sums, 5, Mpi::Op::Sum);

    const double energyFieldE = 0.5 * sums[0];
    const double energyFieldB = 0.5 * sums[1];
    const double energyFieldBFull = 0.5 * sums[2];
    const double energyFieldEold = 0.5 * sums[3];
    const double energyFieldBold = 0.5 * sums[4];
    diagnostic.addValue("energyFieldE", energyFieldE);
    diagnostic.addValue("energyFieldB", energyFieldB);
    diagnostic.addValue("energyFieldBFull", energyFieldBFull);

    const double energyFieldDifference = energyFieldB + energyFieldE - energyFieldBold - energyFieldEold;
    // emitted (secondary) particles are an external source, like injection
    const double totalEmitEnergy = diagnostic.values["totalEmitEnergy"];

    // filtered_current_power_ = <E0, J_raw>, где J_raw — fields.Jp ДО apply_to_fields(CURRENT).
    // Ebar равно E0 только на кольце и нулю на остальном замаскированном слое,
    // а J_solver там равен нулю, поэтому это дискретная работа отфильтрованного
    // граничного тока dt*<Ebar, J_raw - J_solver>. Это НЕ физическая мощность
    // порта/Poynting и не параметр для подгонки баланса.
    const double rawResidual = kineticEnergyNew - kineticEnergy - totalInjectEnergy - totalEmitEnergy +
                               energyFieldDifference - dt * external_field_power + totalLostEnergy;
    const double discreteResidual = rawResidual - dt * filtered_current_power;
    diagnostic.addValue("energyConserve", std::abs(discreteResidual));
    diagnostic.addValue("energyResidualRaw", rawResidual);
    diagnostic.addValue("energyResidualDiscrete", discreteResidual);
    return energyFieldDifference;
}
}   // namespace

void measure_field_energy_and_conservation(Diagnostics& diagnostic, const EnergyFields& fields,
                                           const IndexRange& irange, double dt, double kineticEnergy,
                                           double kineticEnergyNew, double totalLostEnergy, double totalInjectEnergy,
                                           double external_field_power, double dampingEnergy,
                                           double filtered_current_power) {
    measure_field_energy_and_conservation_impl(diagnostic, fields, irange, dt, kineticEnergy, kineticEnergyNew,
                                               totalLostEnergy, totalInjectEnergy, external_field_power, dampingEnergy,
                                               filtered_current_power);
}

void measure_ecsim_energy(Diagnostics& diagnostic, const Species& species, const EnergyFields& fields,
                          const Field3d& response, const IndexRange& irange, double dt, double damping_energy,
                          double filtered_current_power) {
    RECORD_TIMER;
    double kineticEnergy = 0;
    double kineticEnergyNew = 0;
    double external_field_power = 0;
    double particle_current_power = 0;
    double totalLostEnergy = 0;

    collect_per_species_diagnostics(diagnostic, species, kineticEnergy, kineticEnergyNew, totalLostEnergy);

    for (const ParticlesArray* sp_ptr : sorted_species(species)) {
        const ParticlesArray& sp = *sp_ptr;
        external_field_power += dot_product_sum(fields.E_external, sp.currentOnGrid, irange);
        particle_current_power += dot_product_sum(fields.Ep, sp.currentOnGrid, irange);
    }

    const double energyFieldDifference = measure_field_energy_and_conservation_impl(
        diagnostic, fields, irange, dt, kineticEnergy, kineticEnergyNew, totalLostEnergy,
        diagnostic.values["totalInjectEnergy"], external_field_power, damping_energy, filtered_current_power);

    const Field3d response_current = fields.Jp + (1.0 / dt) * response;
    double response_current_power = dot_product_sum(fields.Ep, response_current, irange);

    diagnostic.addValue("deltaKinetic", kineticEnergyNew - kineticEnergy);
    diagnostic.addValue("deltaField", energyFieldDifference);
    diagnostic.addValue("JePredWork", dt * response_current_power);
    diagnostic.addValue("JeRealWork", dt * particle_current_power);
    diagnostic.addValue("JeExWork", dt * external_field_power);
    diagnostic.addValue("energyRemovedJWork", dt * filtered_current_power);
}

void measure_corr_energy(Diagnostics& diagnostic, const Species& species, const EnergyFields& fields,
                         const IndexRange& irange, double dt, double damping_energy, double filtered_current_power,
                         double birth_field_energy) {
    RECORD_TIMER;
    double kineticEnergy = 0;
    double kineticEnergyNew = 0;
    double external_field_power = 0;
    double particle_current_power = 0;
    double totalLostEnergy = 0;

    collect_per_species_diagnostics(diagnostic, species, kineticEnergy, kineticEnergyNew, totalLostEnergy);

    for (const ParticlesArray* sp_ptr : sorted_species(species)) {
        const ParticlesArray& sp = *sp_ptr;
        external_field_power += dot_product_sum(fields.E_external, sp.currentOnGrid, irange);
        particle_current_power += midpoint_dot_product_sum(fields.E, fields.En, sp.currentOnGrid, irange);
    }

    diagnostic.addValue("energyBirthField", birth_field_energy);
    const double energyFieldDifference = measure_field_energy_and_conservation_impl(
        diagnostic, fields, irange, dt, kineticEnergy, kineticEnergyNew, totalLostEnergy,
        diagnostic.values["totalInjectEnergy"] + birth_field_energy, external_field_power, damping_energy,
        filtered_current_power);

    diagnostic.addValue("deltaKinetic", kineticEnergyNew - kineticEnergy);
    diagnostic.addValue("deltaField", energyFieldDifference);
    diagnostic.addValue("JeCorrWork", dt * particle_current_power);
    diagnostic.addValue("JeExWork", dt * external_field_power);
    diagnostic.addValue("energyRemovedJWork", dt * filtered_current_power);
}
