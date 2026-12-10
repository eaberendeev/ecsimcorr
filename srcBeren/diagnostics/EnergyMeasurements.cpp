#include "EnergyMeasurements.h"

#include "particles/particle_array.h"
#include "runtime/profiler.h"

namespace {
void collect_per_species_diagnostics(Diagnostics& diagnostic, const Species& species, double& kineticEnergy,
                                     double& kineticEnergyNew, double& totalLostEnergy,
                                     const std::map<std::string, ParticleMoments>* endpoint_moments) {
    RECORD_TIMER;
    static const Face all_faces[] = {Face::XMIN, Face::XMAX, Face::YMIN,    Face::YMAX,
                                     Face::ZMIN, Face::ZMAX, Face::CYLINDER};
    static const char* face_names[] = {"XMIN", "XMAX", "YMIN", "YMAX", "ZMIN", "ZMAX", "CYLINDER"};
    static const BoundaryStepEvents zero_stats;
    double totalInjectEnergy = 0;
    double totalEmitEnergy = 0;

    for (const Species::value_type& kv : species) {
        const ParticlesArray& sp = *kv.second;
        const ParticleMoments moments = endpoint_moments != nullptr ? endpoint_moments->at(kv.first)
                                                                    : sp.diagnostic_moments();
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

}   // namespace

void measure_field_energy_and_conservation(Diagnostics& diagnostic, const EnergyFields& fields,
                                           const IndexRange& irange, double dt, double kineticEnergy,
                                           double kineticEnergyNew, double totalLostEnergy, double totalInjectEnergy,
                                           double external_field_power, double dampingEnergy,
                                           double filtered_current_power, double wall_transfer,
                                           const DeviceFieldEnergies* device_energies) {
    RECORD_TIMER;
    diagnostic.addValue("totalLostEnergy", totalLostEnergy);
    diagnostic.addValue("energyDamping", dampingEnergy);
    double energyFieldEold = 0.0;
    double energyFieldBold = 0.0;
    if (device_energies != nullptr) {
        diagnostic.addValue("energyFieldE", device_energies->energy_e);
        diagnostic.addValue("energyFieldB", device_energies->energy_b);
        diagnostic.addValue("energyFieldBFull", device_energies->energy_b_full);
        energyFieldEold = device_energies->energy_e_old;
        energyFieldBold = device_energies->energy_b_old;
    } else {
        // In code units, field energy is 1/2 sum_active |F|^2; irange excludes ghost copies.
        diagnostic.addValue("energyFieldE", 0.5 * dot_product_sum(fields.En, fields.En, irange));
        diagnostic.addValue("energyFieldB", 0.5 * dot_product_sum(fields.Bn, fields.Bn, irange));
        const Field3d total_magnetic = fields.Bn + fields.B_prescribed;
        diagnostic.addValue("energyFieldBFull", 0.5 * dot_product_sum(total_magnetic, total_magnetic, irange));
        energyFieldEold = 0.5 * dot_product_sum(fields.E, fields.E, irange);
        energyFieldBold = 0.5 * dot_product_sum(fields.B, fields.B, irange);
    }

    double energyFieldDifference =
        diagnostic.values["energyFieldB"] + diagnostic.values["energyFieldE"] - energyFieldBold - energyFieldEold;
    // emitted (secondary) particles are an external source, like injection
    double totalEmitEnergy = diagnostic.values["totalEmitEnergy"];

    // filtered_current_power_ = <E0, J_raw>, где J_raw — fields.Jp ДО apply_to_fields(CURRENT).
    // Ebar равно E0 только на кольце и нулю на остальном замаскированном слое,
    // а J_solver там равен нулю, поэтому это дискретная работа отфильтрованного
    // граничного тока dt*<Ebar, J_raw - J_solver>. Это НЕ физическая мощность
    // порта/Poynting и не параметр для подгонки баланса.
    const double rawResidual = kineticEnergyNew - kineticEnergy - totalInjectEnergy - totalEmitEnergy +
                               energyFieldDifference - dt * external_field_power + totalLostEnergy;
    // The field also supplies the signed work of the post-impact charge transfer.
    const double discreteResidual = rawResidual - dt * filtered_current_power + wall_transfer;
    diagnostic.addValue("energyConserve", std::abs(discreteResidual));
    diagnostic.addValue("energyResidualRaw", rawResidual);
    diagnostic.addValue("energyResidualDiscrete", discreteResidual);
}

void measure_ecsim_energy(Diagnostics& diagnostic, const Species& species, const EnergyFields& fields,
                          const Field3d& response, const IndexRange& irange, double dt, double damping_energy,
                          double filtered_current_power, const std::map<std::string, ParticleMoments>* moments) {
    RECORD_TIMER;
    double kineticEnergy = 0;
    double kineticEnergyNew = 0;
    double external_field_power = 0;
    double particle_current_power = 0;
    double totalLostEnergy = 0;

    collect_per_species_diagnostics(diagnostic, species, kineticEnergy, kineticEnergyNew, totalLostEnergy, moments);

    for (const Species::value_type& kv : species) {
        const ParticlesArray& sp = *kv.second;
        external_field_power += dot_product_sum(fields.E_external, sp.currentOnGrid, irange);
        particle_current_power += dot_product_sum(fields.Ep, sp.currentOnGrid, irange);
    }

    measure_field_energy_and_conservation(diagnostic, fields, irange, dt, kineticEnergy, kineticEnergyNew,
                                          totalLostEnergy, diagnostic.values["totalInjectEnergy"], external_field_power,
                                          damping_energy, filtered_current_power, 0);

    const Field3d response_current = fields.Jp + (1.0 / dt) * response;
    double response_current_power = dot_product_sum(fields.Ep, response_current, irange);
    double energyFieldDifference = diagnostic.values["energyFieldB"] + diagnostic.values["energyFieldE"] -
                                   0.5 * dot_product_sum(fields.E, fields.E, irange) -
                                   0.5 * dot_product_sum(fields.B, fields.B, irange);

    diagnostic.addValue("deltaKinetic", kineticEnergyNew - kineticEnergy);
    diagnostic.addValue("deltaField", energyFieldDifference);
    diagnostic.addValue("JePredWork", dt * response_current_power);
    diagnostic.addValue("JeRealWork", dt * particle_current_power);
    diagnostic.addValue("JeExWork", dt * external_field_power);
    diagnostic.addValue("energyRemovedJWork", dt * filtered_current_power);
}

void measure_corr_energy(Diagnostics& diagnostic, const Species& species, const EnergyFields& fields,
                         const IndexRange& irange, double dt, double damping_energy, double filtered_current_power,
                         double birth_field_energy, double wall_transfer,
                         const std::map<std::string, ParticleMoments>* moments,
                         const DeviceFieldEnergies* device_energies) {
    RECORD_TIMER;
    double kineticEnergy = 0;
    double kineticEnergyNew = 0;
    double external_field_power = 0;
    double particle_current_power = 0;
    double totalLostEnergy = 0;

    collect_per_species_diagnostics(diagnostic, species, kineticEnergy, kineticEnergyNew, totalLostEnergy, moments);

    if (device_energies != nullptr) {
        external_field_power = device_energies->external_power;
        particle_current_power = device_energies->current_power;
    } else {
        const Field3d fieldEn12 = 0.5 * (fields.E + fields.En);
        for (const Species::value_type& kv : species) {
            const ParticlesArray& sp = *kv.second;
            external_field_power += dot_product_sum(fields.E_external, sp.currentOnGrid, irange);
            particle_current_power += dot_product_sum(fieldEn12, sp.currentOnGrid, irange);
        }
    }

    diagnostic.addValue("energyBirthField", birth_field_energy);
    measure_field_energy_and_conservation(diagnostic, fields, irange, dt, kineticEnergy, kineticEnergyNew,
                                          totalLostEnergy, diagnostic.values["totalInjectEnergy"] + birth_field_energy,
                                          external_field_power, damping_energy, filtered_current_power, wall_transfer,
                                          device_energies);

    const double old_field_energy = device_energies != nullptr
                                        ? device_energies->energy_e_old + device_energies->energy_b_old
                                        : 0.5 * dot_product_sum(fields.E, fields.E, irange) +
                                              0.5 * dot_product_sum(fields.B, fields.B, irange);
    const double energyFieldDifference =
        diagnostic.values["energyFieldB"] + diagnostic.values["energyFieldE"] - old_field_energy;

    diagnostic.addValue("deltaKinetic", kineticEnergyNew - kineticEnergy);
    diagnostic.addValue("deltaField", energyFieldDifference);
    diagnostic.addValue("JeCorrWork", dt * particle_current_power);
    diagnostic.addValue("JeExWork", dt * external_field_power);
    diagnostic.addValue("energyRemovedJWork", dt * filtered_current_power);
    diagnostic.addValue("energyWallTransfer", wall_transfer);
}
