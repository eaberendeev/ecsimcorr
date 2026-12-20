#pragma once

#include <map>
#include <string>

#include "Diagnostic.h"
#include "particles/species_state.h"
#include "utils/containers.h"

// endpoint_moments: per-species moments already measured at the step end, if any.
void collect_per_species_diagnostics(Diagnostics& values, const Species& species, double& kinetic_before,
                                     double& kinetic_after, double& lost_energy,
                                     const std::map<std::string, ParticleMoments>* endpoint_moments = nullptr);

// Read-only temporal levels of one completed step. Ep is the ECSIM predictor;
// prescribed fields are time independent. Species currents are prepared by the
// scheme before measuring: point current for ECSIM, path current for Corr.
struct EnergyFields {
    const Field3d& E;
    const Field3d& En;
    const Field3d& Ep;
    const Field3d& B;
    const Field3d& Bn;
    const Field3d& B_prescribed;
    const Field3d& E_external;
    const Field3d& Jp;
};

// Field energies and current power pre-reduced on the device over the active range.
struct DeviceFieldEnergies {
    double energy_e_old = 0.0;
    double energy_b_old = 0.0;
    double energy_e = 0.0;
    double energy_b = 0.0;
    double energy_b_full = 0.0;
    double external_power = 0.0;
    double current_power = 0.0;
};

void measure_field_energy_and_conservation(Diagnostics& values, const EnergyFields& fields, const IndexRange& range,
                                           double dt, double kinetic_before, double kinetic_after, double lost_energy,
                                           double injected_energy, double external_power, double damping_energy,
                                           double filtered_current_power = 0, double wall_transfer = 0,
                                           const DeviceFieldEnergies* device_energies = nullptr);

// response = L (E^n + E^{n+1}) on the field storage.
void measure_ecsim_energy(Diagnostics& values, const Species& species, const EnergyFields& fields,
                          const Field3d& response, const IndexRange& range, double dt, double damping_energy,
                          double filtered_current_power,
                          const std::map<std::string, ParticleMoments>* moments = nullptr);
// birth_field_energy: field energy brought by the birth current of wall
// secondaries, a source like their kinetic energy.
void measure_corr_energy(Diagnostics& values, const Species& species, const EnergyFields& fields,
                         const IndexRange& range, double dt, double damping_energy, double filtered_current_power,
                         double birth_field_energy = 0, double wall_transfer = 0,
                         const std::map<std::string, ParticleMoments>* moments = nullptr,
                         const DeviceFieldEnergies* device_energies = nullptr);
