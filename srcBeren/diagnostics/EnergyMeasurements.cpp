#include "EnergyMeasurements.h"

#include "particles/particle_array.h"
#include "runtime/profiler.h"

void collect_per_species_diagnostics(Diagnostics& diagnostic, const Species& species, double& kineticEnergy,
                                     double& kineticEnergyNew, double& totalLostEnergy) {
    RECORD_TIMER;
    static const Face all_faces[] = {Face::XMIN, Face::XMAX, Face::YMIN,    Face::YMAX,
                                     Face::ZMIN, Face::ZMAX, Face::CYLINDER};
    static const char* face_names[] = {"XMIN", "XMAX", "YMIN", "YMAX", "ZMIN", "ZMAX", "CYLINDER"};
    static const BoundaryStepEvents zero_stats;
    double totalInjectEnergy = 0;
    double totalEmitEnergy = 0;

    for (const Species::value_type& kv : species) {
        const ParticlesArray& sp = *kv.second;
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

void measure_field_energy_and_conservation(Diagnostics& diagnostic, const EnergyFields& fields,
                                           const IndexRange& irange, double dt, double kineticEnergy,
                                           double kineticEnergyNew, double totalLostEnergy, double totalInjectEnergy,
                                           double external_field_power, double dampingEnergy,
                                           double filtered_current_power) {
    RECORD_TIMER;
    diagnostic.addValue("totalLostEnergy", totalLostEnergy);
    diagnostic.addValue("energyDamping", dampingEnergy);
    // In code units, field energy is 1/2 sum_active |F|^2; irange excludes ghost copies.
    diagnostic.addValue("energyFieldE", 0.5 * dot_product_sum(fields.En, fields.En, irange));
    diagnostic.addValue("energyFieldB", 0.5 * dot_product_sum(fields.Bn, fields.Bn, irange));
    // Distributed |Bn + B_prescribed|^2 with zero temporary Field3d allocation.
    double bfull_sq = 0.0;
    {
        Vector3I b = irange.start;
        Vector3I e = irange.end;
        const bool distributed = Mpi::num_procs() > 1;
        if (distributed) {
            const Mpi::DomainDecomp decomp(fields.Bn.sizes());
            for (int a = 0; a < 3; ++a) {
                b[a] = std::max(b[a], decomp.local_begin[a]);
                e[a] = std::min(e[a], decomp.local_end[a]);
            }
        }
        if (b.x() < e.x() && b.y() < e.y() && b.z() < e.z()) {
            const int ny = fields.Bn.sizes().y();
            const int nz = fields.Bn.sizes().z();
            const int zlen = 3 * (e.z() - b.z());
            const double* __restrict__ bn = fields.Bn.data().data();
            const double* __restrict__ bp = fields.B_prescribed.data().data();
#pragma omp parallel for collapse(2) reduction(+ : bfull_sq) schedule(static)
            for (int i = b.x(); i < e.x(); ++i) {
                for (int j = b.y(); j < e.y(); ++j) {
                    const int base = 3 * ((i * ny + j) * nz + b.z());
                    double s = 0.0;
#pragma omp simd reduction(+ : s)
                    for (int k = 0; k < zlen; ++k) {
                        const double v = bn[base + k] + bp[base + k];
                        s += v * v;
                    }
                    bfull_sq += s;
                }
            }
        }
        if (distributed) {
            Mpi::allreduce_sum(bfull_sq);
        }
    }
    diagnostic.addValue("energyFieldBFull", 0.5 * bfull_sq);
    double energyFieldEold = 0.5 * dot_product_sum(fields.E, fields.E, irange);
    double energyFieldBold = 0.5 * dot_product_sum(fields.B, fields.B, irange);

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
    const double discreteResidual = rawResidual - dt * filtered_current_power;
    diagnostic.addValue("energyConserve", std::abs(discreteResidual));
    diagnostic.addValue("energyResidualRaw", rawResidual);
    diagnostic.addValue("energyResidualDiscrete", discreteResidual);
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

    for (const Species::value_type& kv : species) {
        const ParticlesArray& sp = *kv.second;
        external_field_power += dot_product_sum(fields.E_external, sp.currentOnGrid, irange);
        particle_current_power += dot_product_sum(fields.Ep, sp.currentOnGrid, irange);
    }

    measure_field_energy_and_conservation(diagnostic, fields, irange, dt, kineticEnergy, kineticEnergyNew,
                                          totalLostEnergy, diagnostic.values["totalInjectEnergy"], external_field_power,
                                          damping_energy, filtered_current_power);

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
                         double birth_field_energy) {
    RECORD_TIMER;
    double kineticEnergy = 0;
    double kineticEnergyNew = 0;
    double external_field_power = 0;
    double particle_current_power = 0;
    double totalLostEnergy = 0;

    collect_per_species_diagnostics(diagnostic, species, kineticEnergy, kineticEnergyNew, totalLostEnergy);

    Vector3I b = irange.start;
    Vector3I e = irange.end;
    const bool distributed = Mpi::num_procs() > 1;
    if (distributed) {
        const Mpi::DomainDecomp decomp(fields.E.sizes());
        for (int a = 0; a < 3; ++a) {
            b[a] = std::max(b[a], decomp.local_begin[a]);
            e[a] = std::min(e[a], decomp.local_end[a]);
        }
    }
    const int ny = fields.E.sizes().y();
    const int nz = fields.E.sizes().z();
    const int zlen = (b.z() < e.z()) ? 3 * (e.z() - b.z()) : 0;
    const double* __restrict__ e0 = fields.E.data().data();
    const double* __restrict__ e1 = fields.En.data().data();

    for (const Species::value_type& kv : species) {
        const ParticlesArray& sp = *kv.second;
        external_field_power += dot_product_sum(fields.E_external, sp.currentOnGrid, irange);
        double pcp = 0.0;
        if (b.x() < e.x() && b.y() < e.y() && zlen > 0) {
            const double* __restrict__ jp = sp.currentOnGrid.data().data();
#pragma omp parallel for collapse(2) reduction(+ : pcp) schedule(static)
            for (int i = b.x(); i < e.x(); ++i) {
                for (int j = b.y(); j < e.y(); ++j) {
                    const int base = 3 * ((i * ny + j) * nz + b.z());
                    double s = 0.0;
#pragma omp simd reduction(+ : s)
                    for (int k = 0; k < zlen; ++k) {
                        s += 0.5 * (e0[base + k] + e1[base + k]) * jp[base + k];
                    }
                    pcp += s;
                }
            }
        }
        if (distributed) {
            Mpi::allreduce_sum(pcp);
        }
        particle_current_power += pcp;
    }

    diagnostic.addValue("energyBirthField", birth_field_energy);
    measure_field_energy_and_conservation(diagnostic, fields, irange, dt, kineticEnergy, kineticEnergyNew,
                                          totalLostEnergy, diagnostic.values["totalInjectEnergy"] + birth_field_energy,
                                          external_field_power, damping_energy, filtered_current_power);

    double energyFieldDifference = diagnostic.values["energyFieldB"] + diagnostic.values["energyFieldE"] -
                                   0.5 * dot_product_sum(fields.E, fields.E, irange) -
                                   0.5 * dot_product_sum(fields.B, fields.B, irange);

    diagnostic.addValue("deltaKinetic", kineticEnergyNew - kineticEnergy);
    diagnostic.addValue("deltaField", energyFieldDifference);
    diagnostic.addValue("JeCorrWork", dt * particle_current_power);
    diagnostic.addValue("JeExWork", dt * external_field_power);
    diagnostic.addValue("energyRemovedJWork", dt * filtered_current_power);
}
