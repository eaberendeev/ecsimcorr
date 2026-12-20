#pragma once

#include <array>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "FieldSlices.h"
#include "particles/particle_array.h"
#include "simulation/boundary_conditions.h"

class Diagnostics;
class IDiagnosticOutput;

// Endpoint fields and particles after collision_step. Density is sampled on
// request; the deposited current retains its scheme-defined temporal level.
// Particle moments and energy spectra computed where the particles live (resident
// CUDA), so the host needs no particle snapshot for them. Density: q mpw S per storage node,
// before the density boundary condition. Second moments: the six raw moments
// per node (Field3d with six components), complete on the given planes.
struct DeviceParticleMoments {
    std::function<void(const std::string&, Field3d&)> density;
    std::function<void(const std::string&, const SliceIndices&, Field3d&)> second_moments;
    std::function<EnergySpectrum(const std::string&)> spectrum;
};

struct DiagnosticSources {
    const Domain& domain;
    const Species& species;
    const Field3d& electric;
    const Field3d& magnetic;
    const Field3d& external_electric;
    const Field3d& external_magnetic;
    const BoundaryConditionHandler& boundaries;
    ShapeType density_shape = SHAPE;
    const DeviceParticleMoments* device_moments = nullptr;
    std::optional<double> pending_dt = std::nullopt;
};

enum class TotalGridQuantity { ChargeDensity, Current };
inline constexpr std::array<const char*, 6> second_moment_names{"Prr", "Ppp", "Pzz", "Prp", "Prz", "Pzp"};

struct ProbeSample {
    // Total E/B, self E/B, prescribed E/B, in the existing probe column order.
    std::array<Vector3R, 6> fields;
    std::map<std::string, double> densities;
};

// One measurement frame: collect requests, calculate once, then expose const
// results to writers. Destroyed after output; no cache survives a step/restart.
class DiagnosticMeasurements {
   public:
    explicit DiagnosticMeasurements(DiagnosticSources sources) : sources_(sources) {
    }

    std::optional<double> pending_dt() const {
        return sources_.pending_dt;
    }

    void request_second_moment(const std::string& species, const SliceIndices& planes);
    void request_density(const std::string& species);
    // Density on these planes only; cheaper than the whole grid when nothing else needs it.
    void request_density(const std::string& species, const SliceIndices& planes);
    void request_spectrum(const std::string& species);
    void request_total(TotalGridQuantity quantity, const SliceIndices& planes);
    void request_probe(const Vector3R& point, const std::vector<std::string>& species);
    void request_particle_snapshot();
    bool requires_particle_snapshot() const;
    void calculate();

    const std::array<FieldSlices, 6>& second_moment(const std::string& species) const;
    const EnergySpectrum& spectrum(const std::string& species) const;
    const Field3d& density(const std::string& species) const;
    const FieldSlices& density_slices(const std::string& species) const;
    const FieldSlices& total(TotalGridQuantity quantity) const;
    const ProbeSample& probe(const Vector3R& point) const;

   private:
    using Point = std::array<double, 3>;
    DiagnosticSources sources_;
    bool ready_ = false;
    bool snapshot_requested_ = false;
    std::map<std::string, SliceIndices> moment_requests_;
    std::set<std::string> spectrum_requests_;
    std::set<std::string> density_requests_;
    std::map<std::string, SliceIndices> density_plane_requests_;
    std::array<SliceIndices, 2> total_requests_;
    std::map<Point, std::set<std::string>> probe_requests_;
    std::map<std::string, std::array<FieldSlices, 6>> moments_;
    std::map<std::string, EnergySpectrum> spectra_;
    std::map<std::string, Field3d> densities_;
    std::map<std::string, FieldSlices> density_slices_;
    std::array<FieldSlices, 2> totals_;
    std::map<Point, ProbeSample> probes_;
    // Charge density from the device moments, with the density condition, kept for reuse.
    const Field3d& device_density(const std::string& species);
    void require_requests_open() const;
    void require_ready() const;
};

void write_diagnostics(int timestep, const Diagnostics& values, DiagnosticSources sources,
                       const std::vector<std::unique_ptr<IDiagnosticOutput>>& outputs,
                       const std::function<void()>& synchronize_particles = {});
