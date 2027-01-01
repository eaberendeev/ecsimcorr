#ifndef PARTICLES_ARRAY_H_
#define PARTICLES_ARRAY_H_
#include <assert.h>

#include <functional>
#include <memory>
#include <string>
#include <unordered_map>

#include "Particle.h"
#include "grid/domain.h"
#include "include/config.h"
#include "nlohmann/json.hpp"
#include "particle_bin.h"
#include "species_state.h"
#include "utils/containers.h"

class ParticlesArray {
   public:
    ParticlesArray(const nlohmann::json& config, const Domain& domain);
    ParticlesArray(const nlohmann::json& config, const Domain&& domain) = delete;
    ParticlesArray(ParticlesArray&& other) = default;
    ParticlesArray(const ParticlesArray& other) = delete;
    virtual ~ParticlesArray() = default;

    ParticleBin& operator()(int i) {
        return cells_(i);
    }

    const ParticleBin& operator()(int i) const {
        return cells_(i);
    }

    ParticleBin& operator()(int i, int j, int k) {
        return cells_(i, j, k);
    }

    const ParticleBin& operator()(int i, int j, int k) const {
        return cells_(i, j, k);
    }

    void add_particle(const Particle& particle);
    void add_particles(const std::vector<Particle>& particles);
    // *_collective: every MPI rank must call, even with nothing to send.
    // Sends particles that add_particle() postponed because another rank owns them.
    void flush_pending_collective();
    // Reads a restart batch; includes local records in the exchange to keep rank order.
    void restore_collective(const std::vector<Particle>& batch);
    // Places particles on their owners and clears the input vector.
    void distribute_collective(std::vector<Particle>& particles);
    void reduce_step_state();
    // Scale all particle velocities in-place (SoA SIMD over velocity planes only).
    void scale_velocities(double scale);
    // Two ways particles change cells:
    //  * update_cells (ECSIM): after move(), scans all bins, at most one cell away;
    //  * migrate_collective (symplectic): the pusher has already removed leavers
    //    from their bins into per-thread lists; any distance is allowed.
    // Drift and boundary handling must already have placed particles in their
    // current or neighboring cell. Insertion/removal invalidate boundary snapshots.
    void update_cells(const Domain& domain);
    void migrate_collective(const std::vector<std::vector<Particle>>& by_thread);

    const std::string& name() const noexcept {
        return parameters_.name;
    }

    bool is_neutral() const noexcept {
        return charge() == 0 || name() == "Neutrals";
    }

    bool contains(int i, int j, int k) const {
        return cells_.contains(i, j, k);
    }

    bool contains(int ix) const {
        return cells_.contains(ix);
    }

    const SpeciesParameters& parameters() const noexcept {
        return parameters_;
    }

    double charge() const noexcept {
        return parameters_.charge;
    }

    double density() const noexcept {
        return parameters_.density;
    }

    int particles_per_cell() const noexcept {
        return parameters_.particles_per_cell;
    }

    CellArray<ParticleBin>& cells() {
        return cells_;
    }

    const CellArray<ParticleBin>& cells() const {
        return cells_;
    }

    void swap_and_pop_particle(int ix, int iy, int iz, int index) {
        swap_and_pop_particle(domain_.sind(ix, iy, iz), index);
    }

    void swap_and_pop_particle(int cell, int index) {
        cells_(cell).swap_and_pop(index);
    }

    double mass() const {
        return parameters_.mass;
    }

    double mpw() const {
        return parameters_.macro_weight;
    }

    int64_t size() const {
        return cells_.size();
    }

    ParticleMoments diagnostic_moments() const;
    double get_kinetic_energy() const;
    Vector3R get_kinetic_energy_component() const;
    double get_kinetic_energy(int dim) const;
    double get_kinetic_energy(int dim1, int dim2) const;

    double get_inject_energy() const {
        return step_state.injection_energy;
    }

    void move(double dt);
    void begin_step();

    EnergySpectrum calculate_energy_spectrum() const;

    int64_t get_total_num_of_particles() const {
        int64_t count = 0;
#pragma omp parallel for schedule(dynamic, omp_granularity()) reduction(+ : count)
        for (int cell = 0; cell < cells_.local_size(); ++cell) {
            count += cells_.data()[cell].size();
        }
        Mpi::allreduce(count, Mpi::Op::Sum);
        return count;
    }

    const Domain& get_domain() const {
        return domain_;
    }

    int omp_granularity(const int nthr = omp_get_max_threads()) const {
        return std::min(512, std::max(static_cast<int>(cells_.local_size()) / std::max(1, nthr), 1));
    }

    // Ergonomic helpers for diagnostics, validation, and non-hot physics loops.
    // Iterate only over cells owned by this MPI rank; mutating helpers write
    // modified Particle values back into SoA storage automatically.
    template <typename Fn>
    void for_each_cell(Fn&& fn) {
        const int ncells = static_cast<int>(cells_.local_size());
        for (int lc = 0; lc < ncells; ++lc) {
            fn(cells_.global_coords(lc), cells_.data()[lc]);
        }
    }

    template <typename Fn>
    void for_each_cell(Fn&& fn) const {
        const int ncells = static_cast<int>(cells_.local_size());
        for (int lc = 0; lc < ncells; ++lc) {
            fn(cells_.global_coords(lc), cells_.data()[lc]);
        }
    }

    template <typename Fn>
    void for_each_particle(Fn&& fn) const {
        const int ncells = static_cast<int>(cells_.local_size());
        for (int lc = 0; lc < ncells; ++lc) {
            const ParticleBin& bin = cells_.data()[lc];
            for (const Particle& p : bin) {
                fn(p);
            }
        }
    }

    template <typename Fn>
    void for_each_particle_mut(Fn&& fn) {
        const int ncells = static_cast<int>(cells_.local_size());
        for (int lc = 0; lc < ncells; ++lc) {
            ParticleBin& bin = cells_.data()[lc];
            const int n = static_cast<int>(bin.size());
            for (int i = 0; i < n; ++i) {
                Particle p = bin.get(i);
                fn(p);
                bin.set(i, p);
            }
        }
    }

    // Accumulated current and energy/events belong to the numerical step.
    // begin_step() snapshots kinetic energy and resets current/events before injection;
    // reading diagnostics does not consume them. These are not restart payloads.
    Field3d currentOnGrid;
    SpeciesStepState step_state;

   private:
    // Where a particle belongs: a cell of this rank, another rank, or outside the grid.
    struct Route {
        enum class Kind { Local, Remote, Outside };
        Kind kind;
        int cell;
        int owner;
    };

    struct LocalMigrant {
        int dst_local;
        Particle particle;
    };

    Route route(const Particle& p) const;
    void place(const Particle& p, std::vector<std::vector<Particle>>& outgoing);
    void exchange(std::vector<std::vector<Particle>>& outgoing);
    void prepare_update_scratch(int nthr, int nprocs);
    void collect_and_append_migrants(const Domain& domain, int nthr);
    void flush_remote_and_pending(int nthr, int nprocs);

    const SpeciesParameters parameters_;
    // One shared simulation domain; its address and grid layout outlive this species.
    const Domain& domain_;
    CellArray<ParticleBin> cells_;
    std::vector<Particle> pending_;
    std::vector<std::vector<std::vector<LocalMigrant>>> update_local_out_;
    std::vector<std::vector<std::vector<Particle>>> update_remote_out_;
};

// Keyed by ParticlesArray::name() (species name from config)
using Species = std::unordered_map<std::string, std::unique_ptr<ParticlesArray>>;

// Returns nullptr if not found
ParticlesArray* find_species(Species& species, const std::string& name);
const ParticlesArray* find_species(const Species& species, const std::string& name);

#endif
