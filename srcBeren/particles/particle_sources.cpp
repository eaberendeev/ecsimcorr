#include "particle_sources.h"

#include <omp.h>

#include <cstdint>
#include <iterator>

#include "particles/particle_array.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"
#include "utils/util.h"

InjectedParticles add_particles_from_distribution(ParticlesArray& species, IDistribution& dist, LehmerEngine& rng_space,
                                                  LehmerEngine& rng_momentum, const Domain& domain, double dt,
                                                  bool check_boundaries) {
    const int count = dist.get_count_to_inject();
    RECORD_TIMER_PARAMS(count);

    // spawn more particles than this in parallel; below that a serial loop is used
    constexpr int parallelSpawnThreshold = 15'000;
    // upper bound of RNG draws per particle (box-muller + rejection); used to keep per-particle streams disjoint
    constexpr int64_t largeNumber = 32;

    const bool useThreads = (count > parallelSpawnThreshold);
    const int nthr = useThreads ? omp_get_max_threads() : 1;
    const int nprocs = Mpi::num_procs();
    const int rank = Mpi::proc_rank();
    const int begin_index = static_cast<int>(int64_t(count) * rank / nprocs);
    const int end_index = static_cast<int>(int64_t(count) * (rank + 1) / nprocs);

    std::vector<double> energyArray(nthr, 0.0);
    std::vector<int> countArray(nthr, 0);
    std::vector<std::vector<Particle>> particleBuffers(nthr);
    for (int t = 0; t < nthr; ++t) {
        particleBuffers[t].reserve(static_cast<size_t>((end_index - begin_index) / nthr + 1));
    }

#pragma omp parallel if (useThreads) num_threads(nthr)
    {
        const int tid = omp_get_thread_num();
        timer::FlatTimer timer("OMP section");
        double threadLocalEnergy = 0.0;
        int threadLocalCount = 0;
        std::vector<Particle>& buffer = particleBuffers[tid];

#pragma omp for schedule(static)
        for (int i = begin_index; i < end_index; ++i) {
            LehmerEngine engSpace = rng_space;
            LehmerEngine engMomentum = rng_momentum;

            engSpace.discard(i * largeNumber);
            engMomentum.discard(i * largeNumber);

            Particle particle = dist.sample_particle(static_cast<size_t>(i), engSpace, engMomentum);

            if (dist.is_bound_injection()) {
                particle.move(dt);
            }

            if (!check_boundaries || domain.contains(particle.coord)) {
                [[maybe_unused]] const Vector3I cell_id = species.get_domain().storage_cell_index(particle.coord);
                assert(species.get_domain().grid.contains_cell_index(cell_id));
                ++threadLocalCount;
                threadLocalEnergy += dist.get_energy(particle.velocity);
                buffer.push_back(particle);
            }
        }

        energyArray[tid] = threadLocalEnergy;
        countArray[tid] = threadLocalCount;
    }

    double energy = 0.0;
    int accepted_count = 0;
    size_t produced_count = 0;
    for (int i = 0; i < nthr; ++i) {
        energy += energyArray[i];
        accepted_count += countArray[i];
        produced_count += particleBuffers[i].size();
    }
    std::vector<Particle> produced;
    produced.reserve(produced_count);
    for (std::vector<Particle>& buffer : particleBuffers) {
        produced.insert(produced.end(), buffer.begin(), buffer.end());
    }
    species.distribute_external_particles(produced);

    // update number generators
    rng_space.discard(largeNumber * count);
    rng_momentum.discard(largeNumber * count);

    return {energy, accepted_count};
}

double distribute_initial_particles(ParticlesArray& species,
                                    const std::vector<std::unique_ptr<IDistribution>>& distributions,
                                    const Domain& domain, bool co_locate_species) {
    RECORD_TIMER;
    double total_energy = 0.0;

    // Общий seed координат для всех сортов даёт совместную раскладку (co-location).
    // При co_locate_species=false seed зависит от имени сорта, поэтому координаты
    // разных сортов разъезжаются.
    const uint64_t spaceSeed = co_locate_species ? 13 : 13 + hash(species.name(), 1000003);
    LehmerEngine randGenSpace(spaceSeed);
    LehmerEngine randGenPulse(15);

    for (const std::unique_ptr<IDistribution>& dist : distributions) {
        total_energy +=
            add_particles_from_distribution(species, *dist, randGenSpace, randGenPulse, domain, 0.0, true).energy;
    }

    Mpi::allreduce(total_energy, Mpi::Op::Sum);
    return total_energy;
}

double inject_particles_step(ParticlesArray& species, std::vector<std::unique_ptr<IDistribution>>& distributions,
                             int timestep, const Domain& domain, double dt, bool co_locate_species) {
    RECORD_TIMER;
    if (distributions.empty()) {
        return 0.0;
    }

    double step_energy = 0.0;
    int64_t step_count = 0;

    const int seedOffset = co_locate_species ? 0 : hash(species.name(), 1000003);
    LehmerEngine randGenSpace(13 * 3 * timestep + seedOffset);
    LehmerEngine randGenPulse(hash(species.name(), 20) + 3 * timestep);

    for (const std::unique_ptr<IDistribution>& dist : distributions) {
        const InjectedParticles injected =
            add_particles_from_distribution(species, *dist, randGenSpace, randGenPulse, domain, dt, true);
        step_count += injected.count;
        step_energy += injected.energy;
    }

    species.step_state.injection_count += step_count;
    return step_energy;
}
