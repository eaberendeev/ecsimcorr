#include "particle_array.h"

#include <mpi.h>

#include <iterator>
#include <source_location>
#include <vector>

#include "config/particle_config.h"
#include "grid/domain.h"
#include "runtime/profiler.h"
#include "utils/containers.h"
#include "utils/util.h"

ParticlesArray::ParticlesArray(const nlohmann::json& config, const Domain& domain)
    : parameters_(species_parameters_from_config(config)),
      domain_(domain),
      cells_(domain.size()),
      currentOnGrid(domain.size(), 3) {
}

ParticlesArray* find_species(Species& species, const std::string& name) {
    Species::iterator it = species.find(name);
    return (it == species.end()) ? nullptr : it->second.get();
}

const ParticlesArray* find_species(const Species& species, const std::string& name) {
    Species::const_iterator it = species.find(name);
    return (it == species.end()) ? nullptr : it->second.get();
}

void ParticlesArray::begin_step() {
    // Step bookkeeping is independent of whether/when diagnostics are read.
    step_state.begin_step(get_kinetic_energy());
    currentOnGrid.setZero();
}

void ParticlesArray::move(double dt) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);
    int64_t totalParticles = 0;
#pragma omp parallel for schedule(dynamic, 32) reduction(+ : totalParticles)
    for (int k = 0; k < size(); ++k) {
        if (contains(k)) {
            totalParticles += std::ssize(cells_(k));
            for (Particle& particle : cells_(k)) {
                particle.move(dt);
            }
        }
    }
    timer.flat.m = sizeof(Particle) * totalParticles;
}

void ParticlesArray::add_particle(const Particle& particle) {
    const Vector3I cell_id = domain_.storage_cell_index(particle.coord);
    cells_(cell_id.x(), cell_id.y(), cell_id.z()).push_back(particle);
}

void ParticlesArray::add_particles(const std::vector<Particle>& particles) {
    for (const Particle& particle : particles) {
        add_particle(particle);
    }
}

void ParticlesArray::insert_particles(const std::vector<std::vector<Particle>>& particles) {
    RECORD_TIMER;
    BucketLocks locks;
#pragma omp parallel for schedule(dynamic, 1)
    for (int list = 0; list < std::ssize(particles); ++list) {
        for (const Particle& particle : particles[list]) {
            const Vector3I target = domain_.storage_cell_index(particle.coord);
            const int cell = domain_.sind(target.x(), target.y(), target.z());
            locks.lock(cell);
            cells_(cell).push_back(particle);
            locks.unlock(cell);
        }
    }
}

void ParticlesArray::update_cells(const Domain& domain) {
    RECORD_TIMER;

    constexpr int colorStep = 3;

    const int nx = cells_.size().x();
    const int ny = cells_.size().y();
    const int nz = cells_.size().z();

    BucketLocks locks;

    std::vector<Particle> moved_particles;

#pragma omp parallel
    {
        for (int colorX = 0; colorX < colorStep; ++colorX) {
            for (int colorY = 0; colorY < colorStep; ++colorY) {
                for (int colorZ = 0; colorZ < colorStep; ++colorZ) {
#pragma omp for schedule(static) collapse(3)
                    for (int ix = colorX; ix < nx; ix += colorStep) {
                        for (int iy = colorY; iy < ny; iy += colorStep) {
                            for (int iz = colorZ; iz < nz; iz += colorStep) {
                                if (cells_.contains(ix, iy, iz)) {
                                    std::vector<Particle>& cell_particles = cells_(ix, iy, iz);
                                    int ip = 0;

                                    while (ip < std::ssize(cell_particles)) {
                                        Particle particle = cell_particles[ip];
                                        const Vector3I cell_id = domain.storage_cell_index(particle.coord);
                                        const int dx = std::abs(cell_id.x() - ix);
                                        const int dy = std::abs(cell_id.y() - iy);
                                        const int dz = std::abs(cell_id.z() - iz);
                                        if (dx == 0 && dy == 0 && dz == 0) {
                                            ++ip;
                                        } else if (dx > 1 || dy > 1 || dz > 1) [[unlikely]] {
                                            std::cerr << "particle move error " << particle << std::endl;
                                            exit(1);
                                        } else {
                                            assert(domain_.grid.contains_cell_index(cell_id));
                                            std::swap(cell_particles[ip], cell_particles.back());
                                            cell_particles.pop_back();
                                            const int ix2 = cell_id[0];
                                            const int iy2 = cell_id[1];
                                            const int iz2 = cell_id[2];

                                            // const int target = domain_.sind(ix2, iy2, iz2);
// locks.lock(target);
#pragma omp critical
                                            {
                                                moved_particles.push_back(particle);
                                            }
                                            // cells_(ix2, iy2, iz2).push_back(particle);
                                            // locks.unlock(target);
                                        }
                                    }
                                }
                            }
                        }
                    }   // sync
                }
            }
        }
    }

    timer::commonTimer("redistribute over processes");
    int nprocs;
    int myproc;
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    MPI_Comm_rank(MPI_COMM_WORLD, &myproc);

    for (int i = 0; i < nprocs; ++i) {
        int count = i == myproc ? std::ssize(moved_particles) : -1;
        MPI_Bcast(&count, 1, MPI_INT, i, MPI_COMM_WORLD);
        std::vector<Particle> buf(count);
        Particle* src_dst = i == myproc ? moved_particles.data() : buf.data();
        MPI_Bcast(src_dst, count * sizeof(Particle) / sizeof(double), MPI_DOUBLE, i, MPI_COMM_WORLD);
        for (const Particle& particle : buf) {
            const Vector3I pos = domain_.storage_cell_index(particle.coord);
            if (contains(pos.x(), pos.y(), pos.z())) {
                cells_(pos.x(), pos.y(), pos.z()).push_back(particle);
            }
        }
    }
}
