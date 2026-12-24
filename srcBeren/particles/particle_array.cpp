#include "particle_array.h"

#include <cstdint>
#include <cstring>
#include <iterator>
#include <source_location>
#include <vector>

#include "config/particle_config.h"
#include "grid/domain.h"
#include "runtime/profiler.h"
#include "utils/containers.h"
#include "utils/mpi.h"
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
    for (int k = 0; k < cells_.local_size(); ++k) {
        auto& cell = cells_.data()[k];
        totalParticles += std::ssize(cell);
        for (Particle& particle : cell) {
            particle.move(dt);
        }
    }
    timer.flat.m = sizeof(Particle) * totalParticles;
}

void ParticlesArray::add_particle(const Particle& particle) {
    const Vector3I cell_id = domain_.storage_cell_index(particle.coord);
    if (!domain_.grid.contains_cell_index(cell_id)) {
        return;
    }
    const int cell = domain_.sind(cell_id.x(), cell_id.y(), cell_id.z());
    if (cells_.contains(cell)) {
        cells_(cell_id.x(), cell_id.y(), cell_id.z()).push_back(particle);
    } else {
        pending_.push_back(particle);
    }
}

void ParticlesArray::add_particles(const std::vector<Particle>& particles) {
    for (const Particle& particle : particles) {
        add_particle(particle);
    }
}

namespace {
void exchange_buffers(Array3DMpi<std::vector<Particle>>& cells, const Domain& domain,
                      std::vector<std::vector<Particle>>& send_buffers) {
    const int nprocs = Mpi::num_procs();
    const int rank = Mpi::proc_rank();
    int local_send = 0;
    for (const auto& buffer : send_buffers) {
        local_send += static_cast<int>(buffer.size());
    }
    if (nprocs == 1) {
        return;
    }
    int any_send = local_send;
    MPI_Allreduce(MPI_IN_PLACE, &any_send, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (any_send == 0) {
        return;
    }
    std::vector<int> send_counts(nprocs, 0);
    std::vector<int> recv_counts(nprocs, 0);
    for (int r = 0; r < nprocs; ++r) {
        send_counts[r] = static_cast<int>(send_buffers[r].size());
    }
    MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT, MPI_COMM_WORLD);

    std::vector<int> send_displs(nprocs + 1, 0);
    std::vector<int> recv_displs(nprocs + 1, 0);
    for (int r = 0; r < nprocs; ++r) {
        send_displs[r + 1] = send_displs[r] + send_counts[r];
        recv_displs[r + 1] = recv_displs[r] + recv_counts[r];
    }
    constexpr int particle_bytes = static_cast<int>(sizeof(Particle));
    const int64_t send_total = send_displs[nprocs];
    const int64_t recv_total = recv_displs[nprocs];
    if (send_total > INT32_MAX / particle_bytes || recv_total > INT32_MAX / particle_bytes) {
        throw std::runtime_error("particle exchange count exceeds int byte range");
    }
    std::vector<Particle> send_flat(static_cast<size_t>(send_total));
    for (int r = 0; r < nprocs; ++r) {
        std::copy(send_buffers[r].begin(), send_buffers[r].end(), send_flat.begin() + send_displs[r]);
    }
    std::vector<Particle> recv_flat(static_cast<size_t>(recv_total));
    std::vector<int> send_bytes(nprocs), recv_bytes(nprocs);
    std::vector<int> send_byte_displs(nprocs), recv_byte_displs(nprocs);
    for (int r = 0; r < nprocs; ++r) {
        send_bytes[r] = send_counts[r] * particle_bytes;
        recv_bytes[r] = recv_counts[r] * particle_bytes;
        send_byte_displs[r] = send_displs[r] * particle_bytes;
        recv_byte_displs[r] = recv_displs[r] * particle_bytes;
    }
    MPI_Alltoallv(send_flat.data(), send_bytes.data(), send_byte_displs.data(), MPI_BYTE, recv_flat.data(),
                  recv_bytes.data(), recv_byte_displs.data(), MPI_BYTE, MPI_COMM_WORLD);
    for (const Particle& particle : recv_flat) {
        const Vector3I cell_id = domain.storage_cell_index(particle.coord);
        assert(domain.grid.contains_cell_index(cell_id));
        assert(cells.contains(cell_id.x(), cell_id.y(), cell_id.z()));
        cells(cell_id.x(), cell_id.y(), cell_id.z()).push_back(particle);
    }
    (void) rank;
}
}   // namespace

void ParticlesArray::distribute_external_particles(std::vector<Particle>& particles) {
    const int nprocs = Mpi::num_procs();
    std::vector<std::vector<Particle>> send_buffers(nprocs);
    for (Particle& particle : particles) {
        const Vector3I cell_id = domain_.storage_cell_index(particle.coord);
        if (!domain_.grid.contains_cell_index(cell_id)) {
            continue;
        }
        const int cell = domain_.sind(cell_id.x(), cell_id.y(), cell_id.z());
        if (cells_.contains(cell)) {
            cells_(cell_id.x(), cell_id.y(), cell_id.z()).push_back(particle);
        } else {
            send_buffers[cells_.owner_rank(cell)].push_back(particle);
        }
    }
    particles.clear();
    exchange_buffers(cells_, domain_, send_buffers);
}

void ParticlesArray::exchange_pending() {
    std::vector<Particle> moved;
    moved.swap(pending_);
    distribute_external_particles(moved);
}

void ParticlesArray::insert_particles(const std::vector<std::vector<Particle>>& particles) {
    RECORD_TIMER;
    std::vector<Particle> all;
    size_t total = 0;
    for (const auto& list : particles) {
        total += list.size();
    }
    all.reserve(total);
    for (const auto& list : particles) {
        all.insert(all.end(), list.begin(), list.end());
    }
    distribute_external_particles(all);
}

void ParticlesArray::update_cells(const Domain& domain, double velocity_scale) {
    RECORD_TIMER;

    const int nprocs = Mpi::num_procs();
    std::vector<std::vector<Particle>> remote_by_rank(nprocs);
    const Vector3I begin = cells_.local_begin();
    const Vector3I extent = cells_.local_extent();
    constexpr int maxCellOffset = 1;
    // Same-color sources differ by at least colorStep on some axis, so their
    // destination neighborhoods are disjoint. The omp for barrier separates colors.
    constexpr int colorStep = 2 * maxCellOffset + 1;
    // Earlier colors may append already scaled migrants. Only the original
    // prefix of a source bin is scaled, before any swap-and-pop operations.
    std::vector<size_t> original;
    if (velocity_scale != 1.0) {
        original.resize(cells_.local_size());
#pragma omp parallel for schedule(static)
        for (int i = 0; i < cells_.local_size(); ++i) {
            original[i] = cells_.data()[i].size();
        }
    }

#pragma omp parallel
    {
        for (int colorX = 0; colorX < colorStep; ++colorX) {
            for (int colorY = 0; colorY < colorStep; ++colorY) {
                for (int colorZ = 0; colorZ < colorStep; ++colorZ) {
#pragma omp for schedule(dynamic, 12) collapse(3)
                    for (int lix = colorX; lix < extent.x(); lix += colorStep) {
                        for (int liy = colorY; liy < extent.y(); liy += colorStep) {
                            for (int lik = colorZ; lik < extent.z(); lik += colorStep) {
                                const int ix = begin.x() + lix;
                                const int iy = begin.y() + liy;
                                const int iz = begin.z() + lik;
                                std::vector<Particle>& cell_particles = cells_(ix, iy, iz);
                                if (!original.empty()) {
                                    const size_t count = original[cells_.local_index(ix, iy, iz)];
                                    assert(count <= cell_particles.size());
                                    for (size_t i = 0; i < count; ++i) {
                                        cell_particles[i].velocity = velocity_scale * cell_particles[i].velocity;
                                    }
                                }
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
                                        assert(domain.grid.contains_cell_index(cell_id));
                                        std::swap(cell_particles[ip], cell_particles.back());
                                        cell_particles.pop_back();
                                        if (cells_.contains(cell_id.x(), cell_id.y(), cell_id.z())) {
                                            cells_(cell_id.x(), cell_id.y(), cell_id.z()).push_back(particle);
                                        } else {
                                            const int owner = cells_.owner_rank(domain.sind(cell_id.x(), cell_id.y(), cell_id.z()));
#pragma omp critical
                                            remote_by_rank[owner].push_back(particle);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // Insert particles added at boundaries or sources since the last update.
    for (const Particle& particle : pending_) {
        const Vector3I cell_id = domain.storage_cell_index(particle.coord);
        if (!domain.grid.contains_cell_index(cell_id)) {
            continue;
        }
        if (cells_.contains(cell_id.x(), cell_id.y(), cell_id.z())) {
            cells_(cell_id.x(), cell_id.y(), cell_id.z()).push_back(particle);
        } else {
            remote_by_rank[cells_.owner_rank(domain.sind(cell_id.x(), cell_id.y(), cell_id.z()))].push_back(particle);
        }
    }
    pending_.clear();
    exchange_buffers(cells_, domain, remote_by_rank);
}

void ParticlesArray::reduce_step_state() {
    // Reduce boundary events and injection counters so diagnostics see the global
    // step state on every rank.
    static const Face faces[] = {Face::XMIN, Face::XMAX, Face::YMIN, Face::YMAX,
                                 Face::ZMIN, Face::ZMAX, Face::CYLINDER};
    double injection_energy = step_state.injection_energy;
    int injection_count = step_state.injection_count;
    Mpi::allreduce_sum(injection_energy);
    Mpi::allreduce_sum(injection_count);
    step_state.injection_energy = injection_energy;
    step_state.injection_count = injection_count;

    for (Face face : faces) {
        BoundaryStepEvents events;
        auto it = step_state.boundary.find(face);
        if (it != step_state.boundary.end()) {
            events = it->second;
        }
        double lost_energy = events.lost_energy;
        double emitted_energy = events.emitted_energy;
        int lost_count = events.lost_count;
        int reflected_count = events.reflected_count;
        int emitted_count = events.emitted_count;
        Mpi::allreduce_sum(lost_energy);
        Mpi::allreduce_sum(emitted_energy);
        Mpi::allreduce_sum(lost_count);
        Mpi::allreduce_sum(reflected_count);
        Mpi::allreduce_sum(emitted_count);
        events.lost_energy = lost_energy;
        events.emitted_energy = emitted_energy;
        events.lost_count = lost_count;
        events.reflected_count = reflected_count;
        events.emitted_count = emitted_count;
        if (it != step_state.boundary.end() || lost_energy != 0.0 || emitted_energy != 0.0 || lost_count != 0 ||
            reflected_count != 0 || emitted_count != 0) {
            step_state.boundary[face] = events;
        }
    }
}
