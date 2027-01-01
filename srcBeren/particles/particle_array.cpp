#include "particle_array.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <limits>
#include <source_location>
#include <stdexcept>
#include <vector>

#include "config/particle_config.h"
#include "grid/domain.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"
#include "utils/containers.h"
#include "utils/memory.h"
#include "utils/util.h"

ParticlesArray::ParticlesArray(const nlohmann::json& config, const Domain& domain)
    : currentOnGrid(domain.size(), 3),
      parameters_(species_parameters_from_config(config)),
      domain_(domain),
      cells_(domain.size()) {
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
        const ParticleSpan p = cells_.data()[k].span();
        totalParticles += p.n;
#pragma omp simd
        for (int i = 0; i < p.n; ++i) {
            p.x[i] += p.vx[i] * dt;
            p.y[i] += p.vy[i] * dt;
            p.z[i] += p.vz[i] * dt;
        }
    }
    timer.flat.m = sizeof(Particle) * totalParticles;
}

void ParticlesArray::scale_velocities(double scale) {
    RECORD_TIMER;
    if (scale == 1.0) {
        return;
    }
    const int ncells = cells_.local_size();
#pragma omp parallel for schedule(dynamic, 64)
    for (int k = 0; k < ncells; ++k) {
        const ParticleSpan p = cells_.data()[k].span();
#pragma omp simd
        for (int i = 0; i < p.n; ++i) {
            p.vx[i] *= scale;
            p.vy[i] *= scale;
            p.vz[i] *= scale;
        }
    }
}

ParticlesArray::Route ParticlesArray::route(const Particle& p) const {
    const Vector3I c = domain_.storage_cell_index(p.coord);
    if (!domain_.grid.contains_cell_index(c)) {
        return {Route::Kind::Outside, -1, -1};
    }
    if (cells_.contains(c.x(), c.y(), c.z())) {
        return {Route::Kind::Local, static_cast<int>(cells_.local_index(c.x(), c.y(), c.z())), -1};
    }
    return {Route::Kind::Remote, -1, cells_.owner_rank(domain_.sind(c.x(), c.y(), c.z()))};
}

void ParticlesArray::place(const Particle& p, std::vector<std::vector<Particle>>& outgoing) {
    const Route to = route(p);
    if (to.kind == Route::Kind::Local) {
        cells_.data()[to.cell].push_back(p);
    } else if (to.kind == Route::Kind::Remote) {
        outgoing[to.owner].push_back(p);
    }
}

void ParticlesArray::add_particle(const Particle& particle) {
    const Route to = route(particle);
    assert(to.kind != Route::Kind::Outside);
    if (to.kind == Route::Kind::Local) {
        cells_.data()[to.cell].push_back(particle);
    } else if (to.kind == Route::Kind::Remote) {
        pending_.push_back(particle);
    }
}

void ParticlesArray::add_particles(const std::vector<Particle>& particles) {
    for (const Particle& particle : particles) {
        add_particle(particle);
    }
}

void ParticlesArray::exchange(std::vector<std::vector<Particle>>& send_buffers) {
    const int nprocs = Mpi::num_procs();
    if (nprocs == 1) {
        return;
    }
    int64_t local_send = 0;
    for (const std::vector<Particle>& buffer : send_buffers) {
        local_send += std::ssize(buffer);
    }
    int64_t any_send = local_send;
    Mpi::allreduce(any_send, Mpi::Op::Max);
    if (any_send == 0) {
        return;
    }
    if (any_send > std::numeric_limits<int>::max()) {
        throw std::overflow_error("Particle send buffer exceeds MPI_Alltoallv index range");
    }
    SmartPtr<int> send_counts(nprocs);
    SmartPtr<int> recv_counts(nprocs);
    for (int r = 0; r < nprocs; ++r) {
        send_counts[r] = static_cast<int>(send_buffers[r].size());
    }
    Mpi::alltoall(send_counts.get(), recv_counts.get());

    SmartPtr<int> send_displs(nprocs + 1);
    SmartPtr<int> recv_displs(nprocs + 1);
    send_displs[0] = 0;
    recv_displs[0] = 0;
    for (int r = 0; r < nprocs; ++r) {
        send_displs[r + 1] = send_displs[r] + send_counts[r];
        if (recv_counts[r] > std::numeric_limits<int>::max() - recv_displs[r]) {
            throw std::overflow_error("Particle receive buffer exceeds MPI_Alltoallv index range");
        }
        recv_displs[r + 1] = recv_displs[r] + recv_counts[r];
    }
    const int64_t send_total = send_displs[nprocs];
    const int64_t recv_total = recv_displs[nprocs];
    std::vector<Particle> send_flat(static_cast<size_t>(send_total));
    for (int r = 0; r < nprocs; ++r) {
        std::copy(send_buffers[r].begin(), send_buffers[r].end(), send_flat.begin() + send_displs[r]);
    }
    std::vector<Particle> recv_flat(static_cast<size_t>(recv_total));
    Mpi::alltoallv(send_flat.data(), send_counts.get(), send_displs.get(), recv_flat.data(), recv_counts.get(),
                   recv_displs.get());
    for (const Particle& particle : recv_flat) {
        const Route to = route(particle);
        assert(to.kind == Route::Kind::Local);
        cells_.data()[to.cell].push_back(particle);
    }
}

void ParticlesArray::restore_collective(const std::vector<Particle>& batch) {
    if (Mpi::num_procs() == 1) {
        add_particles(batch);
        return;
    }
    // Own records also go through the exchange: this keeps the order by source rank.
    std::vector<std::vector<Particle>> outgoing(Mpi::num_procs());
    for (const Particle& p : batch) {
        const Vector3I cell = domain_.storage_cell_index(p.coord);
        outgoing[cells_.owner_rank(domain_.sind(cell.x(), cell.y(), cell.z()))].push_back(p);
    }
    exchange(outgoing);
}

void ParticlesArray::distribute_collective(std::vector<Particle>& particles) {
    std::vector<std::vector<Particle>> outgoing(Mpi::num_procs());
    for (const Particle& particle : particles) {
        assert(route(particle).kind != Route::Kind::Outside);
        place(particle, outgoing);
    }
    particles.clear();
    exchange(outgoing);
}

void ParticlesArray::flush_pending_collective() {
    std::vector<Particle> moved;
    moved.swap(pending_);
    distribute_collective(moved);
}

void ParticlesArray::migrate_collective(const std::vector<std::vector<Particle>>& by_thread) {
    RECORD_TIMER;
    std::vector<Particle> all;
    size_t total = 0;
    for (const std::vector<Particle>& list : by_thread) {
        total += list.size();
    }
    all.reserve(total);
    for (const std::vector<Particle>& list : by_thread) {
        all.insert(all.end(), list.begin(), list.end());
    }
    distribute_collective(all);
}

void ParticlesArray::prepare_update_scratch(int nthr, int nprocs) {
    if (static_cast<int>(update_local_out_.size()) != nthr) {
        update_local_out_.resize(nthr);
    }
    for (int t = 0; t < nthr; ++t) {
        if (static_cast<int>(update_local_out_[t].size()) != nthr) {
            update_local_out_[t].resize(nthr);
        }
        for (int s = 0; s < nthr; ++s) {
            update_local_out_[t][s].clear();
        }
    }
    if (nprocs > 1) {
        if (static_cast<int>(update_remote_out_.size()) != nthr) {
            update_remote_out_.resize(nthr);
        }
        for (int t = 0; t < nthr; ++t) {
            if (static_cast<int>(update_remote_out_[t].size()) != nprocs) {
                update_remote_out_[t].resize(nprocs);
            }
            for (int r = 0; r < nprocs; ++r) {
                update_remote_out_[t][r].clear();
            }
        }
    }
}

void ParticlesArray::collect_and_append_migrants(const Domain& domain, int nthr) {
    const int local_cells = cells_.local_size();
    const Vector3R h = domain.cell_size();
    std::vector<std::vector<std::vector<LocalMigrant>>>& local_out = update_local_out_;
    std::vector<std::vector<std::vector<Particle>>>& remote_out = update_remote_out_;

    // Two-phase lock-free redistribution inside one OpenMP region:
    //   Phase 1: threads scan x/y/z planes only, extract migrants into destination stripes.
    //   Phase 2: each thread owns one stripe of destination cells and appends incoming migrants.
#pragma omp parallel num_threads(nthr)
    {
        const int tid = omp_get_thread_num();
        std::vector<std::vector<LocalMigrant>>& my_local = local_out[tid];

#pragma omp for schedule(dynamic, 64)
        for (int lc = 0; lc < local_cells; ++lc) {
            ParticleBin& bin = cells_.data()[lc];
            if (bin.empty()) {
                continue;
            }
            const Vector3I gc = cells_.global_coords(lc);
            const int ix = gc.x();
            const int iy = gc.y();
            const int iz = gc.z();
            const double x0 = (ix - GHOST_CELLS) * h.x();
            const double x1 = (ix - GHOST_CELLS + 1) * h.x();
            const double y0 = (iy - GHOST_CELLS) * h.y();
            const double y1 = (iy - GHOST_CELLS + 1) * h.y();
            const double z0 = (iz - GHOST_CELLS) * h.z();
            const double z1 = (iz - GHOST_CELLS + 1) * h.z();
            // Conservative interior margin guarantees exact match with floor(coord / h).
            const double ex = 1e-12 * std::max(1.0, std::max(std::abs(x0), std::abs(x1)));
            const double ey = 1e-12 * std::max(1.0, std::max(std::abs(y0), std::abs(y1)));
            const double ez = 1e-12 * std::max(1.0, std::max(std::abs(z0), std::abs(z1)));
            const double x_lo = x0 + ex;
            const double x_hi = x1 - ex;
            const double y_lo = y0 + ey;
            const double y_hi = y1 - ey;
            const double z_lo = z0 + ez;
            const double z_hi = z1 - ez;

            const double* px = bin.x();
            const double* py = bin.y();
            const double* pz = bin.z();

            int ip = 0;
            while (ip < static_cast<int>(bin.size())) {
                const double cx = px[ip];
                const double cy = py[ip];
                const double cz = pz[ip];
                if (cx > x_lo && cx < x_hi && cy > y_lo && cy < y_hi && cz > z_lo && cz < z_hi) [[likely]] {
                    ++ip;
                    continue;
                }
                const Vector3I cell_id = domain.storage_cell_index(Vector3R(cx, cy, cz));
                const int dx = std::abs(cell_id.x() - ix);
                const int dy = std::abs(cell_id.y() - iy);
                const int dz = std::abs(cell_id.z() - iz);
                if (dx == 0 && dy == 0 && dz == 0) {
                    ++ip;
                } else if (dx > 1 || dy > 1 || dz > 1) [[unlikely]] {
                    std::cerr << "particle move error " << bin.get(ip) << std::endl;
                    exit(1);
                } else {
                    assert(domain.grid.contains_cell_index(cell_id));
                    const Particle particle = bin.get(ip);
                    bin.swap_and_pop(ip);
                    if (cells_.contains(cell_id.x(), cell_id.y(), cell_id.z())) {
                        const int dst_lc = cells_.local_index(cell_id.x(), cell_id.y(), cell_id.z());
                        const int stripe = static_cast<int>(int64_t(dst_lc) * nthr / local_cells);
                        my_local[stripe].push_back({dst_lc, particle});
                    } else {
                        const int owner = cells_.owner_rank(domain.sind(cell_id.x(), cell_id.y(), cell_id.z()));
                        remote_out[tid][owner].push_back(particle);
                    }
                }
            }
        }

        // One writer per destination stripe, even if OpenMP supplied fewer workers.
#pragma omp for schedule(static)
        for (int stripe = 0; stripe < nthr; ++stripe) {
            for (int src = 0; src < nthr; ++src) {
                for (const LocalMigrant& m : local_out[src][stripe]) {
                    cells_.data()[m.dst_local].push_back(m.particle);
                }
            }
        }
    }
}

void ParticlesArray::flush_remote_and_pending(int nthr, int nprocs) {
    std::vector<std::vector<Particle>> remote_by_rank(nprocs);
    if (nprocs > 1) {
        for (int t = 0; t < nthr; ++t) {
            for (int r = 0; r < nprocs; ++r) {
                std::vector<Particle>& src = update_remote_out_[t][r];
                if (!src.empty()) {
                    remote_by_rank[r].insert(remote_by_rank[r].end(), src.begin(), src.end());
                }
            }
        }
    }

    // Insert particles added at boundaries or sources since the last update.
    for (const Particle& particle : pending_) {
        place(particle, remote_by_rank);
    }
    pending_.clear();
    exchange(remote_by_rank);
}

void ParticlesArray::update_cells(const Domain& domain) {
    RECORD_TIMER;
    const int nprocs = Mpi::num_procs();
    const int nthr = omp_get_max_threads();
    prepare_update_scratch(nthr, nprocs);
    collect_and_append_migrants(domain, nthr);
    flush_remote_and_pending(nthr, nprocs);
}

namespace {
// Single list of BoundaryStepEvents fields reduced across MPI ranks.
template <typename Fn>
void for_each_boundary_field(BoundaryStepEvents& e, Fn&& fn) {
    fn(e.lost_energy);
    fn(e.emitted_energy);
    fn(e.lost_count);
    fn(e.reflected_count);
    fn(e.emitted_count);
}
}   // namespace

void ParticlesArray::reduce_step_state() {
    if (Mpi::num_procs() <= 1) {
        return;
    }
    // Make boundary events and injection counters global on every rank.
    // Counts travel as doubles: integers are exact up to 2^53.
    static constexpr Face faces[] = {Face::XMIN, Face::XMAX, Face::YMIN,    Face::YMAX,
                                     Face::ZMIN, Face::ZMAX, Face::CYLINDER};
    constexpr int num_faces = static_cast<int>(std::size(faces));
    constexpr int fields_per_face = 5;
    constexpr int total_values = 2 + num_faces * fields_per_face;
    double buffer[total_values]{};

    int pos = 0;
    buffer[pos++] = step_state.injection_energy;
    buffer[pos++] = static_cast<double>(step_state.injection_count);
    for (Face face : faces) {
        const std::unordered_map<Face, BoundaryStepEvents>::const_iterator it = step_state.boundary.find(face);
        BoundaryStepEvents events = it != step_state.boundary.end() ? it->second : BoundaryStepEvents{};
        for_each_boundary_field(events, [&](auto& field) { buffer[pos++] = static_cast<double>(field); });
    }
    assert(pos == total_values);

    Mpi::allreduce(buffer, total_values, Mpi::Op::Sum);

    pos = 0;
    step_state.injection_energy = buffer[pos++];
    step_state.injection_count = static_cast<int64_t>(buffer[pos++]);
    for (Face face : faces) {
        BoundaryStepEvents events;
        bool any = false;
        for_each_boundary_field(events, [&](auto& field) {
            const double val = buffer[pos++];
            field = static_cast<std::remove_reference_t<decltype(field)>>(val);
            any = any || val != 0.0;
        });
        if (any) {
            step_state.boundary[face] = events;
        }
    }
}
