// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "io/recovery.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <set>
#include <source_location>
#include <stdexcept>
#include <system_error>
#include <vector>

#include "io/field_io.h"
#include "runtime/profiler.h"
#include "utils/mpi_comm.h"

namespace {
const std::filesystem::path source = "../Recovery";
const std::filesystem::path destination = "Recovery";
const std::filesystem::path staging = ".Recovery_new";
const std::filesystem::path previous = ".Recovery_old";
const std::filesystem::path manifest = "checkpoint.json";

constexpr int particle_format = 1;
constexpr int64_t mpi_particle_chunk = 65536;

std::string particle_header(const std::string& name) {
    return "Beren3D particles " + std::to_string(particle_format) + " " + std::to_string(sizeof(Particle)) + " " +
           name + "\n";
}

void write_local_particles_to_stream(const ParticlesArray& particles, std::ofstream& file) {
    std::vector<Particle> buffer;
    const Array3DMpi<ParticleBin>& cells = particles.cells();
    for (int lc = 0; lc < cells.local_size(); ++lc) {
        const ParticleBin& bucket = cells.data()[lc];
        if (!bucket.empty()) {
            buffer.resize(bucket.size());
            for (size_t i = 0; i < bucket.size(); ++i) {
                buffer[i] = bucket.get(static_cast<int>(i));
            }
            file.write(reinterpret_cast<const char*>(buffer.data()),
                       static_cast<std::streamsize>(buffer.size() * sizeof(Particle)));
        }
    }
}

int64_t write_particles(const ParticlesArray& particles, const std::filesystem::path& filename) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);

    const int nprocs = Mpi::num_procs();
    const int rank = Mpi::proc_rank();
    const int64_t count = particles.get_total_num_of_particles();
    const std::string header = particle_header(particles.name());

    if (rank != 0) {
        const Array3DMpi<ParticleBin>& cells = particles.cells();
        std::vector<Particle> chunk;
        chunk.reserve(static_cast<size_t>(mpi_particle_chunk));
        auto flush_chunk = [&]() {
            if (chunk.empty()) {
                return;
            }
            const int n = static_cast<int>(chunk.size());
            Mpi::send_raw(&n, 1, 0, 610);
            Mpi::send_bytes(chunk.data(), static_cast<int>(chunk.size() * sizeof(Particle)), 0, 611);
            chunk.clear();
        };
        for (int lc = 0; lc < cells.local_size(); ++lc) {
            const ParticleBin& bucket = cells.data()[lc];
            for (size_t i = 0; i < bucket.size(); ++i) {
                chunk.push_back(bucket.get(static_cast<int>(i)));
                if (static_cast<int64_t>(chunk.size()) == mpi_particle_chunk) {
                    flush_chunk();
                }
            }
        }
        flush_chunk();
        const int done = 0;
        Mpi::send_raw(&done, 1, 0, 610);
        return 0;
    }

    std::ofstream file(filename, std::ios::binary);
    if (!file) {
        throw std::runtime_error("Cannot open " + filename.string());
    }

    file << header;
    file.write(reinterpret_cast<const char*>(&count), sizeof(count));
    write_local_particles_to_stream(particles, file);

    std::vector<Particle> recv_chunk;
    for (int r = 1; r < nprocs; ++r) {
        while (true) {
            int n = 0;
            Mpi::recv_raw(&n, 1, r, 610);
            if (n <= 0) {
                break;
            }
            recv_chunk.resize(static_cast<size_t>(n));
            Mpi::recv_bytes(recv_chunk.data(), static_cast<int>(recv_chunk.size() * sizeof(Particle)), r, 611);
            file.write(reinterpret_cast<const char*>(recv_chunk.data()),
                       static_cast<std::streamsize>(recv_chunk.size() * sizeof(Particle)));
        }
    }
    close_output(file, filename);

    const int64_t bytes =
        static_cast<int64_t>(header.size() + sizeof(count)) + count * static_cast<int64_t>(sizeof(Particle));
    timer.flat.m = bytes;

    return bytes;
}

int64_t read_particle_count(std::ifstream& file, int64_t size, const std::filesystem::path& filename,
                            const std::string& name) {
    const std::string expected = particle_header(name);
    std::string header(expected.size(), '\0');
    file.read(header.data(), std::ssize(header));
    if (!file || header != expected) {
        throw std::runtime_error("Invalid recovery particle header: " + filename.string());
    }

    int64_t count = 0;
    file.read(reinterpret_cast<char*>(&count), sizeof(count));
    const int64_t payload_start = file.tellg();
    if (!file || payload_start < 0 || size < payload_start) {
        throw std::runtime_error("Invalid recovery particle count or payload size: " + filename.string());
    }

    const int64_t payload_size = size - payload_start;
    constexpr int64_t particle_size = sizeof(Particle);
    if (count < 0 || count > INT64_MAX / particle_size || count * particle_size != payload_size) {
        throw std::runtime_error("Invalid recovery particle count or payload size: " + filename.string());
    }

    return count;
}

int64_t write_manifest(const std::filesystem::path& filename, const nlohmann::json& state) {
    std::ofstream file(filename);
    if (!file) {
        throw std::runtime_error("Cannot open " + filename.string());
    }

    const std::string text = state.dump() + "\n";
    file << text;
    close_output(file, filename);

    return std::ssize(text);
}
}   // namespace

nlohmann::json read_recovery_manifest(int timestep, const nlohmann::json& particles) {
    const std::filesystem::path filename = source / manifest;
    std::ifstream file(filename);
    if (!file) {
        throw std::runtime_error("Cannot open recovery checkpoint: " + filename.string());
    }

    const nlohmann::json checkpoint =
        nlohmann::json::parse(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>(), nullptr, false);
    if (!checkpoint.is_object()) {
        throw std::runtime_error("Invalid recovery checkpoint: " + filename.string());
    }
    if (checkpoint.at("step").get<int>() != timestep) {
        throw std::runtime_error("Recovery checkpoint step does not match StartTimeStep: " + filename.string());
    }

    std::set<std::string> requested;
    for (const nlohmann::json& sp : particles.at("particles")) {
        requested.insert(sp.at("Name").get<std::string>());
    }
    if (checkpoint.at("species").get<std::set<std::string>>() != requested) {
        throw std::runtime_error("Recovery checkpoint species do not match particles_config: " + filename.string());
    }

    const nlohmann::json::const_iterator format = checkpoint.find("particle_format");
    if (format == checkpoint.end() || !format->is_number_integer() || *format != particle_format) {
        throw std::runtime_error("Unsupported recovery particle format: " + filename.string());
    }

    return checkpoint;
}

void read_fields_from_recovery(Field3d& fieldE, Field3d& fieldB) {
    read_field_from_file(source / "Fields/FieldE.backup", fieldE);
    read_field_from_file(source / "Fields/FieldB.backup", fieldB);
}

void read_particles_from_recovery(ParticlesArray& particles) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);

    const std::filesystem::path filename = source / "Particles" / (particles.name() + ".backup");
    std::ifstream file(filename, std::ios::binary | std::ios::ate);
    if (!file) {
        throw std::runtime_error("Cannot open recovery particles: " + filename.string());
    }

    const int64_t size = file.tellg();
    file.seekg(0);
    const int64_t count = read_particle_count(file, size, filename, particles.name());

    const Domain& domain = particles.get_domain();
    constexpr int64_t batch_size = 4096;
    std::vector<Particle> buffer(std::min<int64_t>(batch_size, count));

    for (int64_t remaining = count; remaining > 0;) {
        const int64_t batch = std::min(remaining, batch_size);
        file.read(reinterpret_cast<char*>(buffer.data()), batch * sizeof(Particle));
        if (!file) {
            throw std::runtime_error("Truncated recovery particles: " + filename.string());
        }
        for (int64_t i = 0; i < batch; ++i) {
            const Particle& particle = buffer[i];
            for (int d = 0; d < 3; ++d) {
                if (!std::isfinite(particle.coord[d]) || !std::isfinite(particle.velocity[d])) {
                    throw std::runtime_error("Non-finite recovery particle: " + filename.string());
                }
            }
            if (!domain.contains(particle.coord)) {
                throw std::runtime_error("Recovery particle outside the domain: " + filename.string());
            }
            // Each rank loads only particles belonging to its owned 3D box;
            // non-owned particles are skipped (never queued in pending_).
            const Vector3I cell_id = domain.storage_cell_index(particle.coord);
            if (domain.grid.contains_cell_index(cell_id) && particles.contains(cell_id.x(), cell_id.y(), cell_id.z())) {
                particles(cell_id.x(), cell_id.y(), cell_id.z()).push_back(particle);
            }
        }
        remaining -= batch;
    }

    if (file.peek() != std::ifstream::traits_type::eof()) {
        throw std::runtime_error("Trailing data in recovery particles: " + filename.string());
    }

    timer.flat.m = size;
}

void write_recovery(const Field3d& fieldE, const Field3d& fieldB, const Species& species, int timestep,
                    std::optional<double> pending_dt) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);

    const bool is_root = Mpi::is_root();
    int64_t bytes = 0;

    // Species is an unordered_map whose iteration order can differ across ranks;
    // iterate in deterministic sorted name order for MPI send/recv matching.
    std::set<std::string> names;
    for (const Species::value_type& entry : species) {
        names.insert(entry.first);
    }

    if (is_root) {
        std::filesystem::remove_all(staging);
        std::filesystem::create_directories(staging / "Fields");
        std::filesystem::create_directories(staging / "Particles");
    }

    try {
        for (const std::string& name : names) {
            const ParticlesArray& particles = *species.at(name);
            bytes += write_particles(particles, staging / "Particles" / (particles.name() + ".backup"));
        }

        if (is_root) {
            write_field_to_file(staging / "Fields/FieldE.backup", fieldE);
            write_field_to_file(staging / "Fields/FieldB.backup", fieldB);

            nlohmann::json checkpoint = {{"step", timestep}, {"species", names}, {"particle_format", particle_format}};
            if (pending_dt) {
                checkpoint["pending_dt"] = *pending_dt;
            }
            bytes += write_manifest(staging / manifest, checkpoint);
        }
    } catch (...) {
        if (is_root) {
            std::error_code ec;
            std::filesystem::remove_all(staging, ec);
        }
        throw;
    }

    if (is_root) {
        // Replace the previous checkpoint only after every new file is closed, then drop the old data.
        std::filesystem::remove_all(previous);
        if (std::filesystem::exists(destination)) {
            std::filesystem::rename(destination, previous);
        }
        std::filesystem::rename(staging, destination);
        std::filesystem::remove_all(previous);
    }
    Mpi::barrier();

    timer.flat.m = bytes + 6 * sizeof(int) + sizeof(double) * (int64_t(fieldE.capacity()) + fieldB.capacity());
}
