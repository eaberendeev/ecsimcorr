// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "io/recovery.h"

#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <set>
#include <source_location>
#include <stdexcept>
#include <system_error>

#include "io/field_io.h"
#include "runtime/profiler.h"

namespace {
const std::filesystem::path source = "../Recovery";
const std::filesystem::path destination = "Recovery";
const std::filesystem::path manifest = "checkpoint.json";

int lock_directory(const std::filesystem::path& dir, int operation) {
    const int fd = open(dir.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (fd < 0)
        throw std::system_error(errno, std::generic_category(), "Cannot open " + dir.string());
    int status;
    do {
        status = flock(fd, operation);
    } while (status < 0 && errno == EINTR);
    if (status < 0) {
        const int error = errno;
        close(fd);
        throw std::system_error(error, std::generic_category(), "Cannot lock " + dir.string());
    }
    return fd;
}

std::filesystem::path species_file(const std::filesystem::path& root, const std::string& name) {
    return root / "Particles" / name / (name + ".backup");
}

int64_t write_particles(const ParticlesArray& particles, const std::filesystem::path& filename) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);

    const int64_t total = particles.get_total_num_of_particles();
    if (total > std::numeric_limits<int>::max())
        throw std::runtime_error("Too many particles for recovery format: " + filename.string());
    const int count = static_cast<int>(total);

    std::ofstream file(filename, std::ios::binary);
    file.write(reinterpret_cast<const char*>(&count), sizeof(count));
    for (int cell = 0; cell < particles.size(); ++cell) {
        const std::vector<Particle>& bucket = particles(cell);
        if (!bucket.empty())
            file.write(reinterpret_cast<const char*>(bucket.data()), bucket.size() * sizeof(Particle));
    }
    close_output(file, filename);
    const int64_t bytes = sizeof(count) + total * sizeof(Particle);
    timer.flat.m = bytes;
    return bytes;
}

int64_t write_manifest(const nlohmann::json& state) {
    const std::filesystem::path filename = destination / manifest;
    std::ofstream file(filename);
    const std::string text = state.dump() + "\n";
    file << text;
    close_output(file, filename);
    return std::ssize(text);
}
}   // namespace

void validate_manifest(int timestep, const nlohmann::json& particles) {
    const std::filesystem::path filename = source / manifest;
    if (!std::filesystem::exists(filename))
        return;   // Legacy snapshots have the same field and particle payloads.

    std::ifstream file(filename);
    const nlohmann::json checkpoint =
        nlohmann::json::parse(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>(), nullptr, false);
    if (!checkpoint.is_object() || !checkpoint.value("complete", false))
        throw std::runtime_error("Incomplete recovery checkpoint: " + filename.string());
    if (checkpoint.at("step").get<int>() != timestep)
        throw std::runtime_error("Recovery checkpoint step does not match StartTimeStep: " + filename.string());

    std::set<std::string> requested;
    for (const nlohmann::json& sp : particles.at("particles")) requested.insert(sp.at("Name").get<std::string>());
    if (checkpoint.at("species").get<std::set<std::string>>() != requested)
        throw std::runtime_error("Recovery checkpoint species do not match particles_config: " + filename.string());
}

RecoveryLock::RecoveryLock(Mode mode)
    : fd_(mode == Mode::Read ? lock_directory(source, LOCK_SH) : lock_directory(destination, LOCK_EX)) {
}

RecoveryLock::~RecoveryLock() {
    // All payload streams have closed before the next reader or writer enters.
    while (flock(fd_, LOCK_UN) < 0 && errno == EINTR) {
    }
    close(fd_);
}

void read_fields_from_recovery(Field3d& fieldE, Field3d& fieldB) {
    read_field_from_file(source / "Fields/FieldE.backup", fieldE);
    read_field_from_file(source / "Fields/FieldB.backup", fieldB);
}

void read_particles_from_recovery(ParticlesArray& particles) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);
    const std::filesystem::path filename = species_file(source, particles.name());
    std::ifstream file(filename, std::ios::binary | std::ios::ate);
    if (!file)
        throw std::runtime_error("Cannot open recovery particles: " + filename.string());
    const std::streamoff size = file.tellg();
    file.seekg(0);
    int count = 0;
    file.read(reinterpret_cast<char*>(&count), sizeof(count));
    if (!file || count < 0 ||
        size != std::streamoff(sizeof(count)) + std::streamoff(count) * std::streamoff(sizeof(Particle)))
        throw std::runtime_error("Invalid recovery particle count or payload size: " + filename.string());

    const Domain& domain = particles.get_domain();
    constexpr int64_t batch_size = 4096;
    std::vector<Particle> buffer(std::min<int64_t>(batch_size, count));
    for (int64_t remaining = count; remaining > 0;) {
        const int64_t batch = std::min(remaining, batch_size);
        file.read(reinterpret_cast<char*>(buffer.data()), batch * sizeof(Particle));
        if (!file)
            throw std::runtime_error("Truncated recovery particles: " + filename.string());
        for (int64_t i = 0; i < batch; ++i) {
            const Particle& particle = buffer[i];
            for (int d = 0; d < 3; ++d)
                if (!std::isfinite(particle.coord[d]) || !std::isfinite(particle.velocity[d]))
                    throw std::runtime_error("Non-finite recovery particle: " + filename.string());
            if (!domain.contains(particle.coord))
                throw std::runtime_error("Recovery particle outside the domain: " + filename.string());
            particles.add_particle(particle);
        }
        remaining -= batch;
    }
    timer.flat.m = size;
}

void write_recovery(const Field3d& fieldE, const Field3d& fieldB, const Species& species, int timestep) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);
    const RecoveryLock lock(RecoveryLock::Mode::Write);
    // Reject partial snapshots if writing stops before all payloads close.
    int64_t bytes = write_manifest({{"complete", false}});
    std::set<std::string> names;
    for (const Species::value_type& entry : species) {
        const ParticlesArray& particles = *entry.second;
        bytes += write_particles(particles, species_file(destination, particles.name()));
        names.insert(particles.name());
    }

    write_field_to_file(destination / "Fields/FieldE.backup", fieldE);
    write_field_to_file(destination / "Fields/FieldB.backup", fieldB);
    bytes += write_manifest({{"complete", true}, {"step", timestep}, {"species", names}});
    timer.flat.m = bytes + 6 * sizeof(int) + sizeof(double) * (int64_t(fieldE.capacity()) + fieldB.capacity());
}
