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
#include <iterator>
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

constexpr int particle_format = 1;

std::string particle_header(const std::string& name) {
    return "Beren3D particles " + std::to_string(particle_format) + " " + std::to_string(sizeof(Particle)) + " " +
           name + "\n";
}

int64_t write_particles(const ParticlesArray& particles, const std::filesystem::path& filename) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);
    const int64_t count = particles.get_total_num_of_particles();
    const std::string header = particle_header(particles.name());

    std::ofstream file(filename, std::ios::binary);
    file << header;
    file.write(reinterpret_cast<const char*>(&count), sizeof(count));
    for (int cell = 0; cell < particles.size(); ++cell) {
        const std::vector<Particle>& bucket = particles(cell);
        if (!bucket.empty())
            file.write(reinterpret_cast<const char*>(bucket.data()), bucket.size() * sizeof(Particle));
    }
    close_output(file, filename);
    const int64_t bytes = header.size() + sizeof(count) + count * sizeof(Particle);
    timer.flat.m = bytes;
    return bytes;
}

int64_t read_particle_count(std::ifstream& file, std::streamoff size, const std::filesystem::path& filename,
                            const std::string& name, bool versioned) {
    int64_t count = 0;
    if (versioned) {
        const std::string expected = particle_header(name);
        std::string header(expected.size(), '\0');
        file.read(header.data(), std::ssize(header));
        if (!file || header != expected)
            throw std::runtime_error("Invalid recovery particle header: " + filename.string());
        file.read(reinterpret_cast<char*>(&count), sizeof(count));
    } else {
        int32_t legacy_count = 0;
        file.read(reinterpret_cast<char*>(&legacy_count), sizeof(legacy_count));
        count = legacy_count;
    }
    const std::streamoff payload_start = file.tellg();
    constexpr std::streamoff record_size = sizeof(Particle);
    if (!file || count < 0 || payload_start < 0 || size < payload_start || (size - payload_start) % record_size != 0 ||
        count != (size - payload_start) / record_size)
        throw std::runtime_error("Invalid recovery particle count or payload size: " + filename.string());
    return count;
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

nlohmann::json read_recovery_manifest(int timestep, const nlohmann::json& particles) {
    const std::filesystem::path filename = source / manifest;
    if (!std::filesystem::exists(filename))
        return nlohmann::json::object();   // Legacy snapshot without a manifest.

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
    const nlohmann::json::const_iterator format = checkpoint.find("particle_format");
    if (format != checkpoint.end() && (!format->is_number_integer() || *format != particle_format))
        throw std::runtime_error("Unsupported recovery particle format: " + filename.string());
    return checkpoint;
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

void read_particles_from_recovery(ParticlesArray& particles, bool versioned) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);
    const std::filesystem::path directory = source / "Particles";
    const std::filesystem::path flat = directory / (particles.name() + ".backup");
    if (!versioned && std::filesystem::exists(flat))
        throw std::runtime_error("Missing particle_format for " + flat.string());
    const std::filesystem::path filename = versioned ? flat : directory / particles.name() / flat.filename();
    std::ifstream file(filename, std::ios::binary | std::ios::ate);
    if (!file)
        throw std::runtime_error("Cannot open recovery particles: " + filename.string());
    const std::streamoff size = file.tellg();
    file.seekg(0);
    const int64_t count = read_particle_count(file, size, filename, particles.name(), versioned);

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

void write_recovery(const Field3d& fieldE, const Field3d& fieldB, const Species& species, int timestep,
                    std::optional<double> pending_dt) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);
    const RecoveryLock lock(RecoveryLock::Mode::Write);
    // Reject partial snapshots if writing stops before all payloads close.
    int64_t bytes = write_manifest({{"complete", false}});
    std::set<std::string> names;
    for (const Species::value_type& entry : species) {
        const ParticlesArray& particles = *entry.second;
        bytes += write_particles(particles, destination / "Particles" / (particles.name() + ".backup"));
        names.insert(particles.name());
    }

    write_field_to_file(destination / "Fields/FieldE.backup", fieldE);
    write_field_to_file(destination / "Fields/FieldB.backup", fieldB);
    nlohmann::json checkpoint = {
        {"complete", true}, {"step", timestep}, {"species", names}, {"particle_format", particle_format}};
    if (pending_dt)
        checkpoint["pending_dt"] = *pending_dt;
    bytes += write_manifest(checkpoint);
    timer.flat.m = bytes + 6 * sizeof(int) + sizeof(double) * (int64_t(fieldE.capacity()) + fieldB.capacity());
}
