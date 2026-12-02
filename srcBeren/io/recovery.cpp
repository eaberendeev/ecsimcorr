// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#include "io/recovery.h"

#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>

#include <cerrno>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <system_error>

#include "io/field_io.h"

namespace {
const std::filesystem::path source = "../Recovery";
const std::filesystem::path destination = "Recovery";
constexpr char manifest[] = "checkpoint.json";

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

void write_particles(const ParticlesArray& particles, const std::string& filename) {
    const int64_t total = particles.get_total_num_of_particles();
    if (total > std::numeric_limits<int>::max())
        throw std::runtime_error("Too many particles for recovery format: " + filename);
    const int count = static_cast<int>(total);
    std::ofstream file(filename, std::ios::binary);
    file.write(reinterpret_cast<const char*>(&count), sizeof(count));
    for (int cell = 0; cell < particles.size(); ++cell) {
        const std::vector<Particle>& bucket = particles(cell);
        if (!bucket.empty())
            file.write(reinterpret_cast<const char*>(bucket.data()), bucket.size() * sizeof(Particle));
    }
    close_output(file, filename);
}

void write_manifest(const nlohmann::json& state) {
    const std::string filename = (destination / manifest).string();
    std::ofstream file(filename);
    file << state << '\n';
    close_output(file, filename);
}
}   // namespace

RecoveryReadLock::RecoveryReadLock(int timestep, const nlohmann::json& particles)
    : fd_(lock_directory(source, LOCK_SH)) {
    try {
        validate_manifest(timestep, particles);
    } catch (...) {
        close(fd_);
        throw;
    }
}

RecoveryReadLock::~RecoveryReadLock() {
    close(fd_);
}

void read_fields_from_recovery(Field3d& fieldE, Field3d& fieldB) {
    read_field_from_file((source / "Fields/FieldE.backup").string(), fieldE);
    read_field_from_file((source / "Fields/FieldB.backup").string(), fieldB);
}

void read_particles_from_recovery(ParticlesArray* particles) {
    const std::string filename = species_file(source, particles->name()).string();
    std::ifstream file(filename, std::ios::binary | std::ios::ate);
    if (!file)
        throw std::runtime_error("Cannot open recovery particles: " + filename);
    const std::streamoff size = file.tellg();
    file.seekg(0);
    int count = 0;
    file.read(reinterpret_cast<char*>(&count), sizeof(count));
    if (!file || count < 0 ||
        size != std::streamoff(sizeof(count)) + std::streamoff(count) * std::streamoff(sizeof(Particle)))
        throw std::runtime_error("Invalid recovery particle count or payload size: " + filename);

    const Domain& domain = particles->get_domain();
    for (int i = 0; i < count; ++i) {
        Particle particle;
        file.read(reinterpret_cast<char*>(&particle), sizeof(Particle));
        if (!file)
            throw std::runtime_error("Truncated recovery particles: " + filename);
        for (int d = 0; d < 3; ++d)
            if (!std::isfinite(particle.coord[d]) || !std::isfinite(particle.velocity[d]))
                throw std::runtime_error("Non-finite recovery particle: " + filename);
        if (!domain.contains(particle.coord))
            throw std::runtime_error("Recovery particle outside the domain: " + filename);
        particles->add_particle(particle);
    }
    std::cout << "Recovery " << particles->name() << " from file " << filename << '\n';
}

void write_recovery(const Field3d& fieldE, const Field3d& fieldB, const Species& species, int timestep) {
    const int fd = lock_directory(destination, LOCK_EX);
    try {
        // If writing stops before all payloads close, a reader must fail
        // instead of accepting a combination of old and new files.
        write_manifest({{"complete", false}});
        std::set<std::string> names;
        for (const Species::value_type& entry : species) {
            const ParticlesArray& particles = *entry.second;
            const std::string& name = particles.name();
            write_particles(particles, species_file(destination, name).string());
            names.insert(name);
        }
        write_field_to_file((destination / "Fields/FieldE.backup").string(), fieldE);
        write_field_to_file((destination / "Fields/FieldB.backup").string(), fieldB);
        write_manifest({{"complete", true}, {"step", timestep}, {"species", names}});
    } catch (...) {
        close(fd);
        throw;
    }
    close(fd);
    std::cout << "Backup mesh and particles at step " << timestep << '\n';
}
