// Author: Evgeny Berendeev
// Email: evgeny.berendeev@gmail.com
// Copyright: (C) 2023, for licensing details see the LICENSE file

#pragma once

#include <nlohmann/json.hpp>
#include <optional>

#include "particles/particle_array.h"
#include "utils/containers.h"

// Held across field and species restoration so a writer cannot replace any
// part of the checkpoint until all components have been loaded.
class RecoveryLock {
   public:
    enum class Mode { Read, Write };
    explicit RecoveryLock(Mode mode);
    ~RecoveryLock();
    RecoveryLock(const RecoveryLock&) = delete;
    RecoveryLock& operator=(const RecoveryLock&) = delete;

   private:
    int fd_;
};

nlohmann::json read_recovery_manifest(int timestep, const nlohmann::json& particles);
void read_fields_from_recovery(Field3d& fieldE, Field3d& fieldB);
void read_particles_from_recovery(ParticlesArray& particles, bool versioned);
void write_recovery(const Field3d& fieldE, const Field3d& fieldB, const Species& species, int timestep,
                    std::optional<double> pending_dt);
