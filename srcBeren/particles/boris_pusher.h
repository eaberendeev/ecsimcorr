#pragma once

#include "Particle.h"
#include "boris_velocity.h"

namespace borisPusher {

inline void update_vEB(Particle& particle, const double qm, const Vector3R& E_p, const Vector3R& B_p, const double dt) {
    particle.velocity = updated_velocity(particle.velocity, dt * qm, E_p, B_p);
}

}   // namespace borisPusher
