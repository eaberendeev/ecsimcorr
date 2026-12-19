#pragma once

#include <cmath>
#include <stdexcept>
#include <vector>

#include "core/vector3.h"

namespace corr_drift {
struct Fields {
    Vector3R electric;
    Vector3R magnetic;
    Vector3R grad_strength;
    Vector3R curl_direction;
};

struct Orbit {
    Vector3R displacement;
    double parallel;
};

// Particle order stays fixed between trial paths and the final work
// correction. Reuse storage across steps, rebuilding offsets after rebinning.
struct Endpoint {
    Vector3R position;
    double parallel;
    double mu;
};

struct Paths {
    std::vector<size_t> first;
    std::vector<Endpoint> endpoints;
    std::vector<double> parallel_energy;
    std::vector<double> energy_change;
};

// Normalized c=1. mu is energy per unit field, not divided by mass.
// Solve for the slow displacement and parallel speed at the same midpoint.
template <typename Sample>
Orbit push(const Vector3R& start, double parallel, double mu, double charge, double mass, double dt,
           const Sample& sample, const Orbit* initial_guess = nullptr) {
    Orbit guess = initial_guess ? *initial_guess : Orbit{{}, parallel};
    for (int iteration = 0; iteration < 32; ++iteration) {
        const Fields f = sample(start + 0.5 * guess.displacement);
        const double strength = f.magnetic.norm();
        if (!(strength > 0) || !std::isfinite(strength))
            throw std::runtime_error("DriftKinetic requires a nonzero guide field");
        const Vector3R b = f.magnetic / strength;
        const double u = 0.5 * (parallel + guess.parallel);
        const Vector3R effective = f.magnetic + (mass * u / charge) * f.curl_direction;
        const double denominator = b.dot(effective);
        if (!(denominator > 1e-8 * strength))
            throw std::runtime_error("DriftKinetic singular parallel effective field");
        const Vector3R force = charge * f.electric - mu * f.grad_strength;
        const Vector3R velocity = (u * effective + force.cross(b) / charge) / denominator;
        const Orbit next{dt * velocity, parallel + dt * force.dot(effective) / (mass * denominator)};
        if ((next.displacement - guess.displacement).norm() <= 1e-13 * (1 + next.displacement.norm()) &&
            std::abs(next.parallel - guess.parallel) <= 1e-13 * (1 + std::abs(next.parallel)))
            return next;
        guess = next;
    }
    throw std::runtime_error("DriftKinetic midpoint did not converge, reduce Dt");
}
}   // namespace corr_drift
