#pragma once

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <type_traits>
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
// Sample may take (midpoint) for analytic/static checks, or (start, displacement)
// so grid fields can supply a discrete gradient along the step.
template <typename Sample>
Orbit push(const Vector3R& start, double parallel, double mu, double charge, double mass, double dt,
           const Sample& sample, const Orbit* initial_guess = nullptr) {
    const auto evaluate = [&](const Orbit& state) -> Orbit {
        Fields f;
        if constexpr (std::is_invocable_v<Sample, const Vector3R&, const Vector3R&>)
            f = sample(start, state.displacement);
        else
            f = sample(start + 0.5 * state.displacement);
        const double strength = f.magnetic.norm();
        if (!(strength > 0) || !std::isfinite(strength))
            throw std::runtime_error("DriftKinetic requires a nonzero guide field");
        const Vector3R b = f.magnetic / strength;
        const double u = 0.5 * (parallel + state.parallel);
        const Vector3R effective = f.magnetic + (mass * u / charge) * f.curl_direction;
        const double denominator = b.dot(effective);
        if (!(denominator > 1e-8 * strength))
            throw std::runtime_error("DriftKinetic singular parallel effective field");
        const Vector3R force = charge * f.electric - mu * f.grad_strength;
        const Vector3R velocity = (u * effective + force.cross(b) / charge) / denominator;
        return {dt * velocity, parallel + dt * force.dot(effective) / (mass * denominator)};
    };
    const auto converged = [](const Orbit& current, const Orbit& next) -> bool {
        return (next.displacement - current.displacement).norm() <= 1e-13 * (1 + next.displacement.norm()) &&
               std::abs(next.parallel - current.parallel) <= 1e-13 * (1 + std::abs(next.parallel));
    };

    Orbit guess = initial_guess ? *initial_guess : Orbit{{}, parallel};
    for (int iteration = 0; iteration < 20; ++iteration) {
        const Orbit next = evaluate(guess);
        if (converged(guess, next))
            return next;
        guess = next;
    }

    // Fallback to damped 4x4 finite-difference Newton when Picard stalls across
    // a grid gradient kink or in a stiff field.
    const auto residual_of = [&](const Orbit& state, Orbit& mapped) -> Eigen::Vector4d {
        mapped = evaluate(state);
        Eigen::Vector4d r;
        r[0] = state.displacement.x() - mapped.displacement.x();
        r[1] = state.displacement.y() - mapped.displacement.y();
        r[2] = state.displacement.z() - mapped.displacement.z();
        r[3] = state.parallel - mapped.parallel;
        return r;
    };
    Orbit mapped = guess;
    Eigen::Vector4d residual = residual_of(guess, mapped);
    if (converged(guess, mapped))
        return mapped;
    for (int iteration = 0; iteration < 16; ++iteration) {
        Eigen::Matrix4d jacobian;
        for (int col = 0; col < 4; ++col) {
            const double base = col < 3 ? guess.displacement[col] : guess.parallel;
            const double eps = 1e-7 * std::max(1.0, std::abs(base));
            Orbit perturbed = guess;
            if (col < 3)
                perturbed.displacement[col] += eps;
            else
                perturbed.parallel += eps;
            Orbit perturbed_mapped;
            const Eigen::Vector4d shifted = residual_of(perturbed, perturbed_mapped);
            jacobian.col(col) = (shifted - residual) / eps;
        }
        const Eigen::Vector4d step = jacobian.partialPivLu().solve(-residual);
        if (!step.allFinite())
            break;
        const double current_norm = residual.squaredNorm();
        double alpha = 1.0;
        bool accepted = false;
        for (int trial = 0; trial < 8; ++trial) {
            Orbit candidate = guess;
            candidate.displacement.x() += alpha * step[0];
            candidate.displacement.y() += alpha * step[1];
            candidate.displacement.z() += alpha * step[2];
            candidate.parallel += alpha * step[3];
            Orbit candidate_mapped;
            const Eigen::Vector4d candidate_residual = residual_of(candidate, candidate_mapped);
            if (converged(candidate, candidate_mapped))
                return candidate_mapped;
            if (candidate_residual.squaredNorm() < current_norm) {
                guess = candidate;
                mapped = candidate_mapped;
                residual = candidate_residual;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if (!accepted)
            break;
    }
    std::ostringstream message;
    message << "DriftKinetic midpoint did not converge, reduce Dt (|res|=" << residual.norm() << " dr=["
            << guess.displacement.x() << "," << guess.displacement.y() << "," << guess.displacement.z()
            << "] u0=" << parallel << " u=" << guess.parallel << " mu=" << mu << ")";
    throw std::runtime_error(message.str());
}
}   // namespace corr_drift
