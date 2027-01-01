/**
 * @file collisions_with_neutrals.cpp
 * @author Morozov O. P.
 * @brief Implements neutral collision calculations and data export helpers.
 */
#include "collisions/neutral/collisions_with_neutrals.h"

#include <omp.h>

#include <algorithm>
#include <iostream>

#include "collisions/neutral/collision_kinematics.h"
#include "collisions/neutral/collision_processing.h"

namespace {
// Модель поддерживает только e- и H+ в водороде; масса задана в единицах m_e.
// Порог выбирает электронные сечения, а не определяет вид произвольной частицы:
// позитроны и другие частицы вне области применимости этого ядра.
bool uses_electron_projectile_model(double mcp) {
    return mcp < 2.0;
}
}   // namespace

std::pair<double, double> ColliderWithNeutrals::compute_frequencies(const Vector3R& vcp, const Vector3R& vn, double mcp,
                                                                    double nn) {
    const bool is_electron = uses_electron_projectile_model(mcp);

    Vector3R v_rel = vcp - vn;
    double E = compute_energy(v_rel, mcp);
    double v_mod = compute_velocity(E, mcp);

    double ionization_freq = 0.0;
    double cx_freq = 0.0;

    if (is_electron) {
        if (process_options.electron_ionization) {
            ionization_freq = v_mod * nn * Sigma_e(E);
        }
    } else {
        if (process_options.proton_ionization) {
            ionization_freq = v_mod * nn * Sigma_p(E);
        }
        if (process_options.proton_charge_exchange) {
            cx_freq = v_mod * nn * Sigma_cx(E);
        }
        profiler.add_sigma_sample(Sigma_p(E), Sigma_cx(E));
    }

    return {ionization_freq, cx_freq};
}

double ColliderWithNeutrals::total_collision_frequency(const Vector3R& vcp, const Vector3R& vn, double mcp, double nn) {
    auto [ionization_freq, cx_freq] = compute_frequencies(vcp, vn, mcp, nn);
    return ionization_freq + cx_freq;
}

namespace {
class ScopedNs {
   public:
    explicit ScopedNs(std::uint64_t& total) noexcept : total_(total), start_(Clock::now()) {
    }

    ~ScopedNs() {
        total_ += static_cast<std::uint64_t>(
            std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start_).count());
    }

    ScopedNs(const ScopedNs&) = delete;
    ScopedNs& operator=(const ScopedNs&) = delete;

   private:
    using Clock = std::chrono::high_resolution_clock;

    std::uint64_t& total_;
    Clock::time_point start_;
};
}   // namespace

std::tuple<bool, Vector3R, Vector3R> ColliderWithNeutrals::collision_with_neutral(Vector3R& vcp, Vector3R& vn,
                                                                                  double mcp, double mn, double nn,
                                                                                  double dt, double freq_max) {
    const ScopedNs total_timer(profiler.time_total_ns);
    profiler.calls += 1;

    const bool is_electron = uses_electron_projectile_model(mcp);

    // ----------------- NULL_COLLISION scheme -----------------
    if (scheme_mode == CollisionScheme::NULL_COLLISION) {
        double P_null_collision = 0.0;
        {
            const ScopedNs timer(profiler.time_compute_prob_ns);
            P_null_collision = compute_collision_probability(freq_max, dt);
        }

        bool happened = false;
        {
            const ScopedNs timer(profiler.time_check_collision_ns);
            happened = check_collision(P_null_collision);
        }
        if (!happened) {
            return {false, vcp, vn};
        }

        double ionization_freq = 0.0;
        double cx_freq = 0.0;
        {
            const ScopedNs timer(profiler.time_compute_freq_ns);
            std::tie(ionization_freq, cx_freq) = compute_frequencies(vcp, vn, mcp, nn);
        }
        profiler.add_freq_sample(ionization_freq, cx_freq, P_null_collision);

        CollisionType collision_type = CollisionType::NULL_COLLISION;
        {
            const ScopedNs timer(profiler.time_select_type_ns);
            const double effective_freq_max = std::max(freq_max, ionization_freq + cx_freq);
            collision_type = select_collision_type(is_electron, ionization_freq, cx_freq, effective_freq_max);
        }

        const ScopedNs timer(profiler.time_process_collision_ns);
        return process_collision(collision_type, is_electron, vcp, vn, mcp, mn);
    }

    // ----------------- PHYSICAL_ONLY or other physical scheme -----------------
    double ionization_freq = 0.0;
    double cx_freq = 0.0;
    {
        const ScopedNs timer(profiler.time_compute_freq_ns);
        std::tie(ionization_freq, cx_freq) = compute_frequencies(vcp, vn, mcp, nn);
    }

    const double total_freq = ionization_freq + cx_freq;
    if (total_freq <= 0.0) {
        profiler.add_freq_sample(ionization_freq, cx_freq, 0.0);
        return {false, vcp, vn};
    }

    double P_collision = 0.0;
    {
        const ScopedNs timer(profiler.time_compute_prob_ns);
        P_collision = compute_collision_probability(total_freq, dt);
    }
    profiler.add_freq_sample(ionization_freq, cx_freq, P_collision);

    bool collided = false;
    {
        const ScopedNs timer(profiler.time_check_collision_ns);
        collided = check_collision(P_collision);
    }
    if (!collided) {
        return {false, vcp, vn};
    }

    CollisionType collision_type = CollisionType::NULL_COLLISION;
    {
        const ScopedNs timer(profiler.time_select_type_ns);
        collision_type = select_collision_type(is_electron, ionization_freq, cx_freq, total_freq);
    }

    const ScopedNs timer(profiler.time_process_collision_ns);
    return process_collision(collision_type, is_electron, vcp, vn, mcp, mn);
}

// Функция проверки, произошло ли столкновение
bool ColliderWithNeutrals::check_collision(double P_collision) {
    if (P_collision <= 1.e-16) {
        return false;
    }
    // если P >= 1.0, сразу true (без генерации)
    if (P_collision >= 1.0) {
        return true;
    }
    const double u = rng_uniform01();
    return u < P_collision;
}

// Функция выбора типа столкновения
CollisionType ColliderWithNeutrals::select_collision_type(bool is_electron, double ionization_freq, double cx_freq,
                                                          double freq_bound) {
    if (freq_bound <= 0.0) {
        return CollisionType::NULL_COLLISION;
    }

    const double r = rng_uniform01() * freq_bound;
    if (r < ionization_freq) {
        return CollisionType::IONIZATION;
    }
    if (r < ionization_freq + cx_freq && !is_electron) {
        return CollisionType::CHARGE_EXCHANGE;
    }
    return CollisionType::NULL_COLLISION;
}
