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

std::tuple<bool, Vector3R, Vector3R> ColliderWithNeutrals::collision_with_neutral(Vector3R& vcp, Vector3R& vn,
                                                                                  double mcp, double mn, double nn,
                                                                                  double dt, double freq_max) {
    using clock = std::chrono::high_resolution_clock;
    auto t_start_total = clock::now();
    profiler.calls += 1;

    bool is_electron = uses_electron_projectile_model(mcp);

    // ----------------- NULL_COLLISION scheme -----------------
    if (scheme_mode == CollisionScheme::NULL_COLLISION) {
        // compute probability for null collision (timed)
        double P_null_collision;
        {
            auto t_cp_s = clock::now();
            P_null_collision = compute_collision_probability(freq_max, dt);
            auto t_cp_e = clock::now();
            profiler.time_compute_prob_ns +=
                std::chrono::duration_cast<std::chrono::nanoseconds>(t_cp_e - t_cp_s).count();
        }

        // check collision (timed)
        bool happened;
        {
            auto t_check_s = clock::now();
            happened = check_collision(P_null_collision);
            auto t_check_e = clock::now();
            profiler.time_check_collision_ns +=
                std::chrono::duration_cast<std::chrono::nanoseconds>(t_check_e - t_check_s).count();
        }

        if (!happened) {
            auto t_end_total = clock::now();
            profiler.time_total_ns +=
                std::chrono::duration_cast<std::chrono::nanoseconds>(t_end_total - t_start_total).count();
            return {false, vcp, vn};
        }

        // If happened -> compute frequencies (timed)
        double ionization_freq = 0.0, cx_freq = 0.0;
        {
            auto t_cf0 = clock::now();
            std::tie(ionization_freq, cx_freq) = compute_frequencies(vcp, vn, mcp, nn);
            auto t_cf1 = clock::now();
            profiler.time_compute_freq_ns +=
                std::chrono::duration_cast<std::chrono::nanoseconds>(t_cf1 - t_cf0).count();
        }

        // record sample: P used here = P_null_collision (probability that was
        // checked)
        profiler.add_freq_sample(ionization_freq, cx_freq, P_null_collision);

        // select collision type (timed)
        CollisionType collision_type;
        {
            auto t_sel_s = clock::now();
            double effective_freq_max = std::max(freq_max, ionization_freq + cx_freq);
            collision_type = select_collision_type(is_electron, ionization_freq, cx_freq, effective_freq_max);
            auto t_sel_e = clock::now();
            profiler.time_select_type_ns +=
                std::chrono::duration_cast<std::chrono::nanoseconds>(t_sel_e - t_sel_s).count();
        }

        // process collision (timed)
        std::tuple<bool, Vector3R, Vector3R> result;
        {
            auto t_proc_s = clock::now();
            result = process_collision(collision_type, is_electron, vcp, vn, mcp, mn);
            auto t_proc_e = clock::now();
            profiler.time_process_collision_ns +=
                std::chrono::duration_cast<std::chrono::nanoseconds>(t_proc_e - t_proc_s).count();
        }

        auto t_end_total = clock::now();
        profiler.time_total_ns +=
            std::chrono::duration_cast<std::chrono::nanoseconds>(t_end_total - t_start_total).count();
        return result;
    }

    // ----------------- PHYSICAL_ONLY or other physical scheme
    // ----------------- compute frequencies first (timed)
    double ionization_freq = 0.0, cx_freq = 0.0;
    {
        auto t_cf0 = clock::now();
        std::tie(ionization_freq, cx_freq) = compute_frequencies(vcp, vn, mcp, nn);
        auto t_cf1 = clock::now();
        profiler.time_compute_freq_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(t_cf1 - t_cf0).count();
    }

    double total_freq = ionization_freq + cx_freq;
    if (total_freq <= 0.0) {
        // record sample with P = 0 (frequencies were computed)
        profiler.add_freq_sample(ionization_freq, cx_freq, 0.0);

        auto t_end_total = clock::now();
        profiler.time_total_ns +=
            std::chrono::duration_cast<std::chrono::nanoseconds>(t_end_total - t_start_total).count();
        return {false, vcp, vn};
    }

    // compute collision probability (timed)
    double P_collision;
    {
        auto t_cp_s = clock::now();
        P_collision = compute_collision_probability(total_freq, dt);
        auto t_cp_e = clock::now();
        profiler.time_compute_prob_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(t_cp_e - t_cp_s).count();
    }

    // record sample (we computed frequencies, use P_collision)
    profiler.add_freq_sample(ionization_freq, cx_freq, P_collision);

    // check collision (timed)
    bool collided;
    {
        auto t_check_s = clock::now();
        collided = check_collision(P_collision);
        auto t_check_e = clock::now();
        profiler.time_check_collision_ns +=
            std::chrono::duration_cast<std::chrono::nanoseconds>(t_check_e - t_check_s).count();
    }

    if (!collided) {
        auto t_end_total = clock::now();
        profiler.time_total_ns +=
            std::chrono::duration_cast<std::chrono::nanoseconds>(t_end_total - t_start_total).count();
        return {false, vcp, vn};
    }

    // select collision type (timed)
    CollisionType collision_type;
    {
        auto t_sel_s = clock::now();
        collision_type = select_collision_type(is_electron, ionization_freq, cx_freq, total_freq);
        auto t_sel_e = clock::now();
        profiler.time_select_type_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(t_sel_e - t_sel_s).count();
    }

    // process collision (timed)
    std::tuple<bool, Vector3R, Vector3R> result;
    {
        auto t_proc_s = clock::now();
        result = process_collision(collision_type, is_electron, vcp, vn, mcp, mn);
        auto t_proc_e = clock::now();
        profiler.time_process_collision_ns +=
            std::chrono::duration_cast<std::chrono::nanoseconds>(t_proc_e - t_proc_s).count();
    }

    auto t_end_total = clock::now();
    profiler.time_total_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(t_end_total - t_start_total).count();

    return result;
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
