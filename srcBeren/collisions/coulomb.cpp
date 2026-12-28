#include "collisions/coulomb.h"

#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <vector>

#include "core/vector3.h"
#include "runtime/env_options.h"
#include "runtime/logger.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"
#include "runtime/random.h"
#include "utils/sgs.h"

static inline double get_reduced_mass(double m1, double m2) {
    return m1 * m2 / (m1 + m2);
}

namespace {

// SplitMix64 finalizer: fast avalanche mixing of a 64-bit value.
inline uint64_t splitmix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

// FNV-1a over a species name, with a separator so (a,b) and (ab,"") differ.
inline uint64_t mix_name(const std::string& name, uint64_t h) {
    for (unsigned char c : name) {
        h ^= c;
        h *= 0x00000100000001B3ULL;
    }
    h ^= 0x1F;
    h *= 0x00000100000001B3ULL;
    return h;
}

// Derive a stable per-channel seed from the operator's base seed and the
// ordered species names.  This is what makes e-e, i-i and e-i use different
// streams (previously all operators started from seed 42) without relying on
// construction order or thread count.
inline uint64_t derive_stream_seed(uint64_t baseSeed, const std::string& name1, const std::string& name2) {
    const uint64_t channelHash = mix_name(name2, mix_name(name1, 0xCBF29CE484222325ULL));
    return splitmix64(channelHash ^ splitmix64(baseSeed));
}

// Per-cell, per-apply seed.  Mixing the apply index keeps successive timesteps
// statistically independent while remaining deterministic for any thread count.
inline uint64_t cell_stream_seed(uint64_t opSeed, uint64_t applyIndex, int cellIndex) {
    uint64_t x = opSeed ^ splitmix64(applyIndex + 0x9E3779B97F4A7C15ULL);
    return splitmix64(x + 0xD1B54A32D192ED03ULL * static_cast<uint64_t>(cellIndex + 1));
}

// Read on rank 0 and broadcast once so every rank agrees on collective logging;
// disabled statistics add only predictable branches to the pair loop.
bool collision_stats_enabled() {
    static const bool enabled = []() {
        int flag = Mpi::is_root() ? (envOptions::getenvParsed<bool>("COLLISION_STATS", false) ? 1 : 0) : 0;
        Mpi::bcast(flag, 0);
        return flag != 0;
    }();
    return enabled;
}

// Aggregate per-thread counters and print one compact line.  Thread times are
// recorded after each thread's `omp for nowait` chunk and before the implicit
// barrier at the end of the parallel region, so they exclude waiting (the flat
// timers, by contrast, include it).
void log_collision_stats(const std::string& label, const std::vector<CoulombCollisionStats>& threadStats,
                         const std::vector<double>& threadTimes, int nthreads, int numCells) {
    if (nthreads < 1) {
        return;
    }

    CoulombCollisionStats total;
    for (int t = 0; t < nthreads; ++t) {
        const CoulombCollisionStats& s = threadStats[t];
        total.pairs += s.pairs;
        total.variance_ge1 += s.variance_ge1;
        total.modu_small += s.modu_small;
        total.sum_var += s.sum_var;
        total.max_var = std::max(total.max_var, s.max_var);
        total.max_pairs_per_cell = std::max(total.max_pairs_per_cell, s.max_pairs_per_cell);
        total.cells_skipped += s.cells_skipped;
    }

    std::vector<double> times(threadTimes.begin(), threadTimes.begin() + nthreads);
    std::sort(times.begin(), times.end());
    double tMin = times.front();
    double tMax = times.back();
    const double tMedian = (nthreads % 2) ? times[nthreads / 2] : 0.5 * (times[nthreads / 2 - 1] + times[nthreads / 2]);

    // Every rank enters here identically because collision_stats_enabled() broadcasts rank 0's flag.
    Mpi::allreduce(total.pairs, Mpi::Op::Sum);
    Mpi::allreduce(total.variance_ge1, Mpi::Op::Sum);
    Mpi::allreduce(total.modu_small, Mpi::Op::Sum);
    Mpi::allreduce(total.sum_var, Mpi::Op::Sum);
    Mpi::allreduce(total.max_var, Mpi::Op::Max);
    Mpi::allreduce(total.max_pairs_per_cell, Mpi::Op::Max);
    Mpi::allreduce(total.cells_skipped, Mpi::Op::Sum);
    Mpi::allreduce(tMin, Mpi::Op::Min);
    Mpi::allreduce(tMax, Mpi::Op::Max);

    std::ostringstream os;
    os << std::scientific << std::setprecision(3);
    os << "COLLISION_STATS " << label << " cells=" << numCells << " threads=" << nthreads << " pairs=" << total.pairs
       << " var>=1=" << total.variance_ge1 << " modu<1e-30=" << total.modu_small << " sum_var=" << total.sum_var
       << " max_var=" << total.max_var << " max_pairs_per_cell=" << total.max_pairs_per_cell
       << " cells_skipped=" << total.cells_skipped << " t_min=" << tMin << " t_median=" << tMedian << " t_max=" << tMax
       << " max/median=" << (tMedian > 0.0 ? tMax / tMedian : 0.0);
    logger::info(os.str());
}

}   // namespace

// ============================================================================
// CoulombCollisionOperator
// ============================================================================

CoulombCollisionOperator::CoulombCollisionOperator(const std::string& species1, const std::string& species2, double n0,
                                                   double coulomb_log)
    : species1_name_(species1),
      species2_name_(species2),
      is_same_type_(species1 == species2),
      n0_(n0),
      coulomb_log_(coulomb_log),
      stream_seed_(derive_stream_seed(envOptions::collisionSeed(), species1, species2)) {
    if (!std::isfinite(n0_) || n0_ <= 0 || !std::isfinite(coulomb_log_) || coulomb_log_ < 0) {
        throw std::invalid_argument("Coulomb collision requires n0 > 0 and finite nonnegative lnL");
    }
}

std::string CoulombCollisionOperator::info() const {
    if (is_same_type_) {
        return "Coulomb(" + species1_name_ + "-" + species2_name_ + ", lnL=" + std::to_string(coulomb_log_) + ")";
    }
    return "Coulomb(" + species1_name_ + "-" + species2_name_ + ", lnL=" + std::to_string(coulomb_log_) + ")";
}

void CoulombCollisionOperator::bin_collide(Vector3R& v1, Vector3R& v2, double variance_numerator, double plasma_factor,
                                           double denominator_const, double variance_factor, double mu_over_m1,
                                           double mu_over_m2, std::uniform_real_distribution<double>& uniformDistr,
                                           std::normal_distribution<double>& normalDistr, LehmerEngine& rndEng,
                                           CoulombCollisionStats* stats) {
    const Vector3R u = v1 - v2;
    // In code units velocities are O(1), far from the range where hypot's
    // scaling matters; sqrt(dot) avoids hypot's divisions.
    const double modu = std::sqrt(u.dot(u));
    if (modu < 1.e-30) {
        if (stats) {
            ++stats->pairs;
            ++stats->modu_small;
        }
        return;
    }

    // Preserve the arithmetic order while hoisting cell/operator constants:
    //   vf * (A * (numerator / (C * u^3)))
    // A, C, numerator and vf are hoisted to operator/cell/pair-class level.
    const double denominator = denominator_const * modu * modu * modu;
    const double variance = variance_factor * (plasma_factor * (variance_numerator / denominator));
    if (stats) {
        ++stats->pairs;
        stats->sum_var += variance;
        stats->max_var = std::max(stats->max_var, variance);
        if (!(variance < 1.0)) {
            ++stats->variance_ge1;
        }
    }

    // Reuse one distribution object per thread.  param()/reset() reproduce the
    // state of a freshly constructed normal_distribution, so the RNG sequence
    // is identical to the old per-pair construction.
    normalDistr.param(std::normal_distribution<double>::param_type(0.0, std::sqrt(variance)));
    normalDistr.reset();
    const double sigma = (variance < 1.0) ? normalDistr(rndEng) : M_PI * uniformDistr(rndEng);
    const double sint = 2.0 * sigma / (1.0 + sigma * sigma);
    const double cost = 1.0 - 2.0 * sigma * sigma / (1.0 + sigma * sigma);

    const double phi = 2.0 * M_PI * uniformDistr(rndEng);
    const double cosp = cos(phi);
    const double sinp = sin(phi);
    const double up = sqrt(u.x() * u.x() + u.y() * u.y());
    const double one_minus_cost = 1.0 - cost;

    Vector3R du;
    // Two branches for the Takizuka-Abe rotation:
    //
    // Branch 1 (up ≈ 0): u is nearly parallel to z — rotate in XY plane.
    //   du_xy = modu * sin(θ) * (cos φ, sin φ),  du_z = -sign(u_z) * modu * (1 - cos θ)
    //   Result: |u'| = |u|, u' is rotated by θ isotropically around z.
    //
    // Branch 2 (general 3D): standard rotation of u by θ around an axis
    //   perpendicular to u at azimuth φ.  When up → 0, branch 2 approaches:
    //     dux ≈ modu * sin θ * cos(α + φ),  duy ≈ modu * sin θ * sin(α + φ)
    //   where α is the azimuth of the vanishing perpendicular component.
    //   Since φ ~ Uniform[0, 2π), the phase shift α is irrelevant —
    //   both branches give the same distribution.
    if (up < 1.e-16 * modu) {
        double sign_z = (u.z() >= 0.0) ? 1.0 : -1.0;
        du = Vector3R(modu * sint * cosp, modu * sint * sinp, -sign_z * modu * one_minus_cost);
    } else {
        // Hoist the two quotients (each is used by both components) instead of
        // doing four per-pair divisions.
        const double ux_over_up = u.x() / up;
        const double uy_over_up = u.y() / up;
        du = Vector3R(ux_over_up * u.z() * sint * cosp - uy_over_up * modu * sint * sinp - u.x() * one_minus_cost,
                      uy_over_up * u.z() * sint * cosp + ux_over_up * modu * sint * sinp - u.y() * one_minus_cost,
                      -up * sint * cosp - u.z() * one_minus_cost);
    }

    v1 += mu_over_m1 * du;
    v2 -= mu_over_m2 * du;
}

void CoulombCollisionOperator::collide_same_type(ParticlesArray& sp, double dt) {
    RECORD_TIMER;
    if (!std::isfinite(dt) || dt < 0) {
        throw std::invalid_argument("Coulomb timestep must be finite and nonnegative");
    }
    if (dt == 0) {
        return;
    }
    const double q = sp.charge();
    const double m1 = sp.mass();
    const int num_cells = sp.size();

    // Operator-level constants: previously recomputed (including pow and
    // several divisions) for every pair.
    const double wp3 = std::pow(SGS::get_plasma_freq(n0_), 3);
    constexpr double c3 = SGS::c * SGS::c * SGS::c;
    const double m = get_reduced_mass(m1, m1);
    const double plasma_factor = wp3 / (c3 * n0_);
    const double denominator_const = 8.0 * M_PI * m * m;
    const double charge_factor = coulomb_log_ * q * q * q * q;
    const double mu_over_m1 = m / m1;
    const double mu_over_m2 = m / m1;

    const bool statsOn = collision_stats_enabled();
    const int maxThreads = statsOn ? omp_get_max_threads() : 0;
    std::vector<CoulombCollisionStats> threadStats(maxThreads);
    std::vector<double> threadTimes(maxThreads);
    int threadsUsed = 1;

#pragma omp parallel
    {
        timer::FlatTimer ompTimer("OMP section");

        const int tid = omp_get_thread_num();
        CoulombCollisionStats threadStat;
        CoulombCollisionStats* statsPtr = statsOn ? &threadStat : nullptr;
        const double tStart = statsOn ? omp_get_wtime() : 0.0;

        std::uniform_real_distribution<double> uniformDistr(0.0, 1.0);
        std::normal_distribution<double> normalDistr;
        std::vector<int> indices;

#pragma omp for schedule(dynamic, 32) nowait
        for (int lc = 0; lc < sp.cells().local_size(); lc++) {
            const int pk = sp.cells().global_index(lc);
            ParticleBin& cell = sp.cells().data()[lc];
            const int N = static_cast<int>(cell.size());
            if (N < 2) {
                if (statsOn) {
                    ++threadStat.cells_skipped;
                }
                continue;
            }

            // Independent per-cell stream from a hash of (channel, apply, cell).
            LehmerEngine rndEng(cell_stream_seed(stream_seed_, apply_index_, pk));

            indices.resize(N);
            std::iota(indices.begin(), indices.end(), 0);

            const bool is_odd = (N % 2 == 1);
            const double n_density = N * sp.mpw();
            const double variance_numerator = charge_factor * n_density * dt;

            if (statsOn) {
                const int64_t cellPairs = is_odd ? int64_t{3} + (N - 3) / 2 : N / 2;
                threadStat.max_pairs_per_cell = std::max(threadStat.max_pairs_per_cell, cellPairs);
            }

            auto do_collide = [&](int i1, int i2, double variance_factor) {
                Vector3R v1 = cell.velocity(i1);
                Vector3R v2 = cell.velocity(i2);
                bin_collide(v1, v2, variance_numerator, plasma_factor, denominator_const, variance_factor, mu_over_m1,
                            mu_over_m2, uniformDistr, normalDistr, rndEng, statsPtr);
                cell.set_velocity(i1, v1);
                cell.set_velocity(i2, v2);
            };

            if (is_odd) {
                // Case 1b: first 3 particles form 3 pairs with variance_factor=0.5
                // Lazy Fisher-Yates for first 3 elements
                for (int k = 0; k < 3 && k < N; k++) {
                    std::uniform_int_distribution<int> dist(k, N - 1);
                    std::swap(indices[k], indices[dist(rndEng)]);
                }

                do_collide(indices[0], indices[1], 0.5);
                do_collide(indices[1], indices[2], 0.5);
                do_collide(indices[0], indices[2], 0.5);

                // Remaining pairs: lazy Fisher-Yates from index 3 onward
                for (int k = 3; k + 1 < N; k += 2) {
                    std::uniform_int_distribution<int> dist1(k, N - 1);
                    std::swap(indices[k], indices[dist1(rndEng)]);
                    std::uniform_int_distribution<int> dist2(k + 1, N - 1);
                    std::swap(indices[k + 1], indices[dist2(rndEng)]);
                    do_collide(indices[k], indices[k + 1], 1.0);
                }
            } else {
                // Case 1a: all pairs with variance_factor=1.0
                // Lazy Fisher-Yates: shuffle only as needed
                for (int k = 0; k + 1 < N; k += 2) {
                    std::uniform_int_distribution<int> dist1(k, N - 1);
                    std::swap(indices[k], indices[dist1(rndEng)]);
                    std::uniform_int_distribution<int> dist2(k + 1, N - 1);
                    std::swap(indices[k + 1], indices[dist2(rndEng)]);
                    do_collide(indices[k], indices[k + 1], 1.0);
                }
            }
        }

        // Record this thread's chunk time before the end-of-parallel barrier:
        // with nowait this excludes the time spent waiting for the slowest thread.
        if (statsOn) {
            threadTimes[tid] = omp_get_wtime() - tStart;
            threadStats[tid] = threadStat;
#pragma omp master
            threadsUsed = omp_get_num_threads();
        }
    }

    if (statsOn) {
        log_collision_stats(info(), threadStats, threadTimes, threadsUsed, num_cells);
    }

    // No master advance: the per-cell seed already depends on apply_index_.
    ++apply_index_;
}

void CoulombCollisionOperator::collide_diff_type(ParticlesArray& sp1, ParticlesArray& sp2, double dt) {
    RECORD_TIMER;
    if (!std::isfinite(dt) || dt < 0) {
        throw std::invalid_argument("Coulomb timestep must be finite and nonnegative");
    }
    if (sp1.cells().size() != sp2.cells().size()) {
        throw std::invalid_argument("Coulomb species must use the same grid");
    }
    // This binary rotation conserves physical momentum only for equal macro weights.
    const double weight_scale = std::max(std::abs(sp1.mpw()), std::abs(sp2.mpw()));
    if (std::abs(sp1.mpw() - sp2.mpw()) > 8 * std::numeric_limits<double>::epsilon() * weight_scale) {
        throw std::invalid_argument("Coulomb interspecies collisions require equal macroparticle weights");
    }
    if (dt == 0) {
        return;
    }
    const double q1 = sp1.charge();
    const double m1 = sp1.mass();
    const double q2 = sp2.charge();
    const double m2 = sp2.mass();
    const int num_cells = sp1.size();

    // Operator-level constants: previously recomputed (including pow and
    // several divisions) for every pair.
    const double wp3 = std::pow(SGS::get_plasma_freq(n0_), 3);
    constexpr double c3 = SGS::c * SGS::c * SGS::c;
    const double m = get_reduced_mass(m1, m2);
    const double plasma_factor = wp3 / (c3 * n0_);
    const double denominator_const = 8.0 * M_PI * m * m;
    const double charge_factor = coulomb_log_ * q1 * q1 * q2 * q2;
    const double mu_over_m1 = m / m1;
    const double mu_over_m2 = m / m2;

    const bool statsOn = collision_stats_enabled();
    const int maxThreads = statsOn ? omp_get_max_threads() : 0;
    std::vector<CoulombCollisionStats> threadStats(maxThreads);
    std::vector<double> threadTimes(maxThreads);
    int threadsUsed = 1;

#pragma omp parallel
    {
        timer::FlatTimer ompTimer("OMP section");

        const int tid = omp_get_thread_num();
        CoulombCollisionStats threadStat;
        CoulombCollisionStats* statsPtr = statsOn ? &threadStat : nullptr;
        const double tStart = statsOn ? omp_get_wtime() : 0.0;

        std::uniform_real_distribution<double> uniformDistr(0.0, 1.0);
        std::normal_distribution<double> normalDistr;
        std::vector<int> indices_large;
        std::vector<int> indices_small;

#pragma omp for schedule(dynamic, 32) nowait
        for (int lc = 0; lc < sp1.cells().local_size(); lc++) {
            const int pk = sp1.cells().global_index(lc);
            ParticleBin& cell1 = sp1.cells().data()[lc];
            ParticleBin& cell2 = sp2.cells().data()[lc];
            const int N1 = static_cast<int>(cell1.size());
            const int N2 = static_cast<int>(cell2.size());
            if (N1 == 0 || N2 == 0) {
                if (statsOn) {
                    ++threadStat.cells_skipped;
                }
                continue;
            }

            // Independent per-cell stream from a hash of (channel, apply, cell).
            LehmerEngine rndEng(cell_stream_seed(stream_seed_, apply_index_, pk));

            const bool sp1_is_larger = (N1 >= N2);
            const int N_large = sp1_is_larger ? N1 : N2;
            const int N_small = sp1_is_larger ? N2 : N1;

            if (statsOn) {
                threadStat.max_pairs_per_cell = std::max(threadStat.max_pairs_per_cell, int64_t{N_large});
            }

            indices_large.resize(N_large);
            std::iota(indices_large.begin(), indices_large.end(), 0);

            indices_small.resize(N_small);
            std::iota(indices_small.begin(), indices_small.end(), 0);

            // Lazy Fisher-Yates for the large array
            // For the small array, we cycle through deterministically (Takizuka Case 2)
            const int r = N_large % N_small;
            const int quot = N_large / N_small;
            const int first_group_size = r * (quot + 1);

            // Shuffle the large array lazily as we iterate
            // Shuffle the small array once (full, since all get reused)
            for (int k = 0; k < N_small; k++) {
                std::uniform_int_distribution<int> dist(k, N_small - 1);
                std::swap(indices_small[k], indices_small[dist(rndEng)]);
            }

            const double n1_density = N1 * sp1.mpw();
            const double n2_density = N2 * sp2.mpw();
            const double variance_numerator = charge_factor * std::min(n1_density, n2_density) * dt;

            for (int first_ind = 0; first_ind < N_large; first_ind++) {
                // Lazy Fisher-Yates for large array
                std::uniform_int_distribution<int> dist(first_ind, N_large - 1);
                std::swap(indices_large[first_ind], indices_large[dist(rndEng)]);

                // Determine partner from small array (Takizuka Case 2 mapping)
                int second_ind;
                if (first_ind < first_group_size) {
                    second_ind = first_ind / (quot + 1);
                } else {
                    second_ind = r + (first_ind - first_group_size) / quot;
                }

                int idx1, idx2;
                if (sp1_is_larger) {
                    idx1 = indices_large[first_ind];
                    idx2 = indices_small[second_ind];
                } else {
                    idx1 = indices_small[second_ind];
                    idx2 = indices_large[first_ind];
                }

                Vector3R v1 = cell1.velocity(idx1);
                Vector3R v2 = cell2.velocity(idx2);
                bin_collide(v1, v2, variance_numerator, plasma_factor, denominator_const, 1.0, mu_over_m1, mu_over_m2,
                            uniformDistr, normalDistr, rndEng, statsPtr);
                cell1.set_velocity(idx1, v1);
                cell2.set_velocity(idx2, v2);
            }
        }

        if (statsOn) {
            threadTimes[tid] = omp_get_wtime() - tStart;
            threadStats[tid] = threadStat;
#pragma omp master
            threadsUsed = omp_get_num_threads();
        }
    }

    if (statsOn) {
        log_collision_stats(info(), threadStats, threadTimes, threadsUsed, num_cells);
    }

    // No master advance: the per-cell seed already depends on apply_index_.
    ++apply_index_;
}

void CoulombCollisionOperator::apply(Species& species, double dt) {
    RECORD_TIMER;
    if (is_same_type_) {
        ParticlesArray* sp = find_species(species, species1_name_);
        if (!sp) {
            std::cerr << "CoulombCollision: species '" << species1_name_ << "' not found\n";
            return;
        }
        collide_same_type(*sp, dt);
    } else {
        ParticlesArray* sp1 = find_species(species, species1_name_);
        ParticlesArray* sp2 = find_species(species, species2_name_);
        if (!sp1 || !sp2) {
            std::cerr << "CoulombCollision: species '" << species1_name_ << "' or '" << species2_name_
                      << "' not found\n";
            return;
        }
        collide_diff_type(*sp1, *sp2, dt);
    }
}
