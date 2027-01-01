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

    // CollisionStats is a config-level option uniform across MPI ranks.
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

// Per-thread working state for cell collision loops.
struct CollisionWorker {
    std::uniform_real_distribution<double> uniform{0.0, 1.0};
    std::normal_distribution<double> normal;
    std::vector<int> first;
    std::vector<int> second;
    CoulombCollisionStats counters;
    CoulombCollisionStats* stats = nullptr;
};

template <class CellBody>
void for_each_cell(int local_cells, int num_cells, bool stats_on, const std::string& label, CellBody body) {
    const int maxThreads = stats_on ? omp_get_max_threads() : 0;
    std::vector<CoulombCollisionStats> threadStats(maxThreads);
    std::vector<double> threadTimes(maxThreads);
    int threadsUsed = 1;

#pragma omp parallel
    {
        timer::FlatTimer ompTimer("OMP section");
        const int tid = omp_get_thread_num();
        const double tStart = stats_on ? omp_get_wtime() : 0.0;
        CollisionWorker worker;
        worker.stats = stats_on ? &worker.counters : nullptr;

#pragma omp for schedule(dynamic, 32) nowait
        for (int lc = 0; lc < local_cells; ++lc) {
            body(lc, worker);
        }

        // Record this thread's chunk time before the end-of-parallel barrier:
        // with nowait this excludes the time spent waiting for the slowest thread.
        if (stats_on) {
            threadTimes[tid] = omp_get_wtime() - tStart;
            threadStats[tid] = worker.counters;
#pragma omp master
            threadsUsed = omp_get_num_threads();
        }
    }

    if (stats_on) {
        log_collision_stats(label, threadStats, threadTimes, threadsUsed, num_cells);
    }
}

void shuffle_one(std::vector<int>& v, int k, LehmerEngine& rng) {
    std::uniform_int_distribution<int> dist(k, static_cast<int>(v.size()) - 1);
    std::swap(v[k], v[dist(rng)]);
}

void reset_indices(std::vector<int>& v, int n) {
    v.resize(n);
    std::iota(v.begin(), v.end(), 0);
}

// Takizuka-Abe pairing inside one species: collide(i, j, variance_factor).
template <class Collide>
void for_each_pair_same(int n, LehmerEngine& rng, std::vector<int>& idx, Collide collide) {
    reset_indices(idx, n);
    int start = 0;
    if (n % 2 == 1) {
        // Odd count (Case 1b): first three particles form three half-strength pairs.
        for (int k = 0; k < 3; ++k) {
            shuffle_one(idx, k, rng);
        }
        collide(idx[0], idx[1], 0.5);
        collide(idx[1], idx[2], 0.5);
        collide(idx[0], idx[2], 0.5);
        start = 3;
    }
    for (int k = start; k + 1 < n; k += 2) {
        shuffle_one(idx, k, rng);
        shuffle_one(idx, k + 1, rng);
        collide(idx[k], idx[k + 1], 1.0);
    }
}

// Takizuka-Abe pairing between species (Case 2): every particle of the larger set
// collides once, those of the smaller set are reused. collide(i1, i2).
template <class Collide>
void for_each_pair_diff(int n1, int n2, LehmerEngine& rng, std::vector<int>& large, std::vector<int>& small,
                        Collide collide) {
    const bool first_is_larger = n1 >= n2;
    const int n_large = first_is_larger ? n1 : n2;
    const int n_small = first_is_larger ? n2 : n1;
    reset_indices(large, n_large);
    reset_indices(small, n_small);

    const int rem = n_large % n_small;
    const int quot = n_large / n_small;
    const int first_group_size = rem * (quot + 1);
    for (int k = 0; k < n_small; ++k) {
        shuffle_one(small, k, rng);
    }
    for (int k = 0; k < n_large; ++k) {
        shuffle_one(large, k, rng);
        const int partner = k < first_group_size ? k / (quot + 1) : rem + (k - first_group_size) / quot;
        const int i = large[k];
        const int j = small[partner];
        collide(first_is_larger ? i : j, first_is_larger ? j : i);
    }
}

}   // namespace

// ============================================================================
// CoulombCollisionOperator
// ============================================================================

CoulombCollisionOperator::CoulombCollisionOperator(const std::string& species1, const std::string& species2, double n0,
                                                   double coulomb_log, bool stats_enabled)
    : species1_name_(species1),
      species2_name_(species2),
      is_same_type_(species1 == species2),
      stats_enabled_(stats_enabled),
      n0_(n0),
      coulomb_log_(coulomb_log),
      stream_seed_(derive_stream_seed(envOptions::collisionSeed(), species1, species2)) {
    if (!std::isfinite(n0_) || n0_ <= 0 || !std::isfinite(coulomb_log_) || coulomb_log_ < 0) {
        throw std::invalid_argument("Coulomb collision requires n0 > 0 and finite nonnegative lnL");
    }
}

std::string CoulombCollisionOperator::info() const {
    return "Coulomb(" + species1_name_ + "-" + species2_name_ + ", lnL=" + std::to_string(coulomb_log_) + ")";
}

void CoulombCollisionOperator::bin_collide(Vector3R& v1, Vector3R& v2, double variance_numerator,
                                           double variance_factor, const PairConstants& constants,
                                           std::uniform_real_distribution<double>& uniformDistr,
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
    const double denominator = constants.denominator_const * modu * modu * modu;
    const double variance = variance_factor * (constants.plasma_factor * (variance_numerator / denominator));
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
        const double sign_z = (u.z() >= 0.0) ? 1.0 : -1.0;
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

    v1 += constants.mu_over_m1 * du;
    v2 -= constants.mu_over_m2 * du;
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

    const double wp3 = std::pow(SGS::get_plasma_freq(n0_), 3);
    constexpr double c3 = SGS::c * SGS::c * SGS::c;
    const double m = get_reduced_mass(m1, m1);
    const double charge_factor = coulomb_log_ * q * q * q * q;
    const PairConstants constants{wp3 / (c3 * n0_), 8.0 * M_PI * m * m, m / m1, m / m1};

    for_each_cell(
        sp.cells().local_size(), static_cast<int>(sp.size()), stats_enabled_, info(), [&](int lc, CollisionWorker& w) {
            ParticleBin& cell = sp.cells().data()[lc];
            const int n = static_cast<int>(cell.size());
            if (n < 2) {
                if (w.stats) {
                    ++w.stats->cells_skipped;
                }
                return;
            }
            LehmerEngine rng(cell_stream_seed(stream_seed_, apply_index_, sp.cells().global_index(lc)));
            const double variance_numerator = charge_factor * (n * sp.mpw()) * dt;
            if (w.stats) {
                const int64_t cellPairs = (n % 2 == 1) ? int64_t{3} + (n - 3) / 2 : n / 2;
                w.stats->max_pairs_per_cell = std::max(w.stats->max_pairs_per_cell, cellPairs);
            }

            for_each_pair_same(n, rng, w.first, [&](int i, int j, double variance_factor) {
                Vector3R v1 = cell.velocity(i);
                Vector3R v2 = cell.velocity(j);
                bin_collide(v1, v2, variance_numerator, variance_factor, constants, w.uniform, w.normal, rng, w.stats);
                cell.set_velocity(i, v1);
                cell.set_velocity(j, v2);
            });
        });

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

    const double wp3 = std::pow(SGS::get_plasma_freq(n0_), 3);
    constexpr double c3 = SGS::c * SGS::c * SGS::c;
    const double m = get_reduced_mass(m1, m2);
    const double charge_factor = coulomb_log_ * q1 * q1 * q2 * q2;
    const PairConstants constants{wp3 / (c3 * n0_), 8.0 * M_PI * m * m, m / m1, m / m2};

    for_each_cell(sp1.cells().local_size(), static_cast<int>(sp1.size()), stats_enabled_, info(),
                  [&](int lc, CollisionWorker& w) {
                      ParticleBin& cell1 = sp1.cells().data()[lc];
                      ParticleBin& cell2 = sp2.cells().data()[lc];
                      const int n1 = static_cast<int>(cell1.size());
                      const int n2 = static_cast<int>(cell2.size());
                      if (n1 == 0 || n2 == 0) {
                          if (w.stats) {
                              ++w.stats->cells_skipped;
                          }
                          return;
                      }
                      LehmerEngine rng(cell_stream_seed(stream_seed_, apply_index_, sp1.cells().global_index(lc)));
                      const double variance_numerator = charge_factor * std::min(n1 * sp1.mpw(), n2 * sp2.mpw()) * dt;
                      if (w.stats) {
                          w.stats->max_pairs_per_cell =
                              std::max(w.stats->max_pairs_per_cell, int64_t{std::max(n1, n2)});
                      }

                      for_each_pair_diff(n1, n2, rng, w.first, w.second, [&](int i, int j) {
                          Vector3R v1 = cell1.velocity(i);
                          Vector3R v2 = cell2.velocity(j);
                          bin_collide(v1, v2, variance_numerator, 1.0, constants, w.uniform, w.normal, rng, w.stats);
                          cell1.set_velocity(i, v1);
                          cell2.set_velocity(j, v2);
                      });
                  });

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
