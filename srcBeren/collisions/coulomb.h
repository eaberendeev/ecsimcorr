#pragma once

#include <cstdint>
#include <random>

#include "collisions/collision_manager.h"
#include "runtime/random.h"

// Per-thread counters collected only when CollisionStats is enabled in config.
struct CoulombCollisionStats {
    int64_t pairs = 0;
    int64_t variance_ge1 = 0;
    int64_t modu_small = 0;
    double sum_var = 0.0;
    double max_var = 0.0;
    int64_t max_pairs_per_cell = 0;
    int64_t cells_skipped = 0;
};

class CoulombCollisionOperator : public CollisionOperator {
   public:
    CoulombCollisionOperator(const std::string& species1, const std::string& species2, double n0,
                             double coulomb_log = 15.0, bool stats_enabled = false);
    void apply(Species& species, double dt) override;
    std::string info() const override;

    void collide_same_type(ParticlesArray& sp, double dt);
    void collide_diff_type(ParticlesArray& sp1, ParticlesArray& sp2, double dt);

   private:
    struct PairConstants {
        double plasma_factor;
        double denominator_const;
        double mu_over_m1;
        double mu_over_m2;
    };

    void bin_collide(Vector3R& v1, Vector3R& v2, double variance_numerator, double variance_factor,
                     const PairConstants& constants, std::uniform_real_distribution<double>& uniformDistr,
                     std::normal_distribution<double>& normalDistr, LehmerEngine& rndEng, CoulombCollisionStats* stats);

    std::string species1_name_;
    std::string species2_name_;
    bool is_same_type_;
    bool stats_enabled_;
    double n0_;
    double coulomb_log_;
    // Deterministic per-channel seed derived from the ordered species pair.
    uint64_t stream_seed_;
    // Advanced once per collide_*() call so successive steps use fresh streams.
    uint64_t apply_index_ = 0;
};
