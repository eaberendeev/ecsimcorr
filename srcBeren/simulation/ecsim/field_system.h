#pragma once

#include <array>
#include <memory>
#include <vector>

#include "fields/maxwell_operators.h"
#include "fields/solverSLE.h"
#include "simulation/ecsim/response/response.h"
#include "utils/containers.h"
#include "utils/memory.h"

// Shared Maxwell part of the ECSIM predictor and Corr endpoint equation.
// Owned by the scheme; rebuild when dt, grid or field boundaries change.
// Unknowns are enumerated by 3D rank box (matching Array3DMpi) so every rank
// owns one contiguous row range [cuts[r], cuts[r+1]) aligned with its particles.
// Only the thin 1-cell boundary skin of L crosses between ranks.
struct EcsimFieldSystem {
    void init(const MaxwellStencils& stencils, const Domain& domain, double dt,
              const FieldBoundaryConditions& boundaries);

    int unknowns() const {
        return std::ssize(storage_index);
    }

    int local_unknowns() const {
        return local_n_;
    }

    int local_begin() const {
        return local_begin_;
    }

    const std::vector<int>& local_row_of_unknown() const {
        return local_row_of_unknown_;
    }

    const Domain& domain() const {
        return domain_;
    }

    const std::array<bool, 3>& periodic() const {
        return periodic_;
    }

    Field3d restrict(const Field3d& field) const;
    // Right-hand side on the unknowns: owner rows less the I-M columns of fixed components.
    Field3d restrict_rhs(const Field3d& rhs) const;
    // Fixed components take their value from `fixed` (the storage right-hand side), or zero.
    void prolong(const Field3d& unknowns, const Field3d& fixed, Field3d& field) const;
    void prolong(const Field3d& unknowns, Field3d& field) const;

    // Parallel M * field product on storage.
    Field3d apply_M(const Field3d& field) const;
    // Distributed I-M * x product (x has global unknowns size; returns global unknowns vector).
    Field3d apply_IM(const Field3d& x) const;
    // Apply field boundary zeroing to owned rows of L.
    void apply_boundaries_to_L(const FieldBoundaryConditions& boundaries);
    // Fused endpoint RHS: E + dt * (curlB - J) + M * E in one pass (zero temporaries).
    Field3d fused_endpoint_rhs(const Field3d& E, const Field3d& curlB, const Field3d& J, double dt) const;

    // Solve (I-M) * solution = rhs using cached immutable local-row I-M layout.
    double solve_maxwell(const Field3d& rhs, Field3d& solution);

    // Solve predictor A * solution = rhs using cached local-row L halo layout.
    double solve_predictor(const Operator& A, const Field3d& rhs, Field3d& solution);

    std::vector<int> unknown_index;   // stored E component -> unknown, -1 if fixed
    std::vector<int> storage_index;   // unknown -> stored E component of the owner

    Operator M;    // -dt^2/4 curlB curlE on storage, for right-hand sides
    Operator IM;   // I-M on owned rows [cuts[rank], cuts[rank+1]) x unknowns()
    Operator L;    // Plasma response on owned + 1-cell skin rows x unknowns()
    ecsim_response::ResponseLayout response_layout;

    // 3D-aligned row ownership ranges: rank r owns [cuts[r], cuts[r+1]).
    std::vector<int> cuts;

    static constexpr int min_cover_margin = 2;
    static constexpr int max_cover_margin = 16;
    static constexpr int frequent_rebuild_covers = 8;
    static constexpr double full_cover_fraction = 0.7;

    bool cover_cells(const Array3D<int8_t>& occupied);
    void zero_response();
    // Exchange only the precomputed 1-cell boundary skin of L between neighboring ranks.
    void reduce_response();
    Field3d apply_response(const Field3d& external) const;
    const Operator& predictor_matrix();

   private:
    void build_response(const std::vector<int8_t>& active_rows);
    void build_skin_row_map(const std::vector<int8_t>& active_rows);
    void finalize_skin_exchange_offsets();

    // Precomputed 1-cell skin exchange plan for L (rebuilt only when L's pattern changes).
    struct ResponseSkinPlan {
        std::vector<int> send_rows;
        std::vector<int> send_start;
        std::vector<int> send_row_pos;
        std::vector<int> send_counts;
        std::vector<int> send_displs;
        std::vector<int> recv_rows;
        std::vector<int> recv_start;
        std::vector<int> recv_row_pos;
        std::vector<int> recv_counts;
        std::vector<int> recv_displs;
        std::vector<double> send_buf;
        std::vector<double> recv_buf;
    };

    int local_begin_ = 0;
    int local_n_ = 0;
    std::vector<int> local_rows_global_;      // local row of L -> global unknown [0..local_n_+skin_n_)
    std::vector<int> local_row_of_unknown_;   // global unknown -> local row of L, or -1
    ResponseSkinPlan skin_;
    std::shared_ptr<mpi_solver::MpiMatrixLayout> im_layout_;
    std::shared_ptr<mpi_solver::MpiMatrixLayout> predictor_layout_;
    const Operator* bound_predictor_ = nullptr;
    uint64_t predictor_version_ = 0;
    uint64_t bound_predictor_version_ = 0;

    Domain domain_;
    std::array<bool, 3> periodic_;
    Array3D<int8_t> covered_cells_;
    Array3D<int8_t> node_cells_;
    Array3D<int8_t> widen_buffer_;
    int cover_margin_ = min_cover_margin;
    int covers_since_rebuild_ = 0;
    Operator fixed_columns_;
    SmartPtr<int> im_start_;
    SmartPtr<int> im_position_;
    SmartPtr<double> im_value_;
    SmartPtr<int> chunk_offsets_;
    Operator predictor_;
};
