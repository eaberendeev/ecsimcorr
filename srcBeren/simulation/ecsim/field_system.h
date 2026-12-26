#pragma once

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

#include "fields/maxwell_operators.h"
#include "fields/solverSLE.h"
#include "particles/particle_array.h"
#include "simulation/ecsim/response/response.h"
#include "utils/containers.h"
#include "utils/memory.h"

// Shared Maxwell part of the ECSIM predictor and Corr endpoint equation.
// Owned by the scheme; rebuild when dt, grid or field boundaries change.
// Unknowns are enumerated by 3D rank box (matching CellArray) so every rank
// owns one contiguous row range [cuts[r], cuts[r+1]) aligned with its particles.
// Only the thin 1-cell boundary skin of L crosses between ranks.
// Note: init() currently builds global M / storage_IM / coverage arrays per rank
// (follow-up optimization for very large weak-scaling grids).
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

    const Mpi::FieldHalo& halo() const {
        return halo_;
    }

    bool has_fixed_columns() const {
        return has_fixed_columns_;
    }

    // Allocate `field` as a local padded box [pad_lo, pad_hi) when distributed
    // halo exchange is active, or as a global grid field otherwise.
    void allocate_field(Field3d& field, int nd = 3) const;
    void exchange_halo(Field3d& field);
    void exchange_add_current(Field3d& field);
    void gather_field(const Field3d& local, Field3d& global) const;

    Field3d restrict(const Field3d& field) const;
    // Right-hand side on the unknowns: owner rows less the I-M columns of fixed components.
    Field3d restrict_rhs(const Field3d& rhs) const;
    // Local-rank versions operating ONLY on this rank's owned unknowns [0..local_n_).
    Field3d restrict_local(const Field3d& field) const;
    Field3d restrict_rhs_local(const Field3d& rhs) const;
    // Impose Dirichlet rows, exchange halo if any rank has fixed columns, and restrict to owned unknowns.
    Field3d restrict_dirichlet_rhs(Field3d& storage_rhs, const FieldBoundaryConditions& boundaries);
    // Gather all ranks' owned unknowns from a local or global field into a global unknowns vector.
    Field3d restrict_all(const Field3d& field) const;
    // Fixed components take their value from `fixed` (the storage right-hand side), or zero.
    void prolong(const Field3d& unknowns, const Field3d& fixed, Field3d& field);
    void prolong(const Field3d& unknowns, Field3d& field);
    // Write owned box from local_unknowns and synchronize 3-cell halo + periodic ghosts.
    void prolong_local(const Field3d& local_unknowns, const Field3d& fixed, Field3d& field);
    void prolong_local(const Field3d& local_unknowns, Field3d& field);
    // Write owned box from local_unknowns without halo synchronization (e.g. for owned-only dot products).
    void prolong_owned(const Field3d& local_unknowns, Field3d& field) const;

    // Local-box padded field helpers (operate on [pad_lo, pad_hi) or [lo, hi) only).
    void zero_padded(Field3d& field) const;
    void copy_padded(const Field3d& src, Field3d& dst) const;
    void sum_padded(const Field3d& a, const Field3d& b, Field3d& dst) const;
    void scale_owned(Field3d& field, double alpha) const;
    void add_owned(const Field3d& src, Field3d& dst) const;

    // Owned-row I-M * x_global product (returns local_n_ vector, zero MPI comm).
    Field3d apply_IM_local(const Field3d& x_global) const;
    // Apply field boundary zeroing to owned rows of L.
    void apply_boundaries_to_L(const FieldBoundaryConditions& boundaries);
    // Fused local-box predictor RHS on owned rows: curlB_out = curlB * B, rhs_out = E + 0.5*dt*(curlB - J).
    void fused_predictor_rhs(const Field3d& E, const Field3d& B, const Field3d& J, double dt, Field3d& curlB_out,
                             Field3d& rhs_out) const;
    // Fused local-box endpoint RHS on owned rows: E + dt*(curlB - J) + M*E (zero temporaries).
    Field3d fused_endpoint_rhs(const Field3d& E, const Field3d& curlB, const Field3d& J, double dt) const;
    void fused_endpoint_rhs_into(const Field3d& E, const Field3d& curlB, const Field3d& J, double dt,
                                 Field3d& rhs_out) const;
    // Fused local-box Faraday advance on owned rows: Bn = B - 0.5*dt*curlE*(E + En) + halo sync.
    void advance_magnetic_field_local(Field3d& Bn, const Field3d& B, const Field3d& E, const Field3d& En, double dt);

    // Solve (I-M) * solution = rhs on owned unknowns using cached local-row I-M layout.
    double solve_maxwell(const Field3d& rhs, Field3d& solution);

    // Solve predictor A * solution = rhs on owned unknowns using cached local-row L halo layout.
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
    // Fast local check: only gathers global occupancy and rebuilds L when a particle leaves covered_cells_.
    bool update_coverage(const Species& species, Array3D<int8_t>& occupied_scratch);
    void zero_response();
    // Exchange only the precomputed 1-cell boundary skin of L between neighboring ranks.
    void reduce_response();
    // Owned-row L * restrict_all(external) (returns local_n_ vector).
    Field3d apply_response_local(const Field3d& external) const;
    const Operator& predictor_matrix();

   private:
    int to_local_flat(int global_s) const noexcept;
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
    Vector3I local_origin_{0, 0, 0};
    Vector3I local_alloc_size_{0, 0, 0};
    std::vector<int> local_rows_global_;                // local row of L -> global unknown [0..local_n_+skin_n_)
    std::vector<int> local_row_of_unknown_;             // global unknown -> local row of L, or -1
    std::vector<int> local_storage_of_owned_unknown_;   // owned unknown [0..local_n_) -> local flat Field3d index
    ResponseSkinPlan skin_;
    std::shared_ptr<mpi_solver::MpiMatrixLayout> im_layout_;
    std::shared_ptr<mpi_solver::MpiMatrixLayout> predictor_layout_;
    const Operator* bound_predictor_ = nullptr;
    uint64_t predictor_version_ = 0;
    uint64_t bound_predictor_version_ = 0;

    Domain domain_;
    std::array<bool, 3> periodic_{false, false, false};
    Mpi::FieldHalo halo_;
    std::vector<int> local_storage_rows_;   // local flat Field3d indices of owned physical nodes
    std::vector<int> local_row_unknown_;    // unknown_index for each entry in local_storage_rows_
    Operator curlB_local_;                  // owned rows of curlB with local flat column indices
    Operator curlE_local_;                  // owned rows of curlE with local flat column indices
    Operator M_local_;                      // owned rows of M     with local flat column indices
    Array3D<int8_t> covered_cells_;
    Array3D<int8_t> node_cells_;
    Array3D<int8_t> widen_buffer_;
    int cover_margin_ = min_cover_margin;
    int covers_since_rebuild_ = 0;
    Operator fixed_columns_;           // owned rows of fixed I-M columns with local flat column indices
    bool has_fixed_columns_ = false;   // globally consistent across all MPI ranks
    SmartPtr<int> im_start_;
    SmartPtr<int> im_position_;
    SmartPtr<double> im_value_;
    SmartPtr<int> chunk_offsets_;
    Operator predictor_;
};
