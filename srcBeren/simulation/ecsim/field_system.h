#pragma once

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

#include "fields/local_field_ops.h"
#include "fields/maxwell_operators.h"
#include "fields/solverSLE.h"
#include "particles/particle_array.h"
#include "runtime/env_options.h"
#include "simulation/ecsim/response/response.h"
#include "utils/containers.h"
#include "utils/memory.h"

// Shared Maxwell and plasma-response linear system for the ECSIM family.
//
// Facet summary (when to call what):
//   1. Storage & Halo:
//        allocate_field / make_zero_field / exchange_halo / exchange_add_current /
//        finalize_deposited_current / gather_field
//        Allocate local padded [pad_lo, pad_hi) fields on multi-rank runs (global
//        on 1 rank or tiny grids), sync E/B halos, finalize deposited J, or gather for I/O.
//   2. Unknowns (restrict / prolong / norm):
//        restrict_local / restrict_dirichlet_rhs / restrict_all /
//        prolong_local / prolong_owned / norm
//        Unknowns are ordered by 3D rank box [cuts[r], cuts[r+1]) matching CellArray.
//        Always use norm(local_unknowns) instead of raw squaredNorm() on distributed vectors.
//   3. Local Maxwell Operators:
//        compute_curlB / fused_predictor_rhs / fused_endpoint_rhs_into /
//        advance_magnetic_field_local / apply_IM_local / apply_response_local /
//        compute_response_field
//   4. Response L & Linear Solves:
//        update_coverage / zero_response / reduce_response / apply_boundaries_to_L /
//        predictor_matrix / solve_maxwell / solve_predictor / solve_and_add_correction
struct EcsimFieldSystem {
    // --- Lifecycle & layout queries ---
    void init(const MaxwellStencils& stencils, const Domain& domain, double dt, FieldBoundaryConditions& boundaries,
              bool mixed_precision = envOptions::useMixedPrecision());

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
        return local_grid_.domain();
    }

    const std::array<bool, 3>& periodic() const {
        return local_grid_.periodic();
    }

    const Mpi::FieldHalo& halo() const {
        return local_grid_.halo();
    }

    const local_fields::LocalFieldGrid& local_grid() const {
        return local_grid_;
    }

    bool has_fixed_columns() const {
        return has_fixed_columns_;
    }

    bool mixed_precision() const {
        return mixed_precision_;
    }

    // --- 1. Storage & Halo ---
    void allocate_field(Field3d& field, int nd = 3) const {
        local_grid_.allocate_field(field, nd);
    }

    Field3d make_zero_field(int nd = 3) const {
        Field3d field;
        allocate_field(field, nd);
        field.setZero();
        return field;
    }

    void exchange_halo(Field3d& field) {
        local_grid_.exchange_halo(field);
    }

    void exchange_add_current(Field3d& field) {
        local_grid_.exchange_add_current(field);
    }

    // Complete a deposited current field: fold halo/periodic deposits across ranks,
    // apply optional scaling (e.g. 0.5 when averaging two half-paths), and enforce
    // non-periodic wall current masks.
    void finalize_deposited_current(Field3d& current, const FieldBoundaryConditions& boundaries, double scale = 1.0) {
        exchange_add_current(current);
        if (scale != 1.0) {
            current *= scale;
        }
        boundaries.apply_nonperiodic_to_fields(current, FieldType::CURRENT, domain());
    }

    void gather_field(const Field3d& local, Field3d& global) const {
        local_grid_.gather_field(local, global);
    }

    // --- 2. Unknowns: restrict / prolong / norm ---
    // Collective L2 norm of a local_unknowns() vector across all MPI ranks.
    double norm(const Field3d& local_values) const;

    Field3d restrict(const Field3d& field) const;
    // Local-rank versions operating ONLY on this rank's owned unknowns [0..local_n_).
    Field3d restrict_local(const Field3d& field) const;
    Field3d restrict_rhs_local(const Field3d& rhs) const;
    // Impose Dirichlet rows, exchange halo if any rank has fixed columns, and restrict to owned unknowns.
    Field3d restrict_dirichlet_rhs(Field3d& storage_rhs, FieldBoundaryConditions& boundaries);
    // Gather all ranks' owned unknowns from a local or global field into a global unknowns vector.
    Field3d restrict_all(const Field3d& field) const;
    // Write owned box from local_unknowns and synchronize 3-cell halo + periodic ghosts.
    void prolong_local(const Field3d& local_unknowns, const Field3d& fixed, Field3d& field);
    void prolong_local(const Field3d& local_unknowns, Field3d& field);
    // Write owned box from local_unknowns without halo synchronization (e.g. for owned-only dot products).
    void prolong_owned(const Field3d& local_unknowns, Field3d& field) const;

    // --- 3. Local Maxwell & Response Operators ---
    // Owned-row I-M * x_global product (returns local_n_ vector, zero MPI comm).
    Field3d apply_IM_local(const Field3d& x_global) const;
    // Owned-row L * restrict_all(external) (returns local_n_ vector).
    Field3d apply_response_local(const Field3d& external) const;
    // Owned-box field holding L * (fieldA + fieldB), prolonged without halo exchange (for energy diagnostics).
    Field3d compute_response_field(const Field3d& fieldA, const Field3d& fieldB) const;
    // Apply field boundary zeroing to owned rows of L.
    void apply_boundaries_to_L(const FieldBoundaryConditions& boundaries);
    // Owned-row curlB * B on local storage layout.
    void compute_curlB(const Field3d& B, Field3d& curlB_out) const;
    // Fused local-box predictor RHS on owned rows: curlB_out = curlB * B, rhs_out = E + 0.5*dt*(curlB - J).
    void fused_predictor_rhs(const Field3d& E, const Field3d& B, const Field3d& J, double dt, Field3d& curlB_out,
                             Field3d& rhs_out) const;
    // Fused local-box endpoint RHS on owned rows: E + dt*(curlB - J) + M*E (zero temporaries).
    void fused_endpoint_rhs_into(const Field3d& E, const Field3d& curlB, const Field3d& J, double dt,
                                 Field3d& rhs_out) const;
    // Fused local-box Faraday advance on owned rows: Bn = B - 0.5*dt*curlE*(E + En) + halo sync.
    void advance_magnetic_field_local(Field3d& Bn, const Field3d& B, const Field3d& E, const Field3d& En, double dt);

    // --- 4. Response L & Linear Solves ---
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
    const Operator& predictor_matrix();

    // Solve (I-M) * solution = rhs on owned unknowns using cached local-row I-M layout.
    double solve_maxwell(const Field3d& rhs, Field3d& solution);
    // Solve predictor A * solution = rhs on owned unknowns using cached local-row L halo layout.
    double solve_predictor(const Operator& A, const Field3d& rhs, Field3d& solution);
    // Solve A * dE = rhs_local, prolong dE onto storage, add into `field`, and apply electric BCs.
    double solve_and_add_correction(const Operator& A, const Field3d& rhs_local, Field3d& field,
                                    FieldBoundaryConditions& boundaries);

    std::vector<int> unknown_index;   // stored E component -> unknown, -1 if fixed
    std::vector<int> storage_index;   // unknown -> stored E component of the owner

    Operator M;    // -dt^2/4 curlB curlE on storage, for right-hand sides
    Operator IM;   // I-M on owned rows [cuts[rank], cuts[rank+1]) x unknowns()
    Operator L;    // Plasma response on owned + 1-cell skin rows x unknowns()
    ecsim_response::ResponseLayout response_layout;

    // 3D-aligned row ownership ranges: rank r owns [cuts[r], cuts[r+1]).
    std::vector<int> cuts;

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

    local_fields::LocalFieldGrid local_grid_;
    bool mixed_precision_ = true;

    int local_begin_ = 0;
    int local_n_ = 0;
    std::vector<int> local_rows_global_;                // local row of L -> global unknown [0..local_n_+skin_n_)
    std::vector<int> local_row_of_unknown_;             // global unknown -> local row of L, or -1
    std::vector<int> local_storage_of_owned_unknown_;   // owned unknown [0..local_n_) -> local flat Field3d index
    ResponseSkinPlan skin_;
    std::shared_ptr<mpi_solver::MpiMatrixLayout> im_layout_;
    std::shared_ptr<mpi_solver::MpiMatrixLayout> predictor_layout_;
    const Operator* bound_predictor_ = nullptr;
    uint64_t predictor_version_ = 0;
    uint64_t bound_predictor_version_ = 0;

    std::vector<int> local_row_unknown_;   // unknown_index for each entry in local_grid_.local_storage_rows()
    Operator curlB_local_;                 // owned rows of curlB with local flat column indices
    Operator curlE_local_;                 // owned rows of curlE with local flat column indices
    Operator M_local_;                     // owned rows of M     with local flat column indices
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
