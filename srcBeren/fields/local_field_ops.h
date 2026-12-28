#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <vector>

#include "grid/domain.h"
#include "include/config.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"
#include "utils/containers.h"

namespace local_fields {

inline double csr_row_dot(const int* __restrict__ outer, const int* __restrict__ inner, const double* __restrict__ vals,
                          int row, const double* __restrict__ x) noexcept {
    double sum = 0.0;
    for (int k = outer[row]; k < outer[row + 1]; ++k) {
        sum += vals[k] * x[inner[k]];
    }
    return sum;
}

inline double csr_row_dot_sum(const int* __restrict__ outer, const int* __restrict__ inner,
                              const double* __restrict__ vals, int row, const double* __restrict__ a,
                              const double* __restrict__ b) noexcept {
    double sum = 0.0;
    for (int k = outer[row]; k < outer[row + 1]; ++k) {
        const int col = inner[k];
        sum += vals[k] * (a[col] + b[col]);
    }
    return sum;
}

// Shared local-box storage, halo exchange, and owned-row stencil slicing used
// by both ECSIM (EcsimFieldSystem) and Symplectic (SimulationSymplectic).
class LocalFieldGrid {
   public:
    void init(const Domain& domain, const std::array<bool, 3>& periodic, int ghost_cells = GHOST_CELLS) {
        domain_ = domain;
        periodic_ = periodic;
        halo_.init(domain.size(), periodic, ghost_cells);
        local_origin_ = halo_.use_local_storage() ? halo_.pad_lo() : Vector3I(0, 0, 0);
        local_alloc_size_ = halo_.use_local_storage() ? (halo_.pad_hi() - halo_.pad_lo()) : domain.size();

        Vector3I row_lo = halo_.lo(), row_hi = halo_.hi();
        if (halo_.use_local_storage()) {
            const Vector3I size = domain.size();
            const Mpi::DomainDecomp& decomp = halo_.decomp();
            for (int a = 0; a < 3; ++a) {
                if (periodic_[a] && decomp.procs[a] > 1) {
                    row_lo[a] = std::max(row_lo[a], ghost_cells);
                    row_hi[a] = std::min(row_hi[a], size[a] - ghost_cells - 1);
                }
            }
        }

        const int box_cells = std::max(0, row_hi.x() - row_lo.x()) * std::max(0, row_hi.y() - row_lo.y()) *
                              std::max(0, row_hi.z() - row_lo.z());
        global_storage_rows_.clear();
        global_storage_rows_.reserve(static_cast<size_t>(box_cells) * 3);
        local_storage_rows_.clear();
        local_storage_rows_.reserve(static_cast<size_t>(box_cells) * 3);
        for (int i = row_lo.x(); i < row_hi.x(); ++i) {
            for (int j = row_lo.y(); j < row_hi.y(); ++j) {
                for (int k = row_lo.z(); k < row_hi.z(); ++k) {
                    for (int d = 0; d < 3; ++d) {
                        const int gs = domain.vind(i, j, k, d);
                        global_storage_rows_.push_back(gs);
                        local_storage_rows_.push_back(to_local_flat(gs));
                    }
                }
            }
        }
    }

    int to_local_flat(int global_s) const noexcept {
        if (!halo_.use_local_storage()) {
            return global_s;
        }
        const std::array<int, 4> c = domain_.grid.pos_vind_range(global_s);
        const int li = c[0] - local_origin_.x(), lj = c[1] - local_origin_.y(), lk = c[2] - local_origin_.z();
        assert(li >= 0 && li < local_alloc_size_.x() && lj >= 0 && lj < local_alloc_size_.y() && lk >= 0 &&
               lk < local_alloc_size_.z());
        return c[3] + 3 * ((li * local_alloc_size_.y() + lj) * local_alloc_size_.z() + lk);
    }

    void allocate_field(Field3d& field, int nd = 3) const {
        if (halo_.use_local_storage()) {
            field.resize_local(domain_.size(), halo_.pad_lo(), halo_.pad_hi(), nd);
        } else {
            field.resize(domain_.size(), nd);
        }
    }

    void exchange_halo(Field3d& field) {
        halo_.exchange_halo(field.data().data(), field.origin(), field.alloc_size(), field.nd());
    }

    void exchange_add_current(Field3d& field) {
        halo_.exchange_add_current(field.data().data(), field.origin(), field.alloc_size(), field.nd());
    }

    void gather_field(const Field3d& local, Field3d& global) const {
        if (global.sizes() != domain_.size() || global.nd() != local.nd() || global.is_local()) {
            global.resize(domain_.size(), local.nd());
        }
        halo_.gather_to_global(local.data().data(), local.origin(), local.alloc_size(), global.data().data(),
                               local.nd());
    }

    Operator slice_operator(const Operator& global_op) const {
        const int lr_n = static_cast<int>(global_storage_rows_.size());
        Operator loc(lr_n, local_field_dofs());
        int* out_outer = loc.outerIndexPtr();
        out_outer[0] = 0;
        const int* g_outer = global_op.outerIndexPtr();
        const int* g_inner = global_op.innerIndexPtr();
        const double* g_vals = global_op.valuePtr();
        for (int lr = 0; lr < lr_n; ++lr) {
            const int s = global_storage_rows_[lr];
            out_outer[lr + 1] = out_outer[lr] + (g_outer[s + 1] - g_outer[s]);
        }
        loc.resizeNonZeros(out_outer[lr_n]);
        int* out_inner = loc.innerIndexPtr();
        double* out_vals = loc.valuePtr();
#pragma omp parallel for schedule(static)
        for (int lr = 0; lr < lr_n; ++lr) {
            const int s = global_storage_rows_[lr], begin = g_outer[s], len = g_outer[s + 1] - begin;
            const int dst = out_outer[lr];
            for (int q = 0; q < len; ++q) {
                out_inner[dst + q] = to_local_flat(g_inner[begin + q]);
                out_vals[dst + q] = g_vals[begin + q];
            }
        }
        return loc;
    }

    void apply_local(const Operator& local_op, const Field3d& in, Field3d& out) const {
        apply_local_impl<false>(local_op, in, 1.0, out);
    }

    void add_scaled_local(const Operator& local_op, const Field3d& in, double alpha, Field3d& out) const {
        apply_local_impl<true>(local_op, in, alpha, out);
    }

    const Domain& domain() const noexcept {
        return domain_;
    }

    const std::array<bool, 3>& periodic() const noexcept {
        return periodic_;
    }

    const Mpi::FieldHalo& halo() const noexcept {
        return halo_;
    }

    bool use_local_storage() const noexcept {
        return halo_.use_local_storage();
    }

    int local_field_dofs() const noexcept {
        return 3 * local_alloc_size_.prod();
    }

    const std::vector<int>& local_storage_rows() const noexcept {
        return local_storage_rows_;
    }

    const std::vector<int>& global_storage_rows() const noexcept {
        return global_storage_rows_;
    }

   private:
    template <bool Add>
    void apply_local_impl(const Operator& local_op, const Field3d& in, double alpha, Field3d& out) const {
        const int lr_n = static_cast<int>(local_storage_rows_.size());
        const int* __restrict__ srows = local_storage_rows_.data();
        const int* __restrict__ outer = local_op.outerIndexPtr();
        const int* __restrict__ inner = local_op.innerIndexPtr();
        const double* __restrict__ vals = local_op.valuePtr();
        const double* __restrict__ in_ptr = in.data().data();
        double* __restrict__ out_ptr = out.data().data();
#pragma omp parallel for schedule(static)
        for (int lr = 0; lr < lr_n; ++lr) {
            const double dot = csr_row_dot(outer, inner, vals, lr, in_ptr);
            if constexpr (Add) {
                out_ptr[srows[lr]] += alpha * dot;
            } else {
                out_ptr[srows[lr]] = dot;
            }
        }
    }

    Domain domain_;
    std::array<bool, 3> periodic_{false, false, false};
    Mpi::FieldHalo halo_;
    Vector3I local_origin_{0, 0, 0};
    Vector3I local_alloc_size_{0, 0, 0};
    std::vector<int> global_storage_rows_;
    std::vector<int> local_storage_rows_;
};

}   // namespace local_fields
