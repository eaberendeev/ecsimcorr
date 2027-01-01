#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <vector>

#include "grid/domain.h"
#include "include/config.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"
#include "utils/containers.h"
#include "utils/field_halo.h"

namespace local_fields {

// Apply one row of a Yee stencil to a field or a pointwise expression.
template <class Field>
inline double stencil_value(const Operator& op, int row, const Field& field) {
    double value = 0.0;
    for (Operator::InnerIterator term(op, row); term; ++term) {
        value += term.value() * field(term.col());
    }
    return value;
}

// Shared local-box storage, halo exchange, and owned-row stencil slicing used
// by both ECSIM (EcsimFieldSystem) and Symplectic (SimulationSymplectic).
class LocalFieldGrid {
   public:
    void init(const Domain& domain, const std::array<bool, 3>& periodic, int ghost_cells = GHOST_CELLS) {
        domain_ = domain;
        periodic_ = periodic;
        Vector3I widths(3, 3, 3);
        if (domain.geom.use_cylinder) {
            // At a wall hit with unit normal (u,v), the last supported interior node
            // has its outward half-edge inside the tangent plane. The radial tail
            // along x is thus at most u² + 1.5 |uv| dy/dx cells. Maximize over
            // the normal and add one cell of drift and 1.5 cells of shape support.
            for (int a = 0; a < 2; ++a) {
                const double ratio = domain.cell_size()[1 - a] / domain.cell_size()[a];
                const double reach = 3.0 + 0.5 * std::hypot(1.0, 1.5 * ratio);
                widths[a] = static_cast<int>(std::min<double>(domain.size()[a], std::ceil(reach)));
            }
        }
        halo_ = FieldHalo(domain.size(), periodic, ghost_cells, widths);
        local_origin_ = halo_.pad_lo();
        local_alloc_size_ = halo_.pad_hi() - halo_.pad_lo();

        Vector3I row_lo = halo_.lo();
        Vector3I row_hi = halo_.hi();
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
        const std::array<int, 4> c = domain_.grid.pos_vind_range(global_s);
        const int li = c[0] - local_origin_.x(), lj = c[1] - local_origin_.y(), lk = c[2] - local_origin_.z();
        assert(li >= 0 && li < local_alloc_size_.x() && lj >= 0 && lj < local_alloc_size_.y() && lk >= 0 &&
               lk < local_alloc_size_.z());
        return c[3] + 3 * ((li * local_alloc_size_.y() + lj) * local_alloc_size_.z() + lk);
    }

    void allocate_field(Field3d& field, int nd = 3) const {
        halo_.allocate(field, nd);
    }

    void exchange_halo(Field3d& field) {
        halo_.exchange_halo(field);
    }

    void exchange_add_current(Field3d& field) {
        halo_.exchange_add_current(field);
    }

    void gather_field(const Field3d& local, Field3d& global) const {
        if (global.sizes() != domain_.size() || global.nd() != local.nd() || global.is_local()) {
            global.resize(domain_.size(), local.nd());
        }
        halo_.gather_to_global(local, global);
    }

    int to_global_flat(int local) const {
        const int node = local / 3;
        const int z = node % local_alloc_size_.z();
        const int y = node / local_alloc_size_.z() % local_alloc_size_.y();
        const int x = node / local_alloc_size_.z() / local_alloc_size_.y();
        return domain_.vind(x + local_origin_.x(), y + local_origin_.y(), z + local_origin_.z(), local % 3);
    }

    template <class Update>
    void for_each_component(Update update) const {
#pragma omp parallel for schedule(static)
        for (int row = 0; row < std::ssize(local_storage_rows_); ++row) {
            update(local_storage_rows_[row]);
        }
    }

    // Consume each result immediately. No intermediate field or second grid pass.
    template <class Field, class Update>
    void apply_stencil(const Operator& op, const Field& field, Update update) const {
        assert(op.rows() == std::ssize(local_storage_rows_));
#pragma omp parallel for schedule(static)
        for (int row = 0; row < op.rows(); ++row) {
            update(local_storage_rows_[row], stencil_value(op, row, field));
        }
    }

    void apply_local(const Operator& op, const Field3d& field, Field3d& out) const {
        apply_stencil(op, field, [&](int i, double value) { out[i] = value; });
    }

    void add_scaled_local(const Operator& op, const Field3d& field, double alpha, Field3d& out) const {
        apply_stencil(op, field, [&](int i, double value) { out[i] += alpha * value; });
    }

    const Domain& domain() const noexcept {
        return domain_;
    }

    const std::array<bool, 3>& periodic() const noexcept {
        return periodic_;
    }

    const FieldHalo& halo() const noexcept {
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
    Domain domain_;
    std::array<bool, 3> periodic_{false, false, false};
    FieldHalo halo_;
    Vector3I local_origin_{0, 0, 0};
    Vector3I local_alloc_size_{0, 0, 0};
    std::vector<int> global_storage_rows_;
    std::vector<int> local_storage_rows_;
};

}   // namespace local_fields
