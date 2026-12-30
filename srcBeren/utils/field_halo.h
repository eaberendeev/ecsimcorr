#pragma once

#include <array>

#include "runtime/mpi_comm.h"
#include "utils/containers.h"
#include "utils/memory.h"

// Halo exchange of Field3d along the axes of DomainDecomp, one sweep per axis.
// A cylinder absorption tail can require more than the usual three layers.
// Ranks thinner than the halo keep the whole grid and exchange it globally.
class FieldHalo {
   public:
    FieldHalo() = default;
    FieldHalo(const Vector3I& size, const std::array<bool, 3>& periodic, int ghost_cells, Vector3I widths = {3, 3, 3});

    const Mpi::DomainDecomp& decomp() const noexcept {
        return decomp_;
    }

    Vector3I lo() const noexcept {
        return decomp_.local_begin;
    }

    Vector3I hi() const noexcept {
        return decomp_.local_end;
    }

    // Stored box: owned nodes with their halo, or the whole grid.
    Vector3I pad_lo() const noexcept {
        return pad_lo_;
    }

    Vector3I pad_hi() const noexcept {
        return pad_hi_;
    }

    bool use_local_storage() const noexcept {
        return use_local_storage_;
    }

    void allocate(Field3d& field, int nd) const;

    // Copy owned nodes into the halo of their neighbors and into periodic images.
    void exchange_halo(Field3d& field);

    // Add deposits in the halo to their owners. Every periodic image gets the full sum.
    void exchange_add_current(Field3d& field);

    // Assemble the owned nodes of all ranks in `global`, on every rank or on rank 0 only.
    void gather_to_global(const Field3d& field, Field3d& global, bool root_only = false) const;

   private:
    // Layers along the axis exchanged with `rank`; rank < 0 means no neighbor.
    struct Side {
        int rank = -1;
        int send_begin = 0;
        int send_width = 0;
        int recv_begin = 0;
        int recv_width = 0;
    };

    int neighbor(int axis, int coordinate) const noexcept;
    // Copy the layers, or move them into the receiver's sum if `add`.
    void exchange_axis(Field3d& field, const Vector3I& lo, const Vector3I& hi, int axis,
                       const std::array<Side, 2>& sides, bool add);
    void exchange_periodic_ends(Field3d& field, const Vector3I& lo, const Vector3I& hi, int axis, Side low, Side high,
                                bool add);
    void copy_periodic_images(Field3d& field, const Vector3I& lo, const Vector3I& hi, int axis);

    Mpi::DomainDecomp decomp_;
    Vector3I coords_{0, 0, 0};
    std::array<bool, 3> periodic_{false, false, false};
    int ghost_ = 1;
    Vector3I widths_{3, 3, 3};
    // Nodes stored past the end of a split periodic axis. With one ghost layer
    // the four-node Esirkepov stencil at the seam reaches one node further.
    int wrap_margin_ = 0;
    Vector3I pad_lo_{0, 0, 0};
    Vector3I pad_hi_{0, 0, 0};
    bool use_local_storage_ = false;
    std::array<SmartPtr<double>, 2> send_;
    std::array<SmartPtr<double>, 2> recv_;
};

// Sum the periodic images of every node along `axis` within [lo, hi) and store the sum in all of them.
void fold_periodic_axis(Field3d& field, Vector3I lo, Vector3I hi, int axis, int ghost);
