#pragma once

#include <array>
#include <vector>

#include "simulation/ecsim/field_system.h"
#include "utils/containers.h"

// Energy-conserving smoothing of the ECSIM-Corr coupling ("FieldSmoothing"):
// the same symmetric operator S acts on the deposited current, on the electric
// field the particles gather and on both sides of the response, so the work of
// the force on the particles still equals the work of the current on the grid.
// S lives on the field unknowns, where the periodic images of a node share one
// value and the components fixed by walls are absent. One pass is
//   f_u - alpha * sum over the face neighbours v of (f_u - f_v),
// alpha = (1 - center) / 6, over the edges between two active unknowns of one
// component; an edge to a fixed, masked or missing node is dropped on both
// sides, so S stays symmetric near walls. center >= 1/2 keeps S nonnegative.
class FieldSmoothing {
   public:
    // `active` is a storage field: components with a zero value take no part.
    void init(const EcsimFieldSystem& system, const Domain& domain, const Field3d& active, int passes, double center);

    bool active() const {
        return passes_ > 0;
    }

    // In place on a vector of unknowns.
    void apply(Field3d& unknowns) const;
    // On a storage field: its unknowns are smoothed and copied to every image;
    // fixed components keep their values.
    void apply_storage(Field3d& field) const;

   private:
    const EcsimFieldSystem* system_ = nullptr;
    int passes_ = 0;
    double alpha_ = 0.0;
    // neighbours_[u][2 * axis + side]: the unknown across the face, -1 if the edge is dropped.
    std::vector<std::array<int, 6>> neighbours_;
    mutable Field3d scratch_;
};
