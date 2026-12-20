#include "field_smoothing.h"

#include <stdexcept>

#include "runtime/profiler.h"

namespace {
// Unknown of a stored component, -1 when it is outside the storage, fixed or masked.
int active_unknown(const EcsimFieldSystem& system, const Domain& domain, const Field3d& active, const Vector3I& node,
                   int component) {
    const Vector3I size = domain.grid.size();
    for (int axis = 0; axis < 3; ++axis) {
        if (node[axis] < 0 || node[axis] >= size[axis]) {
            return -1;
        }
    }
    const int s = domain.vind(node.x(), node.y(), node.z(), component);
    return active[s] != 0.0 ? system.unknown_index[s] : -1;
}
}   // namespace

void FieldSmoothing::init(const EcsimFieldSystem& system, const Domain& domain, const Field3d& active, int passes,
                          double center) {
    RECORD_TIMER;
    if (passes < 0) {
        throw std::invalid_argument("FieldSmoothing passes must not be negative");
    }
    if (!(center >= 0.5 && center <= 1.0)) {
        throw std::invalid_argument("FieldSmoothing center must lie in [0.5, 1]");
    }
    system_ = &system;
    passes_ = center < 1.0 ? passes : 0;
    alpha_ = (1.0 - center) / 6.0;
    const int n = system.unknowns();
    neighbours_.assign(n, {-1, -1, -1, -1, -1, -1});
    if (passes_ == 0) {
        return;
    }

    const Grid& grid = domain.grid;
#pragma omp parallel for schedule(static)
    for (int u = 0; u < n; ++u) {
        const std::array<int, 4> owner = grid.pos_vind_range(system.storage_index[u]);
        const Vector3I node(owner[0], owner[1], owner[2]);
        if (active_unknown(system, domain, active, node, owner[3]) != u) {
            continue;
        }
        for (int axis = 0; axis < 3; ++axis) {
            for (int side = 0; side < 2; ++side) {
                Vector3I next = node;
                next[axis] += side == 0 ? -1 : 1;
                const int v = active_unknown(system, domain, active, next, owner[3]);
                // A short periodic axis may join a node to itself; that edge does nothing.
                neighbours_[u][2 * axis + side] = v == u ? -1 : v;
            }
        }
    }
    // Keep an edge only if both ends see it, so every pass is symmetric.
    const std::vector<std::array<int, 6>> seen = neighbours_;
#pragma omp parallel for schedule(static)
    for (int u = 0; u < n; ++u) {
        for (int slot = 0; slot < 6; ++slot) {
            const int v = seen[u][slot];
            if (v >= 0 && seen[v][slot ^ 1] != u) {
                neighbours_[u][slot] = -1;
            }
        }
    }
    scratch_.resize(n);
}

void FieldSmoothing::apply(Field3d& unknowns) const {
    if (passes_ == 0) {
        return;
    }
    RECORD_TIMER;
    const int n = std::ssize(neighbours_);
    if (unknowns.size() != n) {
        throw std::invalid_argument("FieldSmoothing applies to the field unknowns");
    }
    for (int pass = 0; pass < passes_; ++pass) {
#pragma omp parallel for schedule(static)
        for (int u = 0; u < n; ++u) {
            double change = 0.0;
            for (int slot = 0; slot < 6; ++slot) {
                const int v = neighbours_[u][slot];
                if (v >= 0) {
                    change += unknowns[v] - unknowns[u];
                }
            }
            scratch_[u] = unknowns[u] + alpha_ * change;
        }
        std::swap(unknowns, scratch_);
    }
}

void FieldSmoothing::apply_storage(Field3d& field) const {
    if (passes_ == 0) {
        return;
    }
    Field3d values = system_->restrict(field);
    apply(values);
    const Field3d fixed = field;
    system_->prolong(values, fixed, field);
}
