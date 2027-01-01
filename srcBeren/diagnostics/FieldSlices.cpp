#include "FieldSlices.h"

#include <algorithm>
#include <cmath>
#include <span>

#include "runtime/profiler.h"

SliceIndices slice_indices(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& z,
                           const Domain& domain) {
    RECORD_TIMER;
    SliceIndices indices;
    const std::array<std::span<const double>, 3> coordinates{x, y, z};
    for (int axis = 0; axis < 3; ++axis) {
        indices[axis].reserve(coordinates[axis].size());
        for (double coordinate : coordinates[axis]) {
            // Planes are stored by storage index: the node nearest the coordinate plus the ghost layer.
            Vector3R point(0, 0, 0);
            point[axis] = coordinate;
            indices[axis].push_back(std::lround(domain.to_storage_cell_coordinates(point)[axis]));
        }
    }
    return indices;
}

void include_slice_indices(SliceIndices& target, const SliceIndices& source) {
    RECORD_TIMER;
    for (int axis = 0; axis < 3; ++axis) {
        for (int position : source[axis]) {
            if (std::find(target[axis].begin(), target[axis].end(), position) == target[axis].end()) {
                target[axis].push_back(position);
            }
        }
    }
}

FieldSlices make_field_slices(const Vector3I& sizes, int components, const SliceIndices& positions) {
    RECORD_TIMER;
    FieldSlices slices;
    for (int axis = 0; axis < 3; ++axis) {
        for (int position : positions[axis]) {
            if (position < 0 || position >= sizes[axis]) {
                continue;
            }
            Vector3I plane_size = sizes;
            plane_size[axis] = 1;
            slices.push_back({axis, position, Field3d(plane_size, components)});
            slices.back().values.setZero();
        }
    }
    return slices;
}

void add_field_to_slices(FieldSlices& slices, const Field3d& field, const Field3d* extra) {
    RECORD_TIMER;
    const Mpi::DomainDecomp partition(field.sizes());
    for (FieldSlice& plane : slices) {
        const Vector3I sizes = plane.values.sizes();
        // Each iteration updates one plane node; no shared deposition/atomics.
#pragma omp parallel for collapse(3) schedule(static) if (blas::useOmp(static_cast<int>(plane.values.size())))
        for (int i = 0; i < sizes.x(); ++i) {
            for (int j = 0; j < sizes.y(); ++j) {
                for (int k = 0; k < sizes.z(); ++k) {
                    Vector3I node(i, j, k);
                    node[plane.axis] = plane.position;
                    if (!partition.contains(node.x(), node.y(), node.z())) {
                        continue;
                    }
                    for (int d = 0; d < field.nd(); ++d) {
                        double value = field(node.x(), node.y(), node.z(), d);
                        if (extra) {
                            value += (*extra)(node.x(), node.y(), node.z(), d);
                        }
                        plane.values(i, j, k, d) += value;
                    }
                }
            }
        }
    }
}

void collect_slices(FieldSlices& slices) {
    for (FieldSlice& plane : slices) {
        Mpi::sum_to_root(plane.values.data().data(), static_cast<int>(plane.values.size()));
    }
}

FieldSlices sample_slices(const SliceIndices& planes, const Field3d& field, const Field3d* extra) {
    FieldSlices result = make_field_slices(field.sizes(), field.nd(), planes);
    add_field_to_slices(result, field, extra);
    collect_slices(result);
    return result;
}
