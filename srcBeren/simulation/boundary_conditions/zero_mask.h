#pragma once

#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>

#include "fields/field_boundaries.h"
#include "grid/domain.h"
#include "runtime/profiler.h"
#include "utils/containers.h"
#include "utils/memory.h"

namespace boundary_detail {

// Cached zeroing mask shared by OpenBoundaryCondition and OpenBoundaryConditionArray.
class ZeroMask {
   public:
    template <typename IsOutside>
    void apply_to_field(Field3d& field, FieldType field_type, const Domain& domain, const IsOutside& is_outside) {
        int slot = -1, nd = 3;
        FieldType geom_ft = FieldType::ELECTRIC;
        if (!resolve_field_slot(field_type, slot, geom_ft, nd)) {
            std::cerr << "OpenBoundaryCondition: unsupported field type\n";
            assert(false);
            return;
        }
        FieldCache& cache = field_cache_[slot];
        const FieldKey key{make_geom_key(domain, field.sizes()), field.origin(), field.alloc_size()};
        if (cache.key != key) {
            cache.indices.clear();
            const Vector3I b = field.storage_begin(), e = field.storage_end();
            for (int i = b.x(); i < e.x(); ++i) {
                for (int j = b.y(); j < e.y(); ++j) {
                    for (int k = b.z(); k < e.z(); ++k) {
                        const int base = field.local_flat_index(i, j, k, 0);
                        for (int d = 0; d < nd; ++d) {
                            if (is_outside(domain.storage_node_position(i, j, k, geom_ft, d))) {
                                cache.indices.push_back(base + d);
                            }
                        }
                    }
                }
            }
            cache.key = key;
        }
        double* __restrict__ data = field.data().data();
        const int* __restrict__ idx = cache.indices.data();
        const int count = static_cast<int>(cache.indices.size());
#pragma omp parallel for schedule(static) if (count >= 16384)
        for (int p = 0; p < count; ++p) {
            data[idx[p]] = 0.0;
        }
    }

    template <typename IsOutside>
    void apply_to_operator(Operator& mat, const Domain& domain, const std::vector<int>& storage_index, int row_offset,
                           int num_rows, const IsOutside& is_outside) {
        const OperatorKey key{make_geom_key(domain, domain.size()), storage_index.data(), storage_index.size()};
        if (op_cache_.key != key) {
            const int total = static_cast<int>(storage_index.size());
            op_cache_.outside.resize(total);
#pragma omp parallel for schedule(static)
            for (int row = 0; row < total; ++row) {
                const std::array<int, 4> idx = domain.grid.pos_vind_range(storage_index[row]);
                op_cache_.outside[row] =
                    is_outside(domain.storage_node_position(idx[0], idx[1], idx[2], FieldType::ELECTRIC, idx[3]));
            }
            op_cache_.key = key;
        }
        zero_rows_and_columns(mat, op_cache_.outside, row_offset, num_rows);
    }

   private:
    struct GeomKey {
        bool operator==(const GeomKey&) const = default;

        Vector3I size{0, 0, 0};
        Vector3R cell_size{0.0, 0.0, 0.0};
        bool has_cylinder = false;
        double cyl_radius = 0.0;
    };

    struct FieldKey {
        bool operator==(const FieldKey&) const = default;

        GeomKey geom;
        Vector3I origin{0, 0, 0};
        Vector3I alloc_size{0, 0, 0};
    };

    struct OperatorKey {
        bool operator==(const OperatorKey&) const = default;

        GeomKey geom;
        const int* storage_ptr = nullptr;
        size_t storage_len = 0;
    };

    static GeomKey make_geom_key(const Domain& domain, const Vector3I& size) noexcept {
        return {size, domain.cell_size(), domain.geom.use_cylinder,
                domain.geom.use_cylinder ? domain.geom.cyl_radius : 0.0};
    }

    static bool resolve_field_slot(FieldType ft, int& slot, FieldType& geom_ft, int& nd) noexcept {
        if (ft == FieldType::CURRENT || ft == FieldType::ELECTRIC) {
            slot = 0;
            geom_ft = FieldType::ELECTRIC;
            nd = 3;
            return true;
        }
        if (ft == FieldType::MAGNETIC) {
            slot = 1;
            geom_ft = FieldType::MAGNETIC;
            nd = 3;
            return true;
        }
        if (ft == FieldType::DENSITY) {
            slot = 2;
            geom_ft = FieldType::DENSITY;
            nd = 1;
            return true;
        }
        return false;
    }

    static void zero_rows_and_columns(Operator& mat, const std::vector<char>& outside, int row_offset, int num_rows) {
        const int n_rows =
            (num_rows >= 0) ? std::min(num_rows, static_cast<int>(mat.rows())) : static_cast<int>(mat.rows());
        RECORD_TIMER_PARAMS(sizeof(int) * (n_rows + mat.nonZeros()), timer::MeasureUnit::byte);
        mat.makeCompressed();
        const VectorView<double> values(mat.valuePtr(), mat.nonZeros());
        const VectorView<const int> outer(mat.outerIndexPtr(), mat.rows() + 1);
        const VectorView<const int> inner(mat.innerIndexPtr(), mat.nonZeros());
#pragma omp parallel for schedule(dynamic, 1024)
        for (int row = 0; row < n_rows; ++row) {
            if (outside[row_offset + row]) {
                for (int p = outer[row]; p < outer[row + 1]; ++p) {
                    values[p] = 0.0;
                }
            } else {
                for (int p = outer[row]; p < outer[row + 1]; ++p) {
                    if (outside[inner[p]]) {
                        values[p] = 0.0;
                    }
                }
            }
        }
    }

    struct FieldCache {
        FieldKey key;
        std::vector<int> indices;
    };

    struct OperatorCache {
        OperatorKey key;
        std::vector<char> outside;
    };

    FieldCache field_cache_[3];
    OperatorCache op_cache_;
};

}   // namespace boundary_detail
