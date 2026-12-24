#include "runtime/profiler.h"
#include "simulation/boundary_conditions.h"
#include "utils/memory.h"

namespace {
Vector3R electric_position(const Domain& domain, int stored_component) {
    const std::array<int, 4> index = domain.grid.pos_vind_range(stored_component);
    return domain.storage_node_position(index[0], index[1], index[2], FieldType::ELECTRIC, index[3]);
}

// Zero the rows and the columns of the unknowns marked outside.
// Supports both global matrices (row_offset=0, num_rows=-1) and local-row
// matrices where local row `r` corresponds to global unknown `row_offset + r`.
void zero_rows_and_columns(Operator& mat, const std::vector<char>& outside, int row_offset, int num_rows) {
    const int n_rows = (num_rows >= 0) ? std::min(num_rows, static_cast<int>(mat.rows())) : static_cast<int>(mat.rows());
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
}   // namespace

void OpenBoundaryConditionArray::apply_to_fields(Field3d& field, FieldType field_type, const Domain& domain) {
    RECORD_TIMER;

    int slot = -1;
    FieldType geom_ft = FieldType::ELECTRIC;
    int nd = 3;
    if (field_type == FieldType::CURRENT || field_type == FieldType::ELECTRIC) {
        slot = 0;
        geom_ft = FieldType::ELECTRIC;
        nd = 3;
    } else if (field_type == FieldType::MAGNETIC) {
        slot = 1;
        geom_ft = FieldType::MAGNETIC;
        nd = 3;
    } else if (field_type == FieldType::DENSITY) {
        slot = 2;
        geom_ft = FieldType::DENSITY;
        nd = 1;
    } else {
        std::cerr << "OpenBoundaryCondition: unsupported field type\n";
        assert(false);
        return;
    }

    const Vector3I size = field.sizes();
    const bool has_cyl = domain.geom.use_cylinder;
    const double cyl_r = has_cyl ? domain.geom.cyl_radius : 0.0;
    FieldMaskCache& cache = field_cache_[slot];
    if (cache.size != size || cache.cell_size != domain.cell_size() || cache.has_cylinder != has_cyl ||
        cache.cyl_radius != cyl_r) {
        cache.indices.clear();
        for (int i = 0; i < size.x(); ++i) {
            for (int j = 0; j < size.y(); ++j) {
                for (int k = 0; k < size.z(); ++k) {
                    const int base = nd * (i * size.y() * size.z() + j * size.z() + k);
                    for (int d = 0; d < nd; ++d) {
                        const Vector3R pos = domain.storage_node_position(i, j, k, geom_ft, d);
                        for (int numBc = 0; numBc < createdBc_; ++numBc) {
                            if (domain.geom.is_outside_face(faces_[numBc], pos, -gaps_[numBc] + epss_[numBc])) {
                                cache.indices.push_back(base + d);
                                break;
                            }
                        }
                    }
                }
            }
        }
        cache.size = size;
        cache.cell_size = domain.cell_size();
        cache.has_cylinder = has_cyl;
        cache.cyl_radius = cyl_r;
    }

    double* __restrict__ data = field.data().data();
    const int* __restrict__ idx = cache.indices.data();
    const int count = static_cast<int>(cache.indices.size());
#pragma omp parallel for schedule(static) if (count >= 16384)
    for (int p = 0; p < count; ++p) {
        data[idx[p]] = 0.0;
    }
}

void OpenBoundaryConditionArray::apply_to_operator(Operator& mat, const Domain& domain,
                                                   const std::vector<int>& storage_index, int row_offset,
                                                   int num_rows) {
    RECORD_TIMER_PARAMS(sizeof(int) * (mat.rows() + mat.nonZeros()), timer::MeasureUnit::byte);
    const bool has_cyl = domain.geom.use_cylinder;
    const double cyl_r = has_cyl ? domain.geom.cyl_radius : 0.0;
    if (op_cache_.size != domain.size() || op_cache_.cell_size != domain.cell_size() ||
        op_cache_.has_cylinder != has_cyl || op_cache_.cyl_radius != cyl_r ||
        op_cache_.storage_ptr != storage_index.data() || op_cache_.storage_len != storage_index.size()) {
        const int total = static_cast<int>(storage_index.size());
        op_cache_.outside.resize(total);
#pragma omp parallel for schedule(static)
        for (int row = 0; row < total; ++row) {
            const Vector3R position = electric_position(domain, storage_index[row]);
            bool beyond = false;
            for (int bc = 0; bc < createdBc_ && !beyond; ++bc) {
                beyond = domain.geom.is_outside_face(faces_[bc], position, -gaps_[bc] + epss_[bc]);
            }
            op_cache_.outside[row] = beyond;
        }
        op_cache_.size = domain.size();
        op_cache_.cell_size = domain.cell_size();
        op_cache_.has_cylinder = has_cyl;
        op_cache_.cyl_radius = cyl_r;
        op_cache_.storage_ptr = storage_index.data();
        op_cache_.storage_len = storage_index.size();
    }
    zero_rows_and_columns(mat, op_cache_.outside, row_offset, num_rows);
}

ParticleFateResult OpenBoundaryConditionArray::classify_particle(const Particle& p, const ParticlesArray& /*particles*/,
                                                                 const Domain& domain, Face hit_face) const {
    for (int i = 0; i < createdBc_; ++i) {
        if (hit_face != Face::UNAVAILABLE ? hit_face == faces_[i] : domain.geom.is_outside_face(faces_[i], p.coord)) {
            return {ParticleFate::Removed, faces_[i]};
        }
    }
    return {};
}

void OpenBoundaryCondition::apply_to_fields(Field3d& field, FieldType field_type, const Domain& domain) {
    RECORD_TIMER;

    auto set_zero = [gap = gap_, eps = eps_](double& value, int i, int j, int k, int d, Face face, const Domain& dom,
                                             FieldType ft) {
        const Vector3R pos = dom.storage_node_position(i, j, k, ft, d);
        if (dom.geom.is_outside_face(face, pos, -gap + eps)) {
            value = 0.0;
        }
    };

    if (field_type == FieldType::CURRENT || field_type == FieldType::ELECTRIC) {
        const Vector3I size = field.sizes();
#pragma omp parallel for schedule(dynamic, 32) collapse(3)
        for (int i = 0; i < size.x(); ++i) {
            for (int j = 0; j < size.y(); ++j) {
                for (int k = 0; k < size.z(); ++k) {
                    for (int d = 0; d < 3; ++d) {
                        set_zero(field(i, j, k, d), i, j, k, d, face_, domain, FieldType::ELECTRIC);
                    }
                }
            }
        }
    } else if (field_type == FieldType::MAGNETIC) {
        const Vector3I size = field.sizes();
#pragma omp parallel for schedule(dynamic, 32) collapse(3)
        for (int i = 0; i < size.x(); ++i) {
            for (int j = 0; j < size.y(); ++j) {
                for (int k = 0; k < size.z(); ++k) {
                    for (int d = 0; d < 3; ++d) {
                        set_zero(field(i, j, k, d), i, j, k, d, face_, domain, FieldType::MAGNETIC);
                    }
                }
            }
        }
    } else if (field_type == FieldType::DENSITY) {
        const Vector3I size = field.sizes();
#pragma omp parallel for schedule(dynamic, 32) collapse(3)
        for (int i = 0; i < size.x(); ++i) {
            for (int j = 0; j < size.y(); ++j) {
                for (int k = 0; k < size.z(); ++k) {
                    set_zero(field(i, j, k, 0), i, j, k, 0, face_, domain, FieldType::DENSITY);
                }
            }
        }
    } else {
        std::cerr << "OpenBoundaryCondition: unsupported field type\n";
        assert(false);
    }
}

void OpenBoundaryCondition::apply_to_operator(Operator& mat, const Domain& domain,
                                              const std::vector<int>& storage_index, int row_offset, int num_rows) {
    RECORD_TIMER_PARAMS(sizeof(int) * (mat.rows() + mat.nonZeros()), timer::MeasureUnit::byte);
    const int total = static_cast<int>(storage_index.size());
    std::vector<char> outside(total);
#pragma omp parallel for schedule(static)
    for (int row = 0; row < total; ++row) {
        outside[row] = domain.geom.is_outside_face(face_, electric_position(domain, storage_index[row]), -gap_ + eps_);
    }
    zero_rows_and_columns(mat, outside, row_offset, num_rows);
}

ParticleFateResult OpenBoundaryCondition::classify_particle(const Particle& p, const ParticlesArray& /*particles*/,
                                                            const Domain& domain, Face hit_face) const {
    if (hit_face != Face::UNAVAILABLE ? hit_face != face_ : !domain.geom.is_outside_face(face_, p.coord)) {
        return {};
    }
    return {ParticleFate::Removed, face_};
}
