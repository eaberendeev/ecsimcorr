#include "runtime/profiler.h"
#include "simulation/boundary_conditions.h"

void OpenBoundaryConditionArray::apply_to_fields(Field3d& field, FieldType field_type, const Domain& domain) {
    RECORD_TIMER;
    zero_mask_.apply_to_field(field, field_type, domain, [&](const Vector3R& pos) {
        for (int i = 0; i < createdBc_; ++i) {
            if (domain.geom.is_outside_face(faces_[i], pos, -gaps_[i] + epss_[i])) {
                return true;
            }
        }
        return false;
    });
}

void OpenBoundaryConditionArray::apply_to_operator(Operator& mat, const Domain& domain,
                                                   const std::vector<int>& storage_index, int row_offset,
                                                   int num_rows) {
    RECORD_TIMER_PARAMS(sizeof(int) * (mat.rows() + mat.nonZeros()), timer::MeasureUnit::byte);
    zero_mask_.apply_to_operator(mat, domain, storage_index, row_offset, num_rows, [&](const Vector3R& pos) {
        for (int i = 0; i < createdBc_; ++i) {
            if (domain.geom.is_outside_face(faces_[i], pos, -gaps_[i] + epss_[i])) {
                return true;
            }
        }
        return false;
    });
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
    zero_mask_.apply_to_field(field, field_type, domain, [&](const Vector3R& pos) {
        return domain.geom.is_outside_face(face_, pos, -gap_ + eps_);
    });
}

void OpenBoundaryCondition::apply_to_operator(Operator& mat, const Domain& domain,
                                              const std::vector<int>& storage_index, int row_offset, int num_rows) {
    RECORD_TIMER_PARAMS(sizeof(int) * (mat.rows() + mat.nonZeros()), timer::MeasureUnit::byte);
    zero_mask_.apply_to_operator(mat, domain, storage_index, row_offset, num_rows, [&](const Vector3R& pos) {
        return domain.geom.is_outside_face(face_, pos, -gap_ + eps_);
    });
}

ParticleFateResult OpenBoundaryCondition::classify_particle(const Particle& p, const ParticlesArray& /*particles*/,
                                                            const Domain& domain, Face hit_face) const {
    if (hit_face != Face::UNAVAILABLE ? hit_face != face_ : !domain.geom.is_outside_face(face_, p.coord)) {
        return {};
    }
    return {ParticleFate::Removed, face_};
}
