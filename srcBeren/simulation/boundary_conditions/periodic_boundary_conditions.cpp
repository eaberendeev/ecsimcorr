#include "runtime/profiler.h"
#include "simulation/boundary_conditions.h"
#include "utils/field_halo.h"

namespace {
int periodic_axis(Face face) {
    if (face == Face::XMIN || face == Face::XMAX) {
        return 0;
    }
    if (face == Face::YMIN || face == Face::YMAX) {
        return 1;
    }
    if (face == Face::ZMIN || face == Face::ZMAX) {
        return 2;
    }
    assert(false && "Periodic boundary requires a Cartesian face");
    return 0;
}

}   // namespace

void PeriodicBoundaryCondition::apply_to_fields(Field3d& field, FieldType field_type, const Domain&) {
    RECORD_TIMER;
    if (field_type != FieldType::CURRENT && field_type != FieldType::DENSITY) {
        return;
    }

    fold_periodic_axis(field, Vector3I(0, 0, 0), field.sizes(), periodic_axis(face_), GHOST_CELLS);
}
