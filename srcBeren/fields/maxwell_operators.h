#pragma once

#include "fields/field_boundaries.h"
#include "fields/local_field_ops.h"
#include "grid/domain.h"
#include "utils/thread_partitioned_matrix.h"

// Yee placement: E=(x+1/2,y,z), (x,y+1/2,z), (x,y,z+1/2);
// B=(x,y+1/2,z+1/2), (x+1/2,y,z+1/2), (x+1/2,y+1/2,z).
// Ordinary sparse stencils for constructing a scheme's field equation.
// Temporary during initialization; no dt or particle response is included.
struct MaxwellStencils {
    Operator curlE;
    Operator curlB;
    Operator divE;
};

MaxwellStencils assemble_maxwell_stencils(const Domain& domain, const FieldBoundaryConditions& boundaries);

// Rows follow grid.local_storage_rows(), columns address the padded field.
struct LocalCurls {
    Operator curlE, curlB;
};

LocalCurls assemble_local_curls(const local_fields::LocalFieldGrid& grid, const FieldBoundaryConditions& boundaries);
Operator assemble_curl_product(const local_fields::LocalFieldGrid& grid, const FieldBoundaryConditions& boundaries,
                               const LocalCurls& curls);
Field3d yee_divergence(const Field3d& field, const Domain& domain, const FieldBoundaryConditions& boundaries);
