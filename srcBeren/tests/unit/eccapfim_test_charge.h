#pragma once

#include "config/boundary_config.h"
#include "coupling/shape.h"
#include "simulation/eccapfim/algorithms_eccapfim.h"

namespace {
BoundaryConditionHandler make_periodic_bc(const Domain& domain) {
    const nlohmann::json config = {
        {"Boundary_conditions",
         nlohmann::json::parse(
             R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])")}};
    return boundary_conditions_from_config(config, domain);
}

// Independent endpoint charge for the continuity check, evaluated directly
// from the quadratic shape at the 27 nodes surrounding the nearest node.
void deposit_charge(Field3d& density, const Vector3R& position, double charge, const Domain& domain,
                    const BoundaryConditionHandler& bc) {
    const Vector3R r = domain.to_cell_coordinates(bc.wrap_periodic(position, domain));
    const Vector3I center = checked_floor_index(r + Vector3R::Constant(0.5));
    for (int i = center.x() - 1; i <= center.x() + 1; ++i) {
        for (int j = center.y() - 1; j <= center.y() + 1; ++j) {
            for (int k = center.z() - 1; k <= center.z() + 1; ++k) {
                const int x = algorithmsECCAPFIM::node_owner(i, 0, domain, bc);
                const int y = algorithmsECCAPFIM::node_owner(j, 1, domain, bc);
                const int z = algorithmsECCAPFIM::node_owner(k, 2, domain, bc);
                density(x, y, z, 0) += charge * Shape2(r.x() - i) * Shape2(r.y() - j) * Shape2(r.z() - k);
            }
        }
    }
}

}   // namespace
