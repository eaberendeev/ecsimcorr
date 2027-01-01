#include "Damping.h"

#include <algorithm>
#include <cmath>

#include "grid/domain.h"
#include "runtime/profiler.h"

void Damping_Func(double& source, double i, double maxi, double& energyDamp, double coeff) {
    if (i >= maxi) {
        return;
    }
    const double a = (1.0 - coeff) / (maxi * maxi);
    const double damp = a * i * i + coeff;

    energyDamp += 0.5 * source * source * (1.0 - damp * damp);
    source *= damp;
}

namespace {
inline void damp_node_value(double& source, double i, double maxi, double coeff, bool owned, double& energyDamp) {
    if (owned) {
        Damping_Func(source, i, maxi, energyDamp, coeff);
    } else if (i < maxi) {
        const double a = (1.0 - coeff) / (maxi * maxi);
        const double damp = a * i * i + coeff;
        source *= damp;
    }
}
}   // namespace

double damping_fields(Field3d& fieldE, Field3d& fieldB, const Domain& domain, const DampingParameters& parameters) {
    RECORD_TIMER;
    if (parameters.type == DampingType::CircleXY) {
        return damping_fields_circleXY(fieldE, fieldB, domain, parameters);
    }
    if (parameters.type == DampingType::Rectangle) {
        return damping_fields_rectangle(fieldE, fieldB, parameters);
    }
    return 0.0;
}

double damping_fields_circleXY(Field3d& fieldE, Field3d& fieldB, const Domain& domain,
                               const DampingParameters& parameters) {
    RECORD_TIMER;
    const Vector3I sizes = fieldE.sizes();
    const Mpi::DomainDecomp decomp(sizes);
    // Damp the full allocated storage box pointwise so halo nodes match their
    // owners identically without a post-damping halo exchange; count absorbed
    // energy strictly on disjoint owned nodes [decomp.local_begin, local_end).
    const Vector3I b = fieldE.storage_begin();
    const Vector3I e = fieldE.storage_end();
    double energyDamp = 0.0;
    const double dx = domain.cell_size().x();
    const double coeff = parameters.coefficient;
    const int dampLeft = parameters.x_cells[0];
    const int dampRight = parameters.x_cells[1];
    const double dampSize = std::max(dampLeft, dampRight) * dx;
    const double dampRadius = 0.5 * dx * (sizes.x() - 1);
    const int dampRadiusInd = (sizes.x() - 1) / 2;

#pragma omp parallel for collapse(3) reduction(+ : energyDamp) schedule(static)
    for (int i = b.x(); i < e.x(); i++) {
        for (int j = b.y(); j < e.y(); j++) {
            for (int k = b.z(); k < e.z(); k++) {
                const double r = std::sqrt(
                    dx * dx * ((i - dampRadiusInd) * (i - dampRadiusInd) + (j - dampRadiusInd) * (j - dampRadiusInd)));
                if (r <= dampRadius - dampSize) {
                    continue;
                }
                const bool owned = decomp.contains(i, j, k);
                if (r >= dampRadius) {
                    for (int dim = 0; dim < 3; dim++) {
                        if (owned) {
                            energyDamp += 0.5 * (1.0 - coeff * coeff) *
                                          (fieldE(i, j, k, dim) * fieldE(i, j, k, dim) +
                                           fieldB(i, j, k, dim) * fieldB(i, j, k, dim));
                        }
                        fieldE(i, j, k, dim) *= coeff;
                        fieldB(i, j, k, dim) *= coeff;
                    }
                } else {
                    for (int dim = 0; dim < 3; dim++) {
                        damp_node_value(fieldE(i, j, k, dim), dampRadius - r, dampSize, coeff, owned, energyDamp);
                        damp_node_value(fieldB(i, j, k, dim), dampRadius - r, dampSize, coeff, owned, energyDamp);
                    }
                }
            }
        }
    }
    Mpi::allreduce(energyDamp, Mpi::Op::Sum);
    return energyDamp;
}

double damping_fields_rectangle(Field3d& fieldE, Field3d& fieldB, const DampingParameters& parameters) {
    RECORD_TIMER;
    const double coeff = parameters.coefficient;
    double energyDamp = 0.0;
    const Vector3I sizes = fieldE.sizes();
    const Mpi::DomainDecomp decomp(sizes);
    const Vector3I b = fieldE.storage_begin();
    const Vector3I e = fieldE.storage_end();

    auto damp_slab = [&](int axis, int width, bool high_side) {
        if (width <= 0) {
            return;
        }
        Vector3I sb = b;
        Vector3I se = e;
        if (high_side) {
            sb[axis] = std::max(sb[axis], sizes[axis] - width);
        } else {
            se[axis] = std::min(se[axis], width);
        }
        if (sb.x() >= se.x() || sb.y() >= se.y() || sb.z() >= se.z()) {
            return;
        }
#pragma omp parallel for collapse(3) reduction(+ : energyDamp) schedule(static)
        for (int i = sb.x(); i < se.x(); ++i) {
            for (int j = sb.y(); j < se.y(); ++j) {
                for (int k = sb.z(); k < se.z(); ++k) {
                    const int coord = axis == 0 ? i : (axis == 1 ? j : k);
                    const int dist = high_side ? (sizes[axis] - 1 - coord) : coord;
                    const bool owned = decomp.contains(i, j, k);
                    for (int dim = 0; dim < 3; ++dim) {
                        damp_node_value(fieldE(i, j, k, dim), dist, width, coeff, owned, energyDamp);
                        damp_node_value(fieldB(i, j, k, dim), dist, width, coeff, owned, energyDamp);
                    }
                }
            }
        }
    };

    damp_slab(0, parameters.x_cells[0], false);
    damp_slab(0, parameters.x_cells[1], true);
    damp_slab(1, parameters.y_cells[0], false);
    damp_slab(1, parameters.y_cells[1], true);
    damp_slab(2, parameters.z_cells[0], false);
    damp_slab(2, parameters.z_cells[1], true);

    Mpi::allreduce(energyDamp, Mpi::Op::Sum);
    return energyDamp;
}
