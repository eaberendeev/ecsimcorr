#include "Damping.h"

#include <algorithm>

#include "grid/domain.h"
#include "runtime/profiler.h"

void Damping_Func(double& source, double i, double maxi, double& energyDamp, double coeff) {
    double a, damp;
    if (i >= maxi) {
        return;
    }

    a = (1.0 - coeff) / (maxi * maxi);
    damp = a * i * i + coeff;

    energyDamp += 0.5 * source * source * (1.0 - damp * damp);
    source *= damp;
}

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
    const auto sizes = fieldE.sizes();
    const Mpi::DomainDecomp decomp(sizes);
    const Vector3I lo = decomp.local_begin;
    const Vector3I hi = decomp.local_end;
    double energyDamp = 0.0;
    const double dx = domain.cell_size().x();
    const double coeff = parameters.coefficient;
    const int dampLeft = parameters.x_cells[0];
    const int dampRight = parameters.x_cells[1];
    const double dampSize = std::max(dampLeft, dampRight) * dx;
    double dampRadius = 0.5 * dx * (sizes.x() - 1);
    int dampRadiusInd = (sizes.x() - 1) / 2;

#pragma omp parallel for collapse(3) reduction(+ : energyDamp) schedule(static)
    for (int i = lo.x(); i < hi.x(); i++) {
        for (int j = lo.y(); j < hi.y(); j++) {
            for (int k = lo.z(); k < hi.z(); k++) {
                double r = sqrt(
                    dx * dx * ((i - dampRadiusInd) * (i - dampRadiusInd) + (j - dampRadiusInd) * (j - dampRadiusInd)));
                if (r <= dampRadius - dampSize) {
                    continue;
                } else if (r >= dampRadius) {
                    for (int dim = 0; dim < 3; dim++) {
                        energyDamp +=
                            0.5 * (1.0 - coeff * coeff) *
                            (fieldE(i, j, k, dim) * fieldE(i, j, k, dim) + fieldB(i, j, k, dim) * fieldB(i, j, k, dim));
                        fieldE(i, j, k, dim) *= coeff;
                        fieldB(i, j, k, dim) *= coeff;
                    }
                } else {
                    for (int dim = 0; dim < 3; dim++) {
                        Damping_Func(fieldE(i, j, k, dim), dampRadius - r, dampSize, energyDamp, coeff);
                        Damping_Func(fieldB(i, j, k, dim), dampRadius - r, dampSize, energyDamp, coeff);
                    }
                }
            }
        }
    }
    Mpi::allreduce_sum(energyDamp);
    return energyDamp;
}

double damping_fields_rectangle(Field3d& fieldE, Field3d& fieldB, const DampingParameters& parameters) {
    RECORD_TIMER;
    const double coeff = parameters.coefficient;
    double energyDamp = 0.0;
    const auto sizes = fieldE.sizes();
    const Mpi::DomainDecomp decomp(sizes);
    const Vector3I lo = decomp.local_begin;
    const Vector3I hi = decomp.local_end;

    const int max_indx = sizes.x();
    const int max_indy = sizes.y();
    const int max_indz = sizes.z();

    const int dampSizeXLeft = parameters.x_cells[0];
    const int dampSizeYLeft = parameters.y_cells[0];
    const int dampSizeZLeft = parameters.z_cells[0];
    const int dampSizeXRight = parameters.x_cells[1];
    const int dampSizeYRight = parameters.y_cells[1];
    const int dampSizeZRight = parameters.z_cells[1];

    if (dampSizeXLeft > 0) {
        const int dampSize = dampSizeXLeft;
        const int i0 = lo.x();
        const int i1 = std::min(hi.x(), dampSize);
        if (i0 < i1) {
#pragma omp parallel for collapse(3) reduction(+ : energyDamp) schedule(static)
            for (int i = i0; i < i1; i++) {
                for (int j = lo.y(); j < hi.y(); j++) {
                    for (int k = lo.z(); k < hi.z(); k++) {
                        const int currentIndex = i;
                        for (int dim = 0; dim < 3; dim++) {
                            Damping_Func(fieldE(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                            Damping_Func(fieldB(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                        }
                    }
                }
            }
        }
    }
    if (dampSizeXRight > 0) {
        const int dampSize = dampSizeXRight;
        const int i0 = std::max(lo.x(), max_indx - dampSize);
        const int i1 = hi.x();
        if (i0 < i1) {
#pragma omp parallel for collapse(3) reduction(+ : energyDamp) schedule(static)
            for (int i = i0; i < i1; i++) {
                for (int j = lo.y(); j < hi.y(); j++) {
                    for (int k = lo.z(); k < hi.z(); k++) {
                        const int currentIndex = max_indx - 1 - i;
                        for (int dim = 0; dim < 3; dim++) {
                            Damping_Func(fieldE(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                            Damping_Func(fieldB(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                        }
                    }
                }
            }
        }
    }

    if (dampSizeYLeft > 0) {
        const int dampSize = dampSizeYLeft;
        const int j0 = lo.y();
        const int j1 = std::min(hi.y(), dampSize);
        if (j0 < j1) {
#pragma omp parallel for collapse(3) reduction(+ : energyDamp) schedule(static)
            for (int i = lo.x(); i < hi.x(); ++i) {
                for (int j = j0; j < j1; ++j) {
                    for (int k = lo.z(); k < hi.z(); ++k) {
                        const int currentIndex = j;
                        for (int dim = 0; dim < 3; dim++) {
                            Damping_Func(fieldE(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                            Damping_Func(fieldB(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                        }
                    }
                }
            }
        }
    }
    if (dampSizeYRight > 0) {
        const int dampSize = dampSizeYRight;
        const int j0 = std::max(lo.y(), max_indy - dampSize);
        const int j1 = hi.y();
        if (j0 < j1) {
#pragma omp parallel for collapse(3) reduction(+ : energyDamp) schedule(static)
            for (int i = lo.x(); i < hi.x(); ++i) {
                for (int j = j0; j < j1; ++j) {
                    for (int k = lo.z(); k < hi.z(); ++k) {
                        const int currentIndex = max_indy - 1 - j;
                        for (int dim = 0; dim < 3; dim++) {
                            Damping_Func(fieldE(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                            Damping_Func(fieldB(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                        }
                    }
                }
            }
        }
    }
    if (dampSizeZLeft > 0) {
        const int dampSize = dampSizeZLeft;
        const int k0 = lo.z();
        const int k1 = std::min(hi.z(), dampSize);
        if (k0 < k1) {
#pragma omp parallel for collapse(3) reduction(+ : energyDamp) schedule(static)
            for (int i = lo.x(); i < hi.x(); ++i) {
                for (int j = lo.y(); j < hi.y(); ++j) {
                    for (int k = k0; k < k1; ++k) {
                        const int currentIndex = k;
                        for (int dim = 0; dim < 3; dim++) {
                            Damping_Func(fieldE(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                            Damping_Func(fieldB(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                        }
                    }
                }
            }
        }
    }
    if (dampSizeZRight > 0) {
        const int dampSize = dampSizeZRight;
        const int k0 = std::max(lo.z(), max_indz - dampSize);
        const int k1 = hi.z();
        if (k0 < k1) {
#pragma omp parallel for collapse(3) reduction(+ : energyDamp) schedule(static)
            for (int i = lo.x(); i < hi.x(); ++i) {
                for (int j = lo.y(); j < hi.y(); ++j) {
                    for (int k = k0; k < k1; ++k) {
                        const int currentIndex = max_indz - 1 - k;
                        for (int dim = 0; dim < 3; dim++) {
                            Damping_Func(fieldE(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                            Damping_Func(fieldB(i, j, k, dim), currentIndex, dampSize, energyDamp, coeff);
                        }
                    }
                }
            }
        }
    }

    Mpi::allreduce_sum(energyDamp);
    return energyDamp;
}
