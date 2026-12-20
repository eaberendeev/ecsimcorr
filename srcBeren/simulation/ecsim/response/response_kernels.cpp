#include "response_kernels.h"

#include "coupling/stencil.h"
#include "runtime/profiler.h"

namespace ecsim_response {
void update_Lmat2(const Particle& particle, const Domain& domain, double charge, double mass, double mpw,
                  const Field3d& fieldB, const double dt, Block& currentBlock, PredictedCurrent* current) {
    const int SMAX = 2;
    const Vector3R coordLoc = domain.to_cell_coordinates(particle.coord);
    const Vector3I no_origin = checked_floor_index(coordLoc);
    const Vector3I sh_origin = linear_half_shifted_origin(coordLoc, no_origin);
    const Stencil3D<2> no = make_linear_stencil_at(coordLoc, no_origin);
    const Stencil3D<2> sh = make_linear_stencil_at(coordLoc, sh_origin, Vector3R::Constant(0.5));
    // Raw field/block storage is entered only after logical support selection.
    const Vector3I cell = to_storage_index(no.origin);
    const Vector3I cell05 = to_storage_index(sh.origin);
    const int cellLocX = cell.x(), cellLocY = cell.y(), cellLocZ = cell.z();
    const int cellLocX05 = cell05.x(), cellLocY05 = cell05.y(), cellLocZ05 = cell05.z();

    Vector3R B = Vector3R::Zero();
    // Keep the reference i/j/k gather order and multiplication order.
    for (int i = 0; i < SMAX; ++i) {
        const int indx = cellLocX + i;
        const int indx05 = cellLocX05 + i;
        for (int j = 0; j < SMAX; ++j) {
            const int indy = cellLocY + j;
            const int indy05 = cellLocY05 + j;
            for (int k = 0; k < SMAX; ++k) {
                const int indz = cellLocZ + k;
                const int indz05 = cellLocZ05 + k;
                const double wx = no(i, Axis::X) * sh(j, Axis::Y) * sh(k, Axis::Z);
                const double wy = sh(i, Axis::X) * no(j, Axis::Y) * sh(k, Axis::Z);
                const double wz = sh(i, Axis::X) * sh(j, Axis::Y) * no(k, Axis::Z);
                B.x() += (wx * fieldB(indx, indy05, indz05, 0));
                B.y() += (wy * fieldB(indx05, indy, indz05, 1));
                B.z() += (wz * fieldB(indx05, indy05, indz, 2));
            }
        }
    }
    const double q_m = charge / mass;
    const Vector3R b = 0.5 * dt * q_m * B;

    const double betaI = mpw * charge / (1.0 + b.squaredNorm());
    const double betaL = 0.25 * dt * dt * q_m * betaI;

    const int xOffset = sh.origin.x() - no.origin.x() - XIndexer::offset_x;
    const int yOffset = sh.origin.y() - no.origin.y() - YIndexer::offset_y;
    const int zOffset = sh.origin.z() - no.origin.z() - ZIndexer::offset_z;
    // Predicted current buffer, one node below the cell: unshifted nodes at +1.
    const Vector3I currentOffset = sh.origin - no.origin + Vector3I::Constant(1);

    double matB[3][3] = {{1.0 + b.x() * b.x(), +b.z() + b.x() * b.y(), -b.y() + b.x() * b.z()},
                         {-b.z() + b.y() * b.x(), 1.0 + b.y() * b.y(), +b.x() + b.y() * b.z()},
                         {+b.y() + b.z() * b.x(), -b.x() + b.z() * b.y(), 1.0 + b.z() * b.z()}};

    Vector3R predicted = Vector3R::Zero();
    if (current) {
        const Vector3R& v = particle.velocity;
        for (int c = 0; c < 3; ++c) {
            predicted[c] = betaI * (matB[c][0] * v.x() + matB[c][1] * v.y() + matB[c][2] * v.z());
        }
    }

    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            matB[i][j] *= betaL;
        }
    }

    Vector3d sAll[SMAX * SMAX * SMAX];
    Vector3i idxAll[SMAX * SMAX * SMAX];

    for (int i = 0; i < SMAX; ++i) {
        for (int j = 0; j < SMAX; ++j) {
            for (int k = 0; k < SMAX; ++k) {
                const int ix = (i * SMAX + j) * SMAX + k;
                const Vector3d weights = {
                    sh(i, Axis::X) * no(j, Axis::Y) * no(k, Axis::Z),
                    no(i, Axis::X) * sh(j, Axis::Y) * no(k, Axis::Z),
                    no(i, Axis::X) * no(j, Axis::Y) * sh(k, Axis::Z),
                };
                sAll[ix] = weights;

                idxAll[ix] = {
                    BlockDims::indX(xOffset + i, j, k),
                    BlockDims::indY(i, yOffset + j, k),
                    BlockDims::indZ(i, j, zOffset + k),
                };
                if (current) {
                    (*current)(currentOffset.x() + i, 1 + j, 1 + k, 0) += predicted.x() * weights[0];
                    (*current)(1 + i, currentOffset.y() + j, 1 + k, 1) += predicted.y() * weights[1];
                    (*current)(1 + i, 1 + j, currentOffset.z() + k, 2) += predicted.z() * weights[2];
                }
            }
        }
    }
    for (int i1 = 0; i1 < SMAX; ++i1) {
        for (int j1 = 0; j1 < SMAX; ++j1) {
            for (int k1 = 0; k1 < SMAX; ++k1) {
                const int ix1 = (i1 * SMAX + j1) * SMAX + k1;
                const Vector3d& s1 = sAll[ix1];
                const Vector3i& idx1 = idxAll[ix1];

                for (int i2 = 0; i2 < SMAX; ++i2) {
                    for (int j2 = 0; j2 < SMAX; ++j2) {
                        for (int k2 = 0; k2 < SMAX; ++k2) {
                            const int ix2 = (i2 * SMAX + j2) * SMAX + k2;
                            const Vector3d& s2 = sAll[ix2];
                            const Vector3i& idx2 = idxAll[ix2];

                            for (int c1 = 0; c1 < 3; ++c1) {
                                const int rowIndex = idx1[c1];
                                for (int c2 = 0; c2 < 3; ++c2) {
                                    const int colIndex = idx2[c2];
                                    currentBlock(rowIndex, colIndex, c1 * 3 + c2) += s1[c1] * s2[c2] * matB[c1][c2];
                                }
                            }
                        }   // k2
                    }   // j2
                }   // i2
            }   // k1
        }   // j1
    }   // i1
}

// update_Lmat2 with the response T of the marker instead of the
// Crank-Nicolson rotation of a particle.
void update_point(const Vector3R& coord, const Eigen::Matrix3d& response, [[maybe_unused]] const Vector3I& storage_cell,
                  const Domain& domain, Block& block) {
    constexpr int SMAX = 2;
    const Vector3R coordLoc = domain.to_cell_coordinates(coord);
    const Vector3I no_origin = checked_floor_index(coordLoc);
    assert(to_storage_index(no_origin) == storage_cell && "the point lies in its storage cell");
    const Stencil3D<2> no = make_linear_stencil_at(coordLoc, no_origin);
    const Stencil3D<2> sh =
        make_linear_stencil_at(coordLoc, linear_half_shifted_origin(coordLoc, no_origin), Vector3R::Constant(0.5));
    const int xOffset = sh.origin.x() - no.origin.x() - XIndexer::offset_x;
    const int yOffset = sh.origin.y() - no.origin.y() - YIndexer::offset_y;
    const int zOffset = sh.origin.z() - no.origin.z() - ZIndexer::offset_z;

    Vector3d sAll[SMAX * SMAX * SMAX];
    Vector3i idxAll[SMAX * SMAX * SMAX];
    for (int i = 0; i < SMAX; ++i) {
        for (int j = 0; j < SMAX; ++j) {
            for (int k = 0; k < SMAX; ++k) {
                const int ix = (i * SMAX + j) * SMAX + k;
                sAll[ix] = {
                    sh(i, Axis::X) * no(j, Axis::Y) * no(k, Axis::Z),
                    no(i, Axis::X) * sh(j, Axis::Y) * no(k, Axis::Z),
                    no(i, Axis::X) * no(j, Axis::Y) * sh(k, Axis::Z),
                };
                idxAll[ix] = {
                    BlockDims::indX(xOffset + i, j, k),
                    BlockDims::indY(i, yOffset + j, k),
                    BlockDims::indZ(i, j, zOffset + k),
                };
            }
        }
    }

    for (int ix1 = 0; ix1 < SMAX * SMAX * SMAX; ++ix1) {
        for (int ix2 = 0; ix2 < SMAX * SMAX * SMAX; ++ix2) {
            for (int c1 = 0; c1 < 3; ++c1) {
                for (int c2 = 0; c2 < 3; ++c2) {
                    block(idxAll[ix1][c1], idxAll[ix2][c2], c1 * 3 + c2) +=
                        sAll[ix1][c1] * sAll[ix2][c2] * response(c1, c2);
                }
            }
        }
    }
}

/* The same as update_Lmat2, but deals with an array of coordinates => much better CPU utilization
 */
template <int size>
void update_Lmat2(const VectorView<const Particle> particles, const Domain& domain, double charge, double mass,
                  double mpw, const Field3d& fieldB, const double dt, Block& currentBlock, PredictedCurrent* current) {
    constexpr int SMAX = 2;
    static_assert(size > 0);

    const Vector3R firstCoordLoc = domain.to_cell_coordinates(particles[0].coord);
    const Vector3I no_origin = checked_floor_index(firstCoordLoc);
    const Vector3I sh_origin = linear_half_shifted_origin(firstCoordLoc, no_origin);
    const Vector3I cell = to_storage_index(no_origin);
    const Vector3I cell05 = to_storage_index(sh_origin);
    const int cellLocX = cell.x(), cellLocY = cell.y(), cellLocZ = cell.z();
    const int cellLocX05 = cell05.x(), cellLocY05 = cell05.y(), cellLocZ05 = cell05.z();

    Eigen::Matrix<double, size, SMAX> sx;
    Eigen::Matrix<double, size, SMAX> sy;
    Eigen::Matrix<double, size, SMAX> sz;
    Eigen::Matrix<double, size, SMAX> sx05;
    Eigen::Matrix<double, size, SMAX> sy05;
    Eigen::Matrix<double, size, SMAX> sz05;

    for (int i = 0; i < size; ++i) {
        const Vector3R coordLoc = domain.to_cell_coordinates(particles[i].coord);
        // Batch grouping guarantees both origins. Check only in Debug.
        assert(checked_floor_index(coordLoc) == no_origin);
        assert(checked_floor_index(coordLoc - Vector3R::Constant(0.5)) == sh_origin);
        // Keep weights in the vector kernel's structure-of-arrays layout.
        // Both supports are known; no temporary point stencils are needed.
        const Vector3R fraction = coordLoc - Vector3R(no_origin.x(), no_origin.y(), no_origin.z());
        const Vector3R shifted_fraction =
            (coordLoc - Vector3R::Constant(0.5)) - Vector3R(sh_origin.x(), sh_origin.y(), sh_origin.z());
        sx(i, 1) = fraction.x();
        sx(i, 0) = 1.0 - sx(i, 1);
        sy(i, 1) = fraction.y();
        sy(i, 0) = 1.0 - sy(i, 1);
        sz(i, 1) = fraction.z();
        sz(i, 0) = 1.0 - sz(i, 1);
        sx05(i, 1) = shifted_fraction.x();
        sx05(i, 0) = 1.0 - sx05(i, 1);
        sy05(i, 1) = shifted_fraction.y();
        sy05(i, 0) = 1.0 - sy05(i, 1);
        sz05(i, 1) = shifted_fraction.z();
        sz05(i, 0) = 1.0 - sz05(i, 1);
    }

    std::array<Vector3R, size> B;

    Eigen::Vector<double, SMAX * SMAX * SMAX> xBuf;
    Eigen::Vector<double, SMAX * SMAX * SMAX> yBuf;
    Eigen::Vector<double, SMAX * SMAX * SMAX> zBuf;
    for (int i = 0; i < SMAX; ++i) {
        const int indx = cellLocX + i;
        const int indx05 = cellLocX05 + i;
        for (int j = 0; j < SMAX; ++j) {
            const int indy = cellLocY + j;
            const int indy05 = cellLocY05 + j;
            for (int k = 0; k < SMAX; ++k) {
                const int ix = (i * 2 + j) * 2 + k;
                const int indz = cellLocZ + k;
                const int indz05 = cellLocZ05 + k;
                xBuf[ix] = fieldB(indx, indy05, indz05, 0);
                yBuf[ix] = fieldB(indx05, indy, indz05, 1);
                zBuf[ix] = fieldB(indx05, indy05, indz, 2);
            }
        }
    }

    for (int ix = 0; ix < size; ++ix) {
        B[ix] = Vector3R::Zero();
        for (int i = 0; i < SMAX; ++i) {
            for (int j = 0; j < SMAX; ++j) {
                const double wx0 = sx(ix, i) * sy05(ix, j);
                const double wy0 = sx05(ix, i) * sy(ix, j);
                const double wz0 = sx05(ix, i) * sy05(ix, j);
                for (int k = 0; k < SMAX; ++k) {
                    const int ix2 = (i * 2 + j) * 2 + k;
                    const double tmpX = xBuf[ix2];
                    const double tmpY = yBuf[ix2];
                    const double tmpZ = zBuf[ix2];
                    const double wx = wx0 * sz05(ix, k);
                    const double wy = wy0 * sz05(ix, k);
                    const double wz = wz0 * sz(ix, k);
                    B[ix].x() += wx * tmpX;
                    B[ix].y() += wy * tmpY;
                    B[ix].z() += wz * tmpZ;
                }
            }
        }
    }

    const double q_m = charge / mass;
    const int xOffset = sh_origin.x() - no_origin.x() - XIndexer::offset_x;
    const int yOffset = sh_origin.y() - no_origin.y() - YIndexer::offset_y;
    const int zOffset = sh_origin.z() - no_origin.z() - ZIndexer::offset_z;
    // Predicted current buffer, one node below the cell: unshifted nodes at +1.
    const Vector3I currentOffset = sh_origin - no_origin + Vector3I::Constant(1);

    Eigen::Matrix<Eigen::Vector<double, size>, 3, 3> matB;
    Eigen::Matrix<double, size, 3> predicted;
    for (int i = 0; i < size; ++i) {
        const Vector3R b = 0.5 * dt * q_m * B[i];
        const double betaI = mpw * charge / (1.0 + b.squaredNorm());
        const double betaL = 0.25 * dt * dt * q_m * betaI;
        double tmp[3][3] = {{1.0 + b.x() * b.x(), +b.z() + b.x() * b.y(), -b.y() + b.x() * b.z()},
                            {-b.z() + b.y() * b.x(), 1.0 + b.y() * b.y(), +b.x() + b.y() * b.z()},
                            {+b.y() + b.z() * b.x(), -b.x() + b.z() * b.y(), 1.0 + b.z() * b.z()}};
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k) {
                matB(j, k)(i) = betaL * tmp[j][k];
            }
        }
        if (current) {
            const Vector3R& v = particles[i].velocity;
            for (int c = 0; c < 3; ++c) {
                predicted(i, c) = betaI * (tmp[c][0] * v.x() + tmp[c][1] * v.y() + tmp[c][2] * v.z());
            }
        }
    }

    Eigen::Vector<Eigen::Matrix<double, size, 3>, SMAX * SMAX * SMAX> sAll;

    Vector3i idxAll[SMAX * SMAX * SMAX];

    for (int i = 0; i < SMAX; ++i) {
        for (int j = 0; j < SMAX; ++j) {
            for (int k = 0; k < SMAX; ++k) {
                const int ix = (i * SMAX + j) * SMAX + k;
                // Current of the batch at the three nodes of this support point.
                Vector3d sums = Vector3d::Zero();
                for (int l = 0; l < size; ++l) {
                    const Vector3d weights{
                        sx05(l, i) * sy(l, j) * sz(l, k),
                        sx(l, i) * sy05(l, j) * sz(l, k),
                        sx(l, i) * sy(l, j) * sz05(l, k),
                    };
                    sAll(ix).row(l) = weights;
                    if (current) {
                        sums += predicted.row(l).transpose().cwiseProduct(weights);
                    }
                }

                idxAll[ix] = {
                    BlockDims::indX(xOffset + i, j, k),
                    BlockDims::indY(i, yOffset + j, k),
                    BlockDims::indZ(i, j, zOffset + k),
                };
                if (current) {
                    (*current)(currentOffset.x() + i, 1 + j, 1 + k, 0) += sums[0];
                    (*current)(1 + i, currentOffset.y() + j, 1 + k, 1) += sums[1];
                    (*current)(1 + i, 1 + j, currentOffset.z() + k, 2) += sums[2];
                }
            }
        }
    }

    for (int i1 = 0; i1 < SMAX; ++i1) {
        for (int j1 = 0; j1 < SMAX; ++j1) {
            for (int k1 = 0; k1 < SMAX; ++k1) {
                const int ix1 = (i1 * SMAX + j1) * SMAX + k1;
                const Vector3i& idx1 = idxAll[ix1];
                const Eigen::Matrix<double, size, 3>& sLoc1 = sAll(ix1);

                for (int i2 = 0; i2 < SMAX; ++i2) {
                    for (int j2 = 0; j2 < SMAX; ++j2) {
                        for (int k2 = 0; k2 < SMAX; ++k2) {
                            const int ix2 = (i2 * SMAX + j2) * SMAX + k2;
                            const Vector3i& idx2 = idxAll[ix2];
                            const Eigen::Matrix<double, size, 3>& sLoc2 = sAll(ix2);

                            for (int c1 = 0; c1 < 3; ++c1) {
                                const int rowIndex = idx1[c1];
                                for (int c2 = 0; c2 < 3; ++c2) {
                                    const int colIndex = idx2[c2];
                                    const Eigen::Vector<double, size>& matBLoc = matB(c1, c2);
                                    double acc = 0.0;
#pragma omp simd reduction(+ : acc)
                                    for (int ix = 0; ix < size; ix += 1) {
                                        acc += sLoc1(ix, c1) * sLoc2(ix, c2) * matBLoc(ix);
                                    }
                                    currentBlock(rowIndex, colIndex, c1 * 3 + c2) += acc;
                                }
                            }
                        }   // k2
                    }   // j2
                }   // i2
            }   // k1
        }   // j1
    }   // i1
}

template void update_Lmat2<2>(const VectorView<const Particle>, const Domain&, double, double, double, const Field3d&,
                              double, Block&, PredictedCurrent*);
template void update_Lmat2<4>(const VectorView<const Particle>, const Domain&, double, double, double, const Field3d&,
                              double, Block&, PredictedCurrent*);
template void update_Lmat2<8>(const VectorView<const Particle>, const Domain&, double, double, double, const Field3d&,
                              double, Block&, PredictedCurrent*);
template void update_Lmat2<16>(const VectorView<const Particle>, const Domain&, double, double, double, const Field3d&,
                               double, Block&, PredictedCurrent*);

}   // namespace ecsim_response
