#include <algorithm>
#include <iterator>
#include <limits>
#include <vector>

#include "particle_array.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"

ParticleMoments ParticlesArray::diagnostic_moments() const {
    RECORD_TIMER;

    const Vector3I begin = cells_.local_begin();
    const Vector3I extent = cells_.local_extent();
    Array2D<ParticleMoments> rowMoments(extent.x(), extent.y());
    const double factor = 0.5 * mass() * mpw();
#pragma omp parallel for collapse(2) schedule(dynamic, 4)
    for (int li = 0; li < extent.x(); ++li) {
        for (int lj = 0; lj < extent.y(); ++lj) {
            double ex = 0, ey = 0, ez = 0;
            int64_t count = 0;
            const int i = begin.x() + li;
            const int j = begin.y() + lj;
            for (int lk = 0; lk < extent.z(); ++lk) {
                const ParticleBin& cell = cells_(i, j, begin.z() + lk);
                const int n = static_cast<int>(cell.size());
                if (n == 0) {
                    continue;
                }
                count += n;
                const double* __restrict__ vx = cell.vx();
                const double* __restrict__ vy = cell.vy();
                const double* __restrict__ vz = cell.vz();
                double sx = 0, sy = 0, sz = 0;
#pragma omp simd reduction(+ : sx, sy, sz)
                for (int p = 0; p < n; ++p) {
                    sx += vx[p] * vx[p];
                    sy += vy[p] * vy[p];
                    sz += vz[p] * vz[p];
                }
                ex += factor * sx;
                ey += factor * sy;
                ez += factor * sz;
            }
            rowMoments(li, lj) = {Vector3R(ex, ey, ez), count};
        }
    }
    // Sum rows in mesh order: reproducible for any thread count, with O(Nx*Ny) storage.
    double ex = 0, ey = 0, ez = 0;
    int64_t count = 0;
    for (int li = 0; li < extent.x(); ++li) {
        for (int lj = 0; lj < extent.y(); ++lj) {
            const ParticleMoments& m = rowMoments(li, lj);
            ex += m.kinetic.x();
            ey += m.kinetic.y();
            ez += m.kinetic.z();
            count += m.count;
        }
    }

    Vector3R res(ex, ey, ez);
    Mpi::allreduce(&res.x(), 3, Mpi::Op::Sum);
    Mpi::allreduce(count, Mpi::Op::Sum);

    return {res, count};
}

double ParticlesArray::get_kinetic_energy() const {
    RECORD_TIMER;
    double sum_v2 = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : sum_v2)
    for (int k = 0; k < cells_.local_size(); ++k) {
        const ParticleBin& cell = cells_.data()[k];
        const int n = static_cast<int>(cell.size());
        if (n == 0) {
            continue;
        }
        const double* __restrict__ vx = cell.vx();
        const double* __restrict__ vy = cell.vy();
        const double* __restrict__ vz = cell.vz();
        double local = 0;
#pragma omp simd reduction(+ : local)
        for (int i = 0; i < n; ++i) {
            local += vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i];
        }
        sum_v2 += local;
    }
    double energy = 0.5 * mpw() * mass() * sum_v2;
    Mpi::allreduce(energy, Mpi::Op::Sum);
    return energy;
}

double ParticlesArray::get_kinetic_energy(int dim) const {
    RECORD_TIMER;
    double sum_v2 = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : sum_v2)
    for (int k = 0; k < cells_.local_size(); ++k) {
        const ParticleBin& cell = cells_.data()[k];
        const int n = static_cast<int>(cell.size());
        if (n == 0) {
            continue;
        }
        const double* __restrict__ vd = dim == 0 ? cell.vx() : (dim == 1 ? cell.vy() : cell.vz());
        double local = 0;
#pragma omp simd reduction(+ : local)
        for (int i = 0; i < n; ++i) {
            local += vd[i] * vd[i];
        }
        sum_v2 += local;
    }
    double energy = 0.5 * mpw() * mass() * sum_v2;
    Mpi::allreduce(energy, Mpi::Op::Sum);
    return energy;
}

Vector3R ParticlesArray::get_kinetic_energy_component() const {
    RECORD_TIMER;
    double enx = 0, eny = 0, enz = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : enx, eny, enz)
    for (int k = 0; k < cells_.local_size(); ++k) {
        const ParticleBin& cell = cells_.data()[k];
        const int n = static_cast<int>(cell.size());
        if (n == 0) {
            continue;
        }
        const double* __restrict__ vx = cell.vx();
        const double* __restrict__ vy = cell.vy();
        const double* __restrict__ vz = cell.vz();
        double sx = 0, sy = 0, sz = 0;
#pragma omp simd reduction(+ : sx, sy, sz)
        for (int i = 0; i < n; ++i) {
            sx += vx[i] * vx[i];
            sy += vy[i] * vy[i];
            sz += vz[i] * vz[i];
        }
        enx += sx;
        eny += sy;
        enz += sz;
    }
    const double factor = 0.5 * mpw() * mass();
    double values[3] = {factor * enx, factor * eny, factor * enz};
    Mpi::allreduce(values, 3, Mpi::Op::Sum);
    return Vector3R(values[0], values[1], values[2]);
}

double ParticlesArray::get_kinetic_energy(int dim1, int dim2) const {
    RECORD_TIMER;
    double sum_v2 = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : sum_v2)
    for (int k = 0; k < cells_.local_size(); ++k) {
        const ParticleBin& cell = cells_.data()[k];
        const int n = static_cast<int>(cell.size());
        if (n == 0) {
            continue;
        }
        const double* __restrict__ v1 = dim1 == 0 ? cell.vx() : (dim1 == 1 ? cell.vy() : cell.vz());
        const double* __restrict__ v2 = dim2 == 0 ? cell.vx() : (dim2 == 1 ? cell.vy() : cell.vz());
        double local = 0;
#pragma omp simd reduction(+ : local)
        for (int i = 0; i < n; ++i) {
            local += v1[i] * v1[i] + v2[i] * v2[i];
        }
        sum_v2 += local;
    }
    double energy = 0.5 * mpw() * mass() * sum_v2;
    Mpi::allreduce(energy, Mpi::Op::Sum);
    return energy;
}

EnergySpectrum ParticlesArray::calculate_energy_spectrum() const {
    RECORD_TIMER;
    const int num_bins = 1000;
    double min_energy = std::numeric_limits<double>::max();
    double max_energy = std::numeric_limits<double>::lowest();
    const double factor = 0.5 * mpw() * mass();

#pragma omp parallel for schedule(dynamic, 64) reduction(min : min_energy) reduction(max : max_energy)
    for (int k = 0; k < cells_.local_size(); ++k) {
        const ParticleBin& cell = cells_.data()[k];
        const int n = static_cast<int>(cell.size());
        const double* __restrict__ vx = cell.vx();
        const double* __restrict__ vy = cell.vy();
        const double* __restrict__ vz = cell.vz();
        for (int i = 0; i < n; ++i) {
            const double e = factor * (vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i]);
            if (e < min_energy) {
                min_energy = e;
            }
            if (e > max_energy) {
                max_energy = e;
            }
        }
    }
    Mpi::allreduce(min_energy, Mpi::Op::Min);
    Mpi::allreduce(max_energy, Mpi::Op::Max);

    if (min_energy == max_energy) {
        min_energy -= 0.1;
        max_energy += 0.1;
    }
    double bin_width = (max_energy - min_energy) / num_bins;

    std::vector<int> counts(num_bins, 0);
#pragma omp parallel
    {
        std::vector<int> local_counts(num_bins, 0);
#pragma omp for schedule(dynamic, 64)
        for (int k = 0; k < cells_.local_size(); ++k) {
            const ParticleBin& cell = cells_.data()[k];
            const int n = static_cast<int>(cell.size());
            const double* __restrict__ vx = cell.vx();
            const double* __restrict__ vy = cell.vy();
            const double* __restrict__ vz = cell.vz();
            for (int i = 0; i < n; ++i) {
                const double e = factor * (vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i]);
                int index = static_cast<int>((e - min_energy) / bin_width);
                index = std::clamp(index, 0, num_bins - 1);
                local_counts[index]++;
            }
        }
#pragma omp critical
        {
            for (int i = 0; i < num_bins; ++i) {
                counts[i] += local_counts[i];
            }
        }
    }
    Mpi::allreduce(counts.data(), num_bins, Mpi::Op::Sum);
    return EnergySpectrum(counts, min_energy, max_energy);
}
