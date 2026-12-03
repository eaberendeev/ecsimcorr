#pragma once

#include <cuComplex.h>
#include <cufft.h>

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "cuda_memory.cuh"
#include "cuda_resident.h"

namespace ecsim_cuda {
namespace fft_corrector {

inline void check_fft(cufftResult result, const char* operation) {
    if (result != CUFFT_SUCCESS)
        throw std::runtime_error(std::string(operation) + " (cuFFT error " + std::to_string(result) + ")");
}

class Transform {
   public:
    Transform(const Vector3I& periods, int half_z, cufftType direction) {
        int lengths[] = {periods[0], periods[1], periods[2]};
        int real[] = {periods[0], periods[1], periods[2]};
        int complex[] = {periods[0], periods[1], half_z};
        check_fft(cufftPlanMany(&plan_, 3, lengths, direction == CUFFT_D2Z ? real : complex, 3, 1,
                                direction == CUFFT_D2Z ? complex : real, 3, 1, direction, 3),
                  "create periodic CUDA corrector transform");
    }

    ~Transform() {
        cufftDestroy(plan_);
    }

    Transform(const Transform&) = delete;
    Transform& operator=(const Transform&) = delete;

    cufftHandle get() const {
        return plan_;
    }

   private:
    cufftHandle plan_ = 0;
};

// On each Fourier mode curlB curlE = |d|^2 I - d d^H, where
// d is the forward Yee difference. Invert this rank-one update analytically.
__global__ void solve_modes(int count, int ny, int half_z, const cuDoubleComplex* dx, const cuDoubleComplex* dy,
                            const cuDoubleComplex* dz, double curl_scale, double normalization,
                            cuDoubleComplex* field) {
    const int mode = blockIdx.x * blockDim.x + threadIdx.x;
    if (mode >= count)
        return;
    const cuDoubleComplex d[] = {dx[mode / (ny * half_z)], dy[mode / half_z % ny], dz[mode % half_z]};
    cuDoubleComplex* values = field + 3 * mode;
    cuDoubleComplex projection{};
    double square = 0.0;
    for (int c = 0; c < 3; ++c) {
        projection = cuCadd(projection, cuCmul(cuConj(d[c]), values[c]));
        square += d[c].x * d[c].x + d[c].y * d[c].y;
    }
    const double scale = normalization / (1.0 + curl_scale * square);
    const cuDoubleComplex longitudinal = make_cuDoubleComplex(curl_scale * projection.x, curl_scale * projection.y);
    for (int c = 0; c < 3; ++c) {
        const cuDoubleComplex value = cuCadd(values[c], cuCmul(d[c], longitudinal));
        values[c] = make_cuDoubleComplex(scale * value.x, scale * value.y);
    }
}

class Solver {
   public:
    static bool matches_compact_layout(const ResidentInput& input) {
        const Vector3I& periods = input.periods;
        if (input.correction.rows != 3 * periods[0] * periods[1] * periods[2] || input.boundary.dirichlet_count != 0)
            return false;
        int row = 0;
        for (int x = 0; x < periods[0]; ++x)
            for (int y = 0; y < periods[1]; ++y)
                for (int z = 0; z < periods[2]; ++z) {
                    const Vector3I storage(x + GHOST_CELLS, y + GHOST_CELLS, z + GHOST_CELLS);
                    const int base = storage.dot(input.grid.strides);
                    for (int c = 0; c < 3; ++c)
                        if (input.unknown_to_storage[row++] != base + c)
                            return false;
                }
        return true;
    }

    explicit Solver(const ResidentInput& input)
        : periods_(input.periods),
          half_z_(periods_[2] / 2 + 1),
          modes_(periods_[0] * periods_[1] * half_z_),
          curl_scale_(0.25 * input.dt * input.dt),
          normalization_(3.0 / input.correction.rows),
          forward_(periods_, half_z_, CUFFT_D2Z),
          inverse_(periods_, half_z_, CUFFT_Z2D),
          spectrum_(std::size_t(3) * modes_),
          differences_(periods_[0] + periods_[1] + half_z_) {
        std::vector<cuDoubleComplex> differences;
        differences.reserve(differences_.capacity());
        for (int axis = 0; axis < 3; ++axis) {
            const int period = periods_[axis];
            const int count = axis == 2 ? half_z_ : period;
            const double spacing = input.grid.cell_size[axis];
            for (int k = 0; k < count; ++k) {
                const int signed_k = k > period / 2 ? k - period : k;
                const double angle = 2.0 * std::acos(-1.0) * signed_k / period;
                const double imaginary = 2 * signed_k == period ? 0.0 : std::sin(angle) / spacing;
                differences.push_back(make_cuDoubleComplex((std::cos(angle) - 1.0) / spacing, imaginary));
            }
        }
        differences_.upload(differences.data());
    }

    void solve(double* rhs, double* output) {
        check_fft(cufftExecD2Z(forward_.get(), rhs, spectrum_.data()),
                  "apply periodic CUDA corrector forward transform");
        constexpr int threads = 128;
        const unsigned blocks = (std::size_t(modes_) + threads - 1) / threads;
        const cuDoubleComplex* dx = differences_.data();
        const cuDoubleComplex* dy = dx + periods_[0];
        const cuDoubleComplex* dz = dy + periods_[1];
        solve_modes<<<blocks, threads>>>(modes_, periods_[1], half_z_, dx, dy, dz, curl_scale_, normalization_,
                                         spectrum_.data());
        check(cudaGetLastError(), "invert periodic CUDA corrector Fourier symbol");
        check_fft(cufftExecZ2D(inverse_.get(), spectrum_.data(), output),
                  "apply periodic CUDA corrector inverse transform");
    }

   private:
    const Vector3I periods_;
    const int half_z_, modes_;
    const double curl_scale_, normalization_;
    Transform forward_, inverse_;
    DeviceBuffer<cuDoubleComplex> spectrum_, differences_;
};
}   // namespace fft_corrector
}   // namespace ecsim_cuda
