#pragma once

#include <cstddef>

#include "cuda_memory.cuh"
#include "cuda_point_stencil.h"

namespace ecsim_cuda {
struct PushedParticle {
    Vector3R velocity;
    double power;
};

class PushFields {
   public:
    PushFields(const double* electric, const double* magnetic, std::size_t count, const Vector3I& strides);
    ~PushFields();
    PushFields(const PushFields&) = delete;
    PushFields& operator=(const PushFields&) = delete;

    // `across` (nullptr for the linear ECSIM force) holds one entry per particle.
    void update(const PointParticle* particles, const QuadraticAcross* across, std::size_t count, double alpha,
                double work_scale, PushedParticle* result);

   private:
    double* electric_ = nullptr;
    double* magnetic_ = nullptr;
    Vector3I strides_;
    // Persistent staging buffers: every cudaMalloc/cudaFree synchronizes the
    // whole device, so the batches must not allocate on each call.
    DeviceBuffer<PointParticle> input_;
    DeviceBuffer<QuadraticAcross> across_;
    DeviceBuffer<PushedParticle> output_;
};
}   // namespace ecsim_cuda
