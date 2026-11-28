#include "cuda_gather.cuh"
#include "cuda_memory.cuh"
#include "cuda_particle_push_kernel.h"
#include "particles/boris_velocity.h"

namespace ecsim_cuda {
namespace {
__global__ void update_velocities(const PointParticle* particles, std::size_t count, const double* electric,
                                  const double* magnetic, Vector3I strides, double alpha, double work_scale,
                                  PushedParticle* results) {
    const std::size_t index = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (index >= count)
        return;
    const PointParticle& particle = particles[index];
    const Vector3R e = gather<false>(electric, particle.stencil, strides);
    const Vector3R b = gather<true>(magnetic, particle.stencil, strides);
    const Vector3R velocity = borisPusher::updated_velocity(particle.velocity, alpha, e, b);
    results[index] = {velocity, work_scale * (particle.velocity + velocity).dot(e)};
}
}   // namespace

PushFields::PushFields(const double* electric, const double* magnetic, std::size_t count, const Vector3I& strides)
    : strides_(strides) {
    const std::size_t bytes = count * sizeof(double);
    try {
        check(cudaMalloc(&electric_, bytes), "allocate CUDA electric field");
        check(cudaMalloc(&magnetic_, bytes), "allocate CUDA magnetic field");
        check(cudaMemcpy(electric_, electric, bytes, cudaMemcpyHostToDevice), "upload CUDA electric field");
        check(cudaMemcpy(magnetic_, magnetic, bytes, cudaMemcpyHostToDevice), "upload CUDA magnetic field");
    } catch (...) {
        cudaFree(magnetic_);
        cudaFree(electric_);
        throw;
    }
}

PushFields::~PushFields() {
    cudaFree(magnetic_);
    cudaFree(electric_);
}

void PushFields::update(const PointParticle* particles, std::size_t count, double alpha, double work_scale,
                        PushedParticle* result) {
    if (count == 0)
        return;
    input_.reserve(count);
    output_.reserve(count);
    input_.upload(particles, count);
    constexpr int threads = 128;
    const unsigned blocks = (count + threads - 1) / threads;
    update_velocities<<<blocks, threads>>>(input_.data(), count, electric_, magnetic_, strides_, alpha, work_scale,
                                           output_.data());
    check(cudaGetLastError(), "launch CUDA Boris push");
    output_.download(result, count);
}
}   // namespace ecsim_cuda
