#pragma once

#include <cuda_runtime.h>

#include <stdexcept>
#include <string>
#include <utility>

namespace ecsim_cuda {
inline void check(cudaError_t status, const char* operation) {
    if (status != cudaSuccess)
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}

template <typename T>
class DeviceBuffer {
   public:
    explicit DeviceBuffer(std::size_t count = 0) {
        reserve(count);
    }

    ~DeviceBuffer() {
        cudaFree(data_);
    }

    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;

    T* data() const {
        return data_;
    }

    std::size_t capacity() const {
        return count_;
    }

    void swap(DeviceBuffer& other) noexcept {
        std::swap(data_, other.data_);
        std::swap(count_, other.count_);
    }

    void reserve(std::size_t count) {
        if (count <= count_)
            return;
        if (data_ != nullptr)
            check(cudaFree(data_), "release CUDA buffer");
        data_ = nullptr;
        count_ = 0;
        check(cudaMalloc(&data_, count * sizeof(T)), "allocate CUDA buffer");
        count_ = count;
    }

    void upload(const T* host) {
        upload(host, count_);
    }

    void upload(const T* host, std::size_t count) {
        if (count != 0)
            check(cudaMemcpy(data_, host, count * sizeof(T), cudaMemcpyHostToDevice), "upload CUDA buffer");
    }

    void download(T* host) const {
        download(host, count_);
    }

    void download(T* host, std::size_t count) const {
        if (count != 0)
            check(cudaMemcpy(host, data_, count * sizeof(T), cudaMemcpyDeviceToHost), "download CUDA buffer");
    }

    void clear() {
        if (count_ != 0)
            check(cudaMemset(data_, 0, count_ * sizeof(T)), "clear CUDA buffer");
    }

   private:
    T* data_ = nullptr;
    std::size_t count_ = 0;
};

}   // namespace ecsim_cuda
