#pragma once

#include <cuda_runtime.h>

#include <limits>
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
        if (count > std::numeric_limits<std::size_t>::max() / sizeof(T))
            throw std::length_error("CUDA buffer size overflows");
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
        if (count > count_)
            throw std::out_of_range("upload exceeds CUDA buffer capacity");
        if (count == 0)
            return;
        if (host == nullptr)
            throw std::invalid_argument("upload CUDA buffer from a null host pointer");
        check(cudaMemcpy(data_, host, count * sizeof(T), cudaMemcpyHostToDevice), "upload CUDA buffer");
    }

    void download(T* host) const {
        download(host, count_);
    }

    void download(T* host, std::size_t count) const {
        if (count > count_)
            throw std::out_of_range("download exceeds CUDA buffer capacity");
        if (count == 0)
            return;
        if (host == nullptr)
            throw std::invalid_argument("download CUDA buffer to a null host pointer");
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

// One pinned host value for a transfer queued with other step results.
template <typename T>
class PinnedValue {
   public:
    PinnedValue() {
        check(cudaMallocHost(&data_, sizeof(T)), "allocate pinned CUDA result");
    }

    ~PinnedValue() {
        cudaFreeHost(data_);
    }

    PinnedValue(const PinnedValue&) = delete;
    PinnedValue& operator=(const PinnedValue&) = delete;

    void download(const T* device) {
        check(cudaMemcpyAsync(data_, device, sizeof(T), cudaMemcpyDeviceToHost), "queue CUDA result download");
    }

    const T& value() const {
        return *data_;
    }

   private:
    T* data_ = nullptr;
};

}   // namespace ecsim_cuda
