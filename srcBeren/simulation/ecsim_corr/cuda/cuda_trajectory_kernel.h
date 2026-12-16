#pragma once

#include <cstddef>

#include "core/vector3.h"

namespace ecsim_cuda {
inline constexpr int trajectory_nodes = 4;

struct CurrentSegment {
    Vector3I storage_origin;
    double start[3][trajectory_nodes];
    double end[3][trajectory_nodes];
};

class TrajectoryCurrent {
   public:
    TrajectoryCurrent(const Vector3I& size, const Vector3I& strides, const Vector3I& periods, const Vector3R& scale,
                      const double* current, std::size_t count);
    ~TrajectoryCurrent();
    TrajectoryCurrent(const TrajectoryCurrent&) = delete;
    TrajectoryCurrent& operator=(const TrajectoryCurrent&) = delete;

    void add(const CurrentSegment* segments, std::size_t count);
    void download(double* current);

   private:
    Vector3I size_;
    Vector3I strides_;
    Vector3I periods_;
    Vector3R scale_;
    std::size_t count_;
    double* current_ = nullptr;
    CurrentSegment* segments_ = nullptr;
    std::size_t capacity_ = 0;
};
}   // namespace ecsim_cuda
