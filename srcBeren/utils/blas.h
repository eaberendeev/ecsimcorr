#pragma once

#include <omp.h>

#include <Eigen/Dense>
#include <cassert>
#include <cmath>
#include <limits>
#include <type_traits>

#include "runtime/profiler.h"

namespace blas {

static inline bool useOmp(int size) {
    return size >= 1024 * 16;
}

// Dot of 2 vectors with run-to run reproducibility in the same vector and omp configuration
// Accept lazy vector differences, so dot(a - b, c - b) needs no scratch vectors.
template <typename X, typename Y, typename inner_t = double>
static inline typename X::Scalar dot(const Eigen::MatrixBase<X>& x, const Eigen::MatrixBase<Y>& y) {
    using T = typename X::Scalar;
    static_assert(X::ColsAtCompileTime == 1 && Y::ColsAtCompileTime == 1);
    static_assert(std::is_same_v<T, typename Y::Scalar>);
    assert(x.rows() == y.rows());
    const int size = x.rows();
    RECORD_TIMER_PARAMS(2 * size * sizeof(T), timer::MeasureUnit::byte);

    inner_t res = inner_t{0};

    if (useOmp(size)) {
        const int nthr = omp_get_max_threads();
        // Per-thread partial sums; the final summation runs in a fixed thread
        // order below, which makes the result reproducible for a given vector
        // and thread count (no reduction tree, no uninitialized entries).
        inner_t partialRes[nthr];
        int usedThreads = std::numeric_limits<int>::max();
#pragma omp parallel num_threads(nthr)
        {
#pragma omp master
            usedThreads = omp_get_num_threads();
            inner_t threadLocalRes = 0;
#pragma omp for simd
            for (int i = 0; i < size; ++i) {
                threadLocalRes += static_cast<inner_t>(x[i]) * static_cast<inner_t>(y[i]);
            }
            partialRes[omp_get_thread_num()] = threadLocalRes;
        }

        for (int i = 0; i < usedThreads; ++i) {
            res += partialRes[i];
        }

    } else {
#pragma omp simd
        for (int i = 0; i < size; ++i) {
            res += static_cast<inner_t>(x[i]) * static_cast<inner_t>(y[i]);
        }
    }

    return static_cast<T>(res);
}

// Squared norm of vector with run-to run reproducibility in the same vector and omp configuration
template <typename T, typename inner_t = double>
static inline T squaredNorm(const Eigen::VectorX<T>& x) {
    const int size = x.rows();
    RECORD_TIMER_PARAMS(size * sizeof(T), timer::MeasureUnit::byte);

    inner_t res = inner_t{0};

    if (useOmp(size)) {
        const int nthr = omp_get_max_threads();
        inner_t partialRes[nthr];
        int usedThreads = std::numeric_limits<int>::max();
#pragma omp parallel num_threads(nthr)
        {
#pragma omp master
            usedThreads = omp_get_num_threads();
            inner_t threadLocalRes = 0;
#pragma omp for simd
            for (int i = 0; i < size; ++i) {
                threadLocalRes += static_cast<inner_t>(x[i]) * static_cast<inner_t>(x[i]);
            }
            partialRes[omp_get_thread_num()] = threadLocalRes;
        }

        for (int i = 0; i < usedThreads; ++i) {
            res += partialRes[i];
        }
    } else {
#pragma omp simd
        for (int i = 0; i < size; ++i) {
            res += static_cast<inner_t>(x[i]) * static_cast<inner_t>(x[i]);
        }
    }

    return static_cast<T>(res);
}

template <typename T, typename inner_t = double>
static inline T norm(const Eigen::VectorX<T>& x) {
    return std::sqrt(squaredNorm<T, inner_t>(x));
}

// If ||x||!=0, then returns dot(x, y)/||x||^2; else returns 0. Hold run-to run reproducibility for the same vectors and
// omp configuration
template <typename T, typename inner_t = double>
static inline T normalizedDot(const Eigen::VectorX<T>& x, const Eigen::VectorX<T>& y) {
    assert(x.rows() == y.rows());
    const int size = x.rows();
    RECORD_TIMER_PARAMS(2 * size * sizeof(T), timer::MeasureUnit::byte);

    inner_t dot = inner_t{0};
    inner_t squaredNorm = inner_t{0};

    if (useOmp(size)) {
        const int nthr = omp_get_max_threads();
        // Per-thread partial sums; the final summation runs in a fixed thread
        // order below, which makes the result reproducible for a given vector
        // and thread count (no reduction tree, no uninitialized entries).
        inner_t partialDot[nthr];
        inner_t partialSquaredNorm[nthr];
        int usedThreads = std::numeric_limits<int>::max();
#pragma omp parallel num_threads(nthr)
        {
#pragma omp master
            usedThreads = omp_get_num_threads();
            inner_t threadLocalDot = 0;
            inner_t threadLocalSquaredNorm = 0;
#pragma omp for simd
            for (int i = 0; i < size; ++i) {
                const inner_t x2 = static_cast<inner_t>(x[i]);
                const inner_t y2 = static_cast<inner_t>(y[i]);
                threadLocalDot += x2 * y2;
                threadLocalSquaredNorm += x2 * x2;
            }
            partialDot[omp_get_thread_num()] = threadLocalDot;
            partialSquaredNorm[omp_get_thread_num()] = threadLocalSquaredNorm;
        }

        for (int i = 0; i < usedThreads; ++i) {
            dot += partialDot[i];
            squaredNorm += partialSquaredNorm[i];
        }

    } else {
#pragma omp simd
        for (int i = 0; i < size; ++i) {
            const inner_t x2 = static_cast<inner_t>(x[i]);
            const inner_t y2 = static_cast<inner_t>(y[i]);
            dot += x2 * y2;
            squaredNorm += x2 * x2;
        }
    }

    if (squaredNorm == 0) {
        return T{0};
    } else {
        return static_cast<T>(dot / squaredNorm);
    }
}

template <typename T>
static inline void fill(Eigen::VectorX<T>& a, T value) {
    const int size = a.rows();
    RECORD_TIMER_PARAMS(size * sizeof(T), timer::MeasureUnit::byte);
    if (useOmp(size)) {
#pragma omp parallel for schedule(static)
        for (int i = 0; i < size; ++i) {
            a[i] = value;
        }
    } else {
#pragma omp simd
        for (int i = 0; i < size; ++i) {
            a[i] = value;
        }
    }
}

// a *= coeff
template <typename T>
static inline void scale(Eigen::VectorX<T>& a, T coeff) {
    const int size = a.rows();
    RECORD_TIMER_PARAMS(size * sizeof(T), timer::MeasureUnit::byte);
    if (useOmp(size)) {
#pragma omp parallel for simd schedule(static)
        for (int i = 0; i < size; ++i) {
            a[i] *= coeff;
        }
    } else {
#pragma omp simd
        for (int i = 0; i < size; ++i) {
            a[i] *= coeff;
        }
    }
}

// y = alpha * x + beta * y
template <typename T, typename inner_t = double>
static inline void axpby(T alpha, const Eigen::VectorX<T>& x, T beta, Eigen::VectorX<T>& y) {
    assert(x.rows() == y.rows());
    const int size = x.rows();
    RECORD_TIMER_PARAMS(2 * size * sizeof(T), timer::MeasureUnit::byte);

    if (beta == T{1}) {
        const inner_t alpha2 = static_cast<inner_t>(alpha);
        if (useOmp(size)) {
#pragma omp parallel for simd schedule(static)
            for (int i = 0; i < size; ++i) {
                const inner_t x2 = static_cast<inner_t>(x[i]);
                const inner_t y2 = static_cast<inner_t>(y[i]);
                y[i] = static_cast<T>(alpha2 * x2 + y2);
            }
        } else {
#pragma omp simd
            for (int i = 0; i < size; ++i) {
                const inner_t x2 = static_cast<inner_t>(x[i]);
                const inner_t y2 = static_cast<inner_t>(y[i]);
                y[i] = static_cast<T>(alpha2 * x2 + y2);
            }
        }
    } else {
        const inner_t alpha2 = static_cast<inner_t>(alpha);
        const inner_t beta2 = static_cast<inner_t>(beta);
        if (useOmp(size)) {
#pragma omp parallel for simd schedule(static)
            for (int i = 0; i < size; ++i) {
                const inner_t x2 = static_cast<inner_t>(x[i]);
                const inner_t y2 = static_cast<inner_t>(y[i]);
                y[i] = static_cast<T>(alpha2 * x2 + beta2 * y2);
            }
        } else {
#pragma omp simd
            for (int i = 0; i < size; ++i) {
                const inner_t x2 = static_cast<inner_t>(x[i]);
                const inner_t y2 = static_cast<inner_t>(y[i]);
                y[i] = static_cast<T>(alpha2 * x2 + beta2 * y2);
            }
        }
    }
}

// z = alpha * x + beta * y
template <typename T, typename inner_t = double>
static inline void sum(const T alpha, const Eigen::VectorX<T>& x, const T beta, const Eigen::VectorX<T>& y,
                       Eigen::VectorX<T>& z) {
    assert(x.rows() == y.rows() && x.rows() == z.rows());
    const int size = x.rows();
    RECORD_TIMER_PARAMS(2 * size * sizeof(T), timer::MeasureUnit::byte);

    if (alpha == T{1} && beta == T{1}) {
        if (useOmp(size)) {
#pragma omp parallel for simd schedule(static)
            for (int i = 0; i < size; ++i) {
                z[i] = x[i] + y[i];
            }
        } else {
#pragma omp simd
            for (int i = 0; i < size; ++i) {
                z[i] = x[i] + y[i];
            }
        }
    } else {
        const inner_t alpha2 = static_cast<inner_t>(alpha);
        const inner_t beta2 = static_cast<inner_t>(beta);
        if (useOmp(size)) {
#pragma omp parallel for simd schedule(static)
            for (int i = 0; i < size; ++i) {
                const inner_t x2 = static_cast<inner_t>(x[i]);
                const inner_t y2 = static_cast<inner_t>(y[i]);
                z[i] = static_cast<T>(alpha2 * x2 + beta2 * y2);
            }
        } else {
#pragma omp simd
            for (int i = 0; i < size; ++i) {
                const inner_t x2 = static_cast<inner_t>(x[i]);
                const inner_t y2 = static_cast<inner_t>(y[i]);
                z[i] = static_cast<T>(alpha2 * x2 + beta2 * y2);
            }
        }
    }
}

// y = x
template <typename T1, typename T2>
static inline void copy(const Eigen::VectorX<T1>& x, Eigen::VectorX<T2>& y) {
    assert(x.rows() == y.rows());
    const int size = x.rows();
    RECORD_TIMER_PARAMS(size * std::max(sizeof(T1), sizeof(T2)), timer::MeasureUnit::byte);

    if (useOmp(size)) {
#pragma omp parallel for schedule(static)
        for (int i = 0; i < size; ++i) {
            y[i] = static_cast<T2>(x[i]);
        }
    } else {
#pragma omp simd
        for (int i = 0; i < size; ++i) {
            y[i] = static_cast<T2>(x[i]);
        }
    }
}

// a *= b (element-wise)
template <typename T>
static inline void cwise_mul(Eigen::VectorX<T>& a, const Eigen::VectorX<T>& b) {
    assert(a.rows() == b.rows());
    const int size = a.rows();
    RECORD_TIMER_PARAMS(2 * size * sizeof(T), timer::MeasureUnit::byte);

    if (useOmp(size)) {
#pragma omp parallel for simd schedule(static)
        for (int i = 0; i < size; ++i) {
            a[i] *= b[i];
        }
    } else {
#pragma omp simd
        for (int i = 0; i < size; ++i) {
            a[i] *= b[i];
        }
    }
}

// c = a * b (element-wise)
template <typename T>
static inline void cwise_mul(const Eigen::VectorX<T>& a, const Eigen::VectorX<T>& b, Eigen::VectorX<T>& c) {
    assert(a.rows() == b.rows() && a.rows() == c.rows());
    const int size = a.rows();
    RECORD_TIMER_PARAMS(3 * size * sizeof(T), timer::MeasureUnit::byte);

    if (useOmp(size)) {
#pragma omp parallel for simd schedule(static)
        for (int i = 0; i < size; ++i) {
            c[i] = a[i] * b[i];
        }
    } else {
#pragma omp simd
        for (int i = 0; i < size; ++i) {
            c[i] = a[i] * b[i];
        }
    }
}

template <typename T>
static inline bool allFinite(const Eigen::VectorX<T>& x) {
    const int size = x.rows();
    RECORD_TIMER_PARAMS(size * sizeof(T), timer::MeasureUnit::byte);

    int finite = 1;
    if (useOmp(size)) {
#pragma omp parallel for reduction(& : finite)
        for (int i = 0; i < size; ++i) {
            if (!std::isfinite(x[i])) {
                finite = 0;
            }
        }
    } else {
        for (int i = 0; i < size; ++i) {
            if (!std::isfinite(x[i])) {
                finite = 0;
            }
        }
    }
    return finite != 0;
}

}   // namespace blas
