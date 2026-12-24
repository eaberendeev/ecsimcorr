#include <omp.h>

#include <Eigen/Dense>
#include <type_traits>

#include "runtime/profiler.h"

namespace blas {

static inline bool useOmp(int size) {
    return size >= 1024 * 16;
}

// Dot of 2 vectors with run-to run reproducibility in the same vector and omp configuration
template <typename x_t, typename y_t, typename inner_t = double>
static inline auto dot(const x_t& x, const y_t& y) {
    assert(x.rows() == y.rows());
    const int size = x.rows();
    using T = std::remove_reference_t<decltype(x[0])>;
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
template <typename x_t, typename inner_t = double>
static inline auto squaredNorm(const x_t& x) {
    const int size = x.rows();
    using T = std::remove_reference_t<decltype(x[0])>;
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

// If ||x||!=0, then returns dot(x, y)/||x||^2; else returns 0. Hold run-to run reproducibility for the same vectors and
// omp configuration
template <typename x_t, typename y_t, typename inner_t = double>
static inline auto normalizedDot(const x_t& x, const y_t& y) {
    assert(x.rows() == y.rows());
    const int size = x.rows();
    using T = std::remove_reference_t<decltype(x[0])>;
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

template <typename T, typename x_t>
static inline void fill(x_t& x, T value) {
    static_assert(std::is_same_v<T, std::remove_reference_t<decltype(x[0])>>);

    const int size = x.rows();
    RECORD_TIMER_PARAMS(size * sizeof(T), timer::MeasureUnit::byte);
#pragma omp parallel for if (useOmp(size))
    for (int i = 0; i < size; ++i) {
        x[i] = value;
    }
}

// a *= coeff
template <typename T>
static inline void scale(Eigen::VectorX<T>& a, T coeff) {
    const int size = a.rows();
    RECORD_TIMER_PARAMS(size * sizeof(T), timer::MeasureUnit::byte);
#pragma omp parallel for if (useOmp(size))
    for (int i = 0; i < size; ++i) {
        a[i] *= coeff;
    }
}

// y = alpha * x + beta * y
template <typename T, typename x_t, typename y_t, typename inner_t = double>
static inline void axpby(T alpha, const x_t& x, T beta, y_t& y) {
    assert(x.rows() == y.rows());
    const int size = x.rows();
    RECORD_TIMER_PARAMS(2 * size * sizeof(T), timer::MeasureUnit::byte);

    if (beta == T{1}) {
        const inner_t alpha2 = static_cast<inner_t>(alpha);
#pragma omp parallel for simd if (useOmp(size))
        for (int i = 0; i < size; ++i) {
            const inner_t x2 = static_cast<inner_t>(x[i]);
            const inner_t y2 = static_cast<inner_t>(y[i]);
            y[i] = static_cast<T>(alpha2 * x2 + y2);
        }
    } else {
        const inner_t alpha2 = static_cast<inner_t>(alpha);
        const inner_t beta2 = static_cast<inner_t>(beta);
#pragma omp parallel for simd if (useOmp(size))
        for (int i = 0; i < size; ++i) {
            const inner_t x2 = static_cast<inner_t>(x[i]);
            const inner_t y2 = static_cast<inner_t>(y[i]);
            y[i] = static_cast<T>(alpha2 * x2 + beta2 * y2);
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
#pragma omp parallel for simd if (useOmp(size))
        for (int i = 0; i < size; ++i) {
            // don't use inner T, since computation units in CPU use more bits in internal operations
            z[i] = x[i] + y[i];
        }
    } else {
        const inner_t alpha2 = static_cast<inner_t>(alpha);
        const inner_t beta2 = static_cast<inner_t>(beta);
#pragma omp parallel for simd if (useOmp(size))
        for (int i = 0; i < size; ++i) {
            const inner_t x2 = static_cast<inner_t>(x[i]);
            const inner_t y2 = static_cast<inner_t>(y[i]);
            z[i] = static_cast<T>(alpha2 * x2 + beta2 * y2);
        }
    }
}

// y = x
template <typename x_t, typename y_t>
static inline void copy(const x_t& x, y_t& y) {
    assert(x.rows() == y.rows());
    const int size = x.rows();
    using T1 = std::remove_reference_t<decltype(x[0])>;
    using T2 = std::remove_reference_t<decltype(y[0])>;
    RECORD_TIMER_PARAMS(size * std::max(sizeof(T1), sizeof(T2)), timer::MeasureUnit::byte);

#pragma omp parallel for if (useOmp(size))
    for (int i = 0; i < size; ++i) {
        y[i] = static_cast<T2>(x[i]);
    }
}

}   // namespace blas
