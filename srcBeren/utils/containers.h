#ifndef CONTAINERS_H_
#define CONTAINERS_H_
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <algorithm>
#include <cassert>
#include <limits>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "blas.h"
#include "core/indexing.h"
#include "core/vector3.h"
#include "include/types.h"
#include "runtime/profiler.h"
#include "utils/mpi.h"
#include "vector2.h"

// #define NDEBUG 0
//  Add or subtract vector b to vector a element-wise
//  Assumes a and b are the same size
//  Enable only for arithmetic types
template <typename T, std::enable_if_t<std::is_arithmetic<T>::value>* = nullptr>
std::vector<T>& operator+=(std::vector<T>& a, const std::vector<T>& b) {
    assert(a.size() == b.size());

    std::transform(a.begin(), a.end(), b.begin(), a.begin(), std::plus<T>());

    return a;
}

template <typename T, std::enable_if_t<std::is_arithmetic<T>::value>* = nullptr>
std::vector<T>& operator-=(std::vector<T>& a, const std::vector<T>& b) {
    assert(a.size() == b.size());

    std::transform(a.begin(), a.end(), b.begin(), a.begin(), std::minus<T>());

    return a;
}

[[noreturn]] inline void fatalDimensionMismatch(const char* context) {
    std::cerr << "Fatal error: array dimension mismatch in " << context << std::endl;
    std::abort();
}

template <typename T>
class Array3D {
   public:
    Array3D() : size_() {
    }

    Array3D(int n1, int n2, int n3) {
        resize(n1, n2, n3);
    }

    explicit Array3D(const Vector3I& nn) {
        resize(nn);
    }

    Array3D(const Array3D&) = default;

    Array3D(Array3D&& other) noexcept : data_(std::move(other.data_)), size_(other.size_) {
        other.size_ = {};
    }

    Array3D& operator=(const Array3D& other) {
        RECORD_TIMER;

        if (this == &other) {
            return *this;
        }
        if (size_ != other.size_) {
            fatalDimensionMismatch("Array3D copy assignment");
        }
        data_ = other.data_;
        return *this;
    }

    Array3D& operator=(Array3D&& other) {
        RECORD_TIMER;
        if (this == &other) {
            return *this;
        }
        if (size_ != other.size_) {
            fatalDimensionMismatch("Array3D move assignment");
        }
        data_ = std::move(other.data_);
        size_ = other.size_;
        other.size_ = {};
        return *this;
    }

    void resize(int n1, int n2, int n3) {
        data_.resize(static_cast<std::size_t>(n1) * n2 * n3);
        size_ = Vector3I(n1, n2, n3);
    }

    void resize(const Vector3I& nn) {
        data_.resize(nn.prod());
        size_ = nn;
    }

    void setZero() {
        std::fill(data_.begin(), data_.end(), T(0));
    }

    T& operator()(int i, int j, int k) {
        assert(checkIndex(i, j, k));
        return data_[static_cast<std::size_t>(i) * size_[1] * size_[2] + static_cast<std::size_t>(j) * size_[2] + k];
    }

    const T& operator()(int i, int j, int k) const {
        assert(checkIndex(i, j, k));
        return data_[static_cast<std::size_t>(i) * size_[1] * size_[2] + static_cast<std::size_t>(j) * size_[2] + k];
    }

    T& operator()(int i) {
        return data_[i];
    }

    const T& operator()(int i) const {
        return data_[i];
    }

    std::vector<T>& data() {
        return data_;
    }

    const std::vector<T>& data() const {
        return data_;
    }

    Vector3I size() const {
        return size_;
    }

    int capacity() const {
        return size_.prod();
    }

   private:
    std::vector<T> data_;
    Vector3I size_;

    bool checkIndex(int i, int j, int k) const {
        assert(i >= 0 && i < size_[0]);
        assert(j >= 0 && j < size_[1]);
        assert(k >= 0 && k < size_[2]);
        return true;
    }
};

template <typename T>
class Array3DMpi {
   public:
    Array3DMpi() : size_() {
    }

    Array3DMpi(int n1, int n2, int n3) {
        resize(n1, n2, n3);
    }

    explicit Array3DMpi(const Vector3I& nn) {
        resize(nn);
    }

    Array3DMpi(const Array3DMpi&) = default;

    Array3DMpi(Array3DMpi&& other) noexcept
        : x0_(other.x0_),
          y0_(other.y0_),
          z0_(other.z0_),
          lx_(other.lx_),
          ly_(other.ly_),
          lz_(other.lz_),
          px_(other.px_),
          py_(other.py_),
          pz_(other.pz_),
          data_(std::move(other.data_)),
          size_(other.size_) {
        other.size_ = {};
    }

    Array3DMpi& operator=(const Array3DMpi& other) = default;

    Array3DMpi& operator=(Array3DMpi&& other) noexcept {
        if (this == &other) {
            return *this;
        }
        x0_ = other.x0_;
        y0_ = other.y0_;
        z0_ = other.z0_;
        lx_ = other.lx_;
        ly_ = other.ly_;
        lz_ = other.lz_;
        px_ = other.px_;
        py_ = other.py_;
        pz_ = other.pz_;
        data_ = std::move(other.data_);
        size_ = other.size_;
        other.size_ = {};
        return *this;
    }

    void resize(int n1, int n2, int n3) {
        size_ = Vector3I(n1, n2, n3);
        const int nprocs = Mpi::num_procs();
        const int rank = Mpi::proc_rank();
        int best_px = 1, best_py = 1, best_pz = 1;
        int best_score = std::numeric_limits<int>::max();
        long long best_sq_score = std::numeric_limits<long long>::max();
        for (int px = 1; px <= nprocs; ++px) {
            if (nprocs % px != 0) {
                continue;
            }
            for (int py = 1; py <= nprocs / px; ++py) {
                if ((nprocs / px) % py != 0) {
                    continue;
                }
                const int pz = nprocs / (px * py);
                const long long dx = (n1 + px - 1) / px;
                const long long dy = (n2 + py - 1) / py;
                const long long dz = (n3 + pz - 1) / pz;
                const int score = static_cast<int>(std::max({dx, dy, dz}));
                const long long sq_score = dx * dx + dy * dy + dz * dz;
                if (score < best_score || (score == best_score && sq_score < best_sq_score)) {
                    best_score = score;
                    best_sq_score = sq_score;
                    best_px = px;
                    best_py = py;
                    best_pz = pz;
                }
            }
        }
        px_ = best_px;
        py_ = best_py;
        pz_ = best_pz;
        const int iz = rank / (px_ * py_);
        const int rem = rank % (px_ * py_);
        const int iy = rem / px_;
        const int ix = rem % px_;
        x0_ = n1 * ix / px_;
        const int x1 = n1 * (ix + 1) / px_;
        y0_ = n2 * iy / py_;
        const int y1 = n2 * (iy + 1) / py_;
        z0_ = n3 * iz / pz_;
        const int z1 = n3 * (iz + 1) / pz_;
        lx_ = x1 - x0_;
        ly_ = y1 - y0_;
        lz_ = z1 - z0_;
        data_.resize(static_cast<size_t>(lx_) * ly_ * lz_);
    }

    void resize(const Vector3I& nn) {
        resize(nn.x(), nn.y(), nn.z());
    }

    void setZero() {
        std::fill(data_.begin(), data_.end(), T(0));
    }

    bool contains(int i, int j, int k) const {
        return i >= x0_ && i < x0_ + lx_ && j >= y0_ && j < y0_ + ly_ && k >= z0_ && k < z0_ + lz_;
    }

    bool contains(int global_index) const {
        int i, j, k;
        split_index(global_index, i, j, k);
        return contains(i, j, k);
    }

    int local_index(int i, int j, int k) const {
        assert(contains(i, j, k));
        return ((i - x0_) * ly_ + (j - y0_)) * lz_ + (k - z0_);
    }

    void split_index(int global_index, int& i, int& j, int& k) const {
        const int ny = size_[1];
        const int nz = size_[2];
        i = global_index / (ny * nz);
        const int rem = global_index % (ny * nz);
        j = rem / nz;
        k = rem % nz;
    }

    void global_coords(int local, int& i, int& j, int& k) const {
        assert(local >= 0 && local < local_size());
        const int li = local / (ly_ * lz_);
        const int rem = local % (ly_ * lz_);
        const int lj = rem / lz_;
        const int lk = rem % lz_;
        i = x0_ + li;
        j = y0_ + lj;
        k = z0_ + lk;
    }

    int global_index(int local) const {
        int i, j, k;
        global_coords(local, i, j, k);
        return (i * size_[1] + j) * size_[2] + k;
    }

    T& operator()(int i, int j, int k) {
        return data_[local_index(i, j, k)];
    }

    const T& operator()(int i, int j, int k) const {
        return data_[local_index(i, j, k)];
    }

    T& operator()(int global_index) {
        int i, j, k;
        split_index(global_index, i, j, k);
        return (*this)(i, j, k);
    }

    const T& operator()(int global_index) const {
        int i, j, k;
        split_index(global_index, i, j, k);
        return (*this)(i, j, k);
    }

    std::vector<T>& data() {
        return data_;
    }

    const std::vector<T>& data() const {
        return data_;
    }

    Vector3I size() const {
        return size_;
    }

    int capacity() const {
        return size_.prod();
    }

    int local_size() const {
        return lx_ * ly_ * lz_;
    }

    Vector3I local_begin() const {
        return {x0_, y0_, z0_};
    }

    Vector3I local_extent() const {
        return {lx_, ly_, lz_};
    }

    int owner_rank(int global_index) const {
        int i, j, k;
        split_index(global_index, i, j, k);
        const int ix = block_index(i, px_, size_[0]);
        const int iy = block_index(j, py_, size_[1]);
        const int iz = block_index(k, pz_, size_[2]);
        return ix + px_ * (iy + py_ * iz);
    }

   private:
    static int block_index(int coordinate, int blocks, int total) {
        for (int b = 1; b < blocks; ++b) {
            if (coordinate < total * b / blocks) {
                return b - 1;
            }
        }
        return blocks - 1;
    }

    int x0_ = 0, y0_ = 0, z0_ = 0;
    int lx_ = 0, ly_ = 0, lz_ = 0;
    int px_ = 1, py_ = 1, pz_ = 1;
    std::vector<T> data_;
    Vector3I size_;
};

template <typename T>
class Array2D {
   public:
    Array2D() : size_() {
    }

    Array2D(int n1, int n2) {
        resize(n1, n2);
    }

    explicit Array2D(const int2& nn) {
        resize(nn);
    }

    Array2D(const Array2D&) = default;

    Array2D(Array2D&& other) noexcept : data_(std::move(other.data_)), size_(other.size_) {
        other.size_ = {};
    }

    Array2D& operator=(const Array2D& other) {
        if (this == &other) {
            return *this;
        }
        if (size_ != other.size_) {
            fatalDimensionMismatch("Array2D copy assignment");
        }
        data_ = other.data_;
        return *this;
    }

    Array2D& operator=(Array2D&& other) {
        if (this == &other) {
            return *this;
        }
        if (size_ != other.size_) {
            fatalDimensionMismatch("Array2D move assignment");
        }
        data_ = std::move(other.data_);
        size_ = other.size_;
        other.size_ = {};
        return *this;
    }

    void resize(int n1, int n2) {
        data_.resize(static_cast<std::size_t>(n1) * n2);
        size_ = int2(n1, n2);
    }

    void resize(const int2& nn) {
        data_.resize(nn.total_size());
        size_ = nn;
    }

    void setZero() {
        std::fill(data_.begin(), data_.end(), T(0));
    }

    T& operator()(int i, int j) {
        assert(checkIndex(i, j));
        return data_[static_cast<std::size_t>(i) * size_[1] + j];
    }

    const T& operator()(int i, int j) const {
        assert(checkIndex(i, j));
        return data_[static_cast<std::size_t>(i) * size_[1] + j];
    }

    T& operator()(int i) {
        return data_[i];
    }

    const T& operator()(int i) const {
        return data_[i];
    }

    std::vector<T>& data() {
        return data_;
    }

    const std::vector<T>& data() const {
        return data_;
    }

    int2 size() const {
        return size_;
    }

    int capacity() const {
        return size_.total_size();
    }

   private:
    std::vector<T> data_;
    int2 size_;

    bool checkIndex(int i, int j) const {
        assert(i >= 0 && i < size_[0]);
        assert(j >= 0 && j < size_[1]);
        return true;
    }
};

template <typename T>
class Field3dBase {
   public:
    Field3dBase(const int n) {
        RECORD_TIMER;
        resize(n);
    }

    Field3dBase(int n1, int n2, int n3, int d) {
        RECORD_TIMER;
        resize(n1, n2, n3, d);
    }

    Field3dBase(const Vector3I& nn, int d) {
        RECORD_TIMER;
        resize(nn, d);
    }

    Field3dBase(const Field3dBase& other) : data_(other.data_.rows()), size_(other.size_), nd_(other.nd_) {
        RECORD_TIMER;
        blas::copy(other.data_, data_);
    }

    template <typename other_t>
    Field3dBase(const Field3dBase<other_t>& other) : data_(other.data().rows()), size_(other.sizes()), nd_(other.nd()) {
        RECORD_TIMER;
        blas::copy(other.data(), data_);
    }

    Field3dBase(Field3dBase&& other) noexcept : data_(std::move(other.data_)), size_(other.size_), nd_(other.nd_) {
        RECORD_TIMER;
        other.size_ = Vector3I(0, 0, 0);
        other.nd_ = 0;
    }

    Field3dBase() : size_(0, 0, 0), nd_(0) {
        RECORD_TIMER;
    }

    static Field3dBase Zero(const Vector3I& size, int nd) {
        RECORD_TIMER;
        Field3dBase result(size, nd);
        result.setZero();
        return result;
    }

    static Field3dBase Zero(int n) {
        RECORD_TIMER;
        Field3dBase result(n);
        result.setZero();
        return result;
    }

    void resize(int n1, int n2, int n3, int d) {
        data_.resize(n1 * n2 * n3 * d);
        size_ = Vector3I(n1, n2, n3);
        nd_ = d;
    }

    void resize(const Vector3I& nn, int d) {
        data_.resize(nn.prod() * d);
        size_ = nn;
        nd_ = d;
    }

    void resize(int n) {
        data_.resize(n);
        size_ = Vector3I(n, 1, 1);
        nd_ = 1;
    }

    void setZero() {
        RECORD_TIMER_PARAMS(data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        blas::fill(data_, T{0});
    }

    bool checkIndex(int i, int j, int k, int d) const {
        return i >= 0 && i < size_[0] && j >= 0 && j < size_[1] && k >= 0 && k < size_[2] && d >= 0 && d < nd_;
    }

    Field3dBase& operator=(const Field3dBase& other) {
        RECORD_TIMER;
        if (this == &other) {
            return *this;
        }
        if (size_ != other.size_ || nd_ != other.nd_) {
            fatalDimensionMismatch("copy assignment");
        }
        blas::copy(other.data_, data_);
        return *this;
    }

    Field3dBase& operator=(Field3dBase&& other) noexcept {
        RECORD_TIMER;
        if (this != &other) {
            data_ = std::move(other.data_);
            size_ = other.size_;
            nd_ = other.nd_;
            other.size_ = Vector3I(0, 0, 0);
            other.nd_ = 0;
        }
        return *this;
    }

    T& operator()(int i, int j, int k, int d) {
        assert(checkIndex(i, j, k, d));
        return data_[d + nd_ * (i * size_[1] * size_[2] + j * size_[2] + k)];
    }

    const T& operator()(int i, int j, int k, int d) const {
        assert(checkIndex(i, j, k, d));
        return data_[d + nd_ * (i * size_[1] * size_[2] + j * size_[2] + k)];
    }

    T& operator()(int i, int j, int k, Axis component) {
        assert(component >= Axis::X && component <= Axis::Z);
        return (*this)(i, j, k, static_cast<int>(component));
    }

    const T& operator()(int i, int j, int k, Axis component) const {
        assert(component >= Axis::X && component <= Axis::Z);
        return (*this)(i, j, k, static_cast<int>(component));
    }

    T& operator()(int i) {
        return data_[i];
    }

    const T& operator()(int i) const {
        return data_[i];
    }

    T& operator[](int i) {
        return data_[i];
    }

    const T& operator[](int i) const {
        return data_[i];
    }

    int nd() const {
        return nd_;
    }

    Vector3I sizes() const {
        return size_;
    }

    int capacity() const {
        return nd_ * size_.prod();
    }

    int rows() const {
        return nd_ * size_.prod();
    }

    size_t size() const {
        return static_cast<size_t>(nd_) * size_.prod();
    }

    Eigen::VectorX<T>& data() {
        return data_;
    }

    const Eigen::VectorX<T>& data() const {
        return data_;
    }

    Field3dBase& operator*=(const double alpha) {
        RECORD_TIMER_PARAMS(data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        blas::scale(data_, alpha);
        return *this;
    }

    Field3dBase& operator+=(const Field3dBase& other) {
        RECORD_TIMER_PARAMS(data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        if (capacity() != other.capacity()) {
            fatalDimensionMismatch("operator+=");
        }
        blas::axpby(T{1}, other.data_, T{1}, data_);
        return *this;
    }

    Field3dBase& operator-=(const Field3dBase& other) {
        RECORD_TIMER_PARAMS(data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        if (capacity() != other.capacity()) {
            fatalDimensionMismatch("operator-=");
        }
        blas::axpby(T{-1}, other.data_, T{1}, data_);
        return *this;
    }

    double dot(const Field3dBase& other) const {
        RECORD_TIMER_PARAMS(2 * data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        if (capacity() != other.capacity()) {
            fatalDimensionMismatch("dot");
        }
        return blas::dot(data_, other.data_);
    }

    double normalizedDot(const Field3dBase& other) const {
        RECORD_TIMER_PARAMS(2 * data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        if (capacity() != other.capacity()) {
            fatalDimensionMismatch("dot");
        }
        return blas::normalizedDot(data_, other.data_);
    }

    double squaredNorm() const {
        RECORD_TIMER_PARAMS(data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        return blas::squaredNorm(data_);
    }

    double norm() const {
        RECORD_TIMER_PARAMS(data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        return std::sqrt(squaredNorm());
    }

    friend Field3dBase operator*(const Field3dBase& field, const double alpha) {
        RECORD_TIMER_PARAMS(field.data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        Field3dBase result(field);
        result *= alpha;
        return result;
    }

    friend Field3dBase operator*(Field3dBase&& field, const double alpha) {
        RECORD_TIMER_PARAMS(field.data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        field *= alpha;
        return field;
    }

    friend Field3dBase operator*(const double alpha, const Field3dBase& field) {
        RECORD_TIMER_PARAMS(field.data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        return field * alpha;
    }

    friend Field3dBase operator*(const double alpha, Field3dBase&& field) {
        RECORD_TIMER_PARAMS(field.data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        return std::move(field) * alpha;
    }

    friend Field3dBase operator*(const Operator& A, const Field3dBase& field) {
        RECORD_TIMER;
        int rows = A.rows();
        // A rectangular operator, like a restriction, gives a flat result.
        Field3dBase res = rows == field.capacity() ? Field3dBase(field.sizes(), field.nd()) : Field3dBase(rows);
#pragma omp parallel for schedule(dynamic, 16 * 1024)
        for (int row = 0; row < rows; ++row) {
            double res_row = 0.0;
            for (Operator::InnerIterator it(A, row); it; ++it) {
                res_row += it.value() * field(it.col());
            }
            res(row) = res_row;
        }
        return res;
    }

    template <typename Operator_t>
        requires requires(const Operator_t& matrix, const Field3dBase& field, Field3dBase& res) {
            spmv(matrix, field, res);
        }
    friend Field3dBase operator*(const Operator_t& A, const Field3dBase& field) {
        RECORD_TIMER;
        Field3dBase res(field.sizes(), field.nd());
        spmv(A, field, res);
        return res;
    }

    friend Field3dBase operator+(const Field3dBase& a, const Field3dBase& b) {
        RECORD_TIMER;
        Field3dBase result(a);
        result += b;
        return result;
    }

    friend Field3dBase operator+(Field3dBase&& a, const Field3dBase& b) {
        RECORD_TIMER;
        a += b;
        return a;
    }

    friend Field3dBase operator+(const Field3dBase& a, Field3dBase&& b) {
        RECORD_TIMER;
        b += a;
        return b;
    }

    friend Field3dBase operator+(Field3dBase&& a, Field3dBase&& b) {
        RECORD_TIMER;
        a += b;
        return a;
    }

    friend Field3dBase operator-(const Field3dBase& a, const Field3dBase& b) {
        RECORD_TIMER;
        Field3dBase result(a);
        result -= b;
        return result;
    }

    friend Field3dBase operator-(Field3dBase&& a, const Field3dBase& b) {
        RECORD_TIMER;
        a -= b;
        return a;
    }

    friend Field3dBase operator-(const Field3dBase& a, Field3dBase&& b) {
        RECORD_TIMER;
        blas::axpby(1.0, a.data_, -1.0, b.data_);
        return b;
    }

    friend Field3dBase operator-(Field3dBase&& a, Field3dBase&& b) {
        RECORD_TIMER;
        a -= b;
        return a;
    }

    using iterator = Eigen::VectorX<T>::iterator;
    using const_iterator = Eigen::VectorX<T>::const_iterator;

    iterator begin() {
        return data_.begin();
    }

    iterator end() {
        return data_.end();
    }

    const_iterator begin() const {
        return data_.begin();
    }

    const_iterator end() const {
        return data_.end();
    }

    const_iterator cbegin() const {
        return data_.cbegin();
    }

    const_iterator cend() const {
        return data_.cend();
    }

   private:
    Eigen::VectorX<T> data_;
    Vector3I size_;
    int nd_;
};

namespace blas {
template <typename T>
double squaredNorm(const Field3dBase<T>& a) {
    return a.squaredNorm();
}

template <typename T>
void fill(Field3dBase<T>& a, const T val) {
    blas::fill(a.data(), val);
}

template <typename T>
double dot(const Field3dBase<T>& a, const Field3dBase<T>& b) {
    return a.dot(b);
}

template <typename T>
double normalizedDot(const Field3dBase<T>& a, const Field3dBase<T>& b) {
    return a.normalizedDot(b);
}

// y = x
template <typename T1, typename T2>
void copy(const Field3dBase<T1>& x, Field3dBase<T2>& y) {
    blas::copy(x.data(), y.data());
}

// y = alpha * x + beta * y
// template <typename T, typename inner_t = double>
// void axpby(T alpha, const Field3dBase<T>& x, T beta, Field3dBase<T>& y) {
//     axpby<T, inner_t>(alpha, x.data(), beta, y.data());
// }

}   // namespace blas

using Field3d = Field3dBase<double>;
using Field3dFp32 = Field3dBase<float>;

static inline double dot_product_sum(const Field3d& f, const Field3d& g, const IndexRange& range) {
    RECORD_TIMER_PARAMS(range.size() * sizeof(double));

    double res = 0.0;

    if (blas::useOmp(range.size())) {
        const int nthr = omp_get_max_threads();
        double partialRes[nthr];
        int usedThreads = std::numeric_limits<int>::max();
#pragma omp parallel num_threads(nthr)
        {
#pragma omp master
            usedThreads = omp_get_num_threads();
            double threadLocalRes = 0.0;

#pragma omp for collapse(3)
            for (auto i = range.start.x(); i < range.end.x(); ++i) {
                for (auto j = range.start.y(); j < range.end.y(); ++j) {
                    for (auto k = range.start.z(); k < range.end.z(); ++k) {
                        Vector3R v1 = Vector3R(f(i, j, k, 0), f(i, j, k, 1), f(i, j, k, 2));
                        Vector3R v2 = Vector3R(g(i, j, k, 0), g(i, j, k, 1), g(i, j, k, 2));
                        threadLocalRes += v1.dot(v2);
                    }
                }
            }

            partialRes[omp_get_thread_num()] = threadLocalRes;
        }

        for (int i = 0; i < usedThreads; ++i) {
            res += partialRes[i];
        }
    } else {
        for (auto i = range.start.x(); i < range.end.x(); ++i) {
            for (auto j = range.start.y(); j < range.end.y(); ++j) {
                for (auto k = range.start.z(); k < range.end.z(); ++k) {
                    Vector3R v1 = Vector3R(f(i, j, k, 0), f(i, j, k, 1), f(i, j, k, 2));
                    Vector3R v2 = Vector3R(g(i, j, k, 0), g(i, j, k, 1), g(i, j, k, 2));
                    res += v1.dot(v2);
                }
            }
        }
    }

    return res;
}

inline void allreduce_fields(Field3d& fields) {
    RECORD_TIMER;
    if (fields.size() == 0 || Mpi::num_procs() == 1) {
        return;
    }
    MPI_Allreduce(MPI_IN_PLACE, fields.data().data(), static_cast<int>(fields.size()), MPI_DOUBLE, MPI_SUM,
                  MPI_COMM_WORLD);
}

#endif
