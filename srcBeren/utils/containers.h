#ifndef CONTAINERS_H_
#define CONTAINERS_H_
#include <assert.h>
#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

#include <algorithm>
#include <cassert>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "blas.h"
#include "core/indexing.h"
#include "core/vector3.h"
#include "include/types.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"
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

    Vector3I sizes() const {
        return size_;
    }

    int64_t size() const {
        return static_cast<int64_t>(size_.prod());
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
class CellArray {
   public:
    CellArray() = default;

    CellArray(int n1, int n2, int n3) {
        resize(n1, n2, n3);
    }

    explicit CellArray(const Vector3I& nn) {
        resize(nn);
    }

    CellArray(const CellArray&) = default;

    CellArray(CellArray&& other) noexcept : decomp_(other.decomp_), data_(std::move(other.data_)) {
        other.decomp_ = Mpi::DomainDecomp{};
    }

    CellArray& operator=(const CellArray&) = default;

    CellArray& operator=(CellArray&& other) noexcept {
        if (this == &other) {
            return *this;
        }
        decomp_ = other.decomp_;
        data_ = std::move(other.data_);
        other.decomp_ = Mpi::DomainDecomp{};
        return *this;
    }

    void resize(int n1, int n2, int n3) {
        decomp_.init(Vector3I(n1, n2, n3));
        data_.resize(static_cast<size_t>(decomp_.local_extent().prod()));
    }

    void resize(const Vector3I& nn) {
        resize(nn.x(), nn.y(), nn.z());
    }

    void setZero() {
        std::fill(data_.begin(), data_.end(), T(0));
    }

    bool contains(int i, int j, int k) const {
        return decomp_.contains(i, j, k);
    }

    bool contains(int global_index) const {
        int i = 0;
        int j = 0;
        int k = 0;
        split_index(global_index, i, j, k);
        return contains(i, j, k);
    }

    int local_index(int i, int j, int k) const {
        assert(contains(i, j, k));
        const Vector3I begin = decomp_.local_begin;
        const Vector3I ext = decomp_.local_extent();
        return ((i - begin.x()) * ext.y() + (j - begin.y())) * ext.z() + (k - begin.z());
    }

    void split_index(int global_index, int& i, int& j, int& k) const {
        const int ny = decomp_.global_size.y();
        const int nz = decomp_.global_size.z();
        i = global_index / (ny * nz);
        const int rem = global_index % (ny * nz);
        j = rem / nz;
        k = rem % nz;
    }

    void global_coords(int local, int& i, int& j, int& k) const {
        assert(local >= 0 && local < local_size());
        const Vector3I begin = decomp_.local_begin;
        const Vector3I ext = decomp_.local_extent();
        const int li = local / (ext.y() * ext.z());
        const int rem = local % (ext.y() * ext.z());
        const int lj = rem / ext.z();
        const int lk = rem % ext.z();
        i = begin.x() + li;
        j = begin.y() + lj;
        k = begin.z() + lk;
    }

    int global_index(int local) const {
        int i = 0;
        int j = 0;
        int k = 0;
        global_coords(local, i, j, k);
        return (i * decomp_.global_size.y() + j) * decomp_.global_size.z() + k;
    }

    T& operator()(int i, int j, int k) {
        return data_[local_index(i, j, k)];
    }

    const T& operator()(int i, int j, int k) const {
        return data_[local_index(i, j, k)];
    }

    T& operator()(int global_index) {
        int i = 0;
        int j = 0;
        int k = 0;
        split_index(global_index, i, j, k);
        return (*this)(i, j, k);
    }

    const T& operator()(int global_index) const {
        int i = 0;
        int j = 0;
        int k = 0;
        split_index(global_index, i, j, k);
        return (*this)(i, j, k);
    }

    std::vector<T>& data() {
        return data_;
    }

    const std::vector<T>& data() const {
        return data_;
    }

    Vector3I sizes() const {
        return decomp_.global_size;
    }

    int64_t size() const {
        return static_cast<int64_t>(decomp_.global_size.prod());
    }

    int64_t local_size() const {
        return static_cast<int64_t>(decomp_.local_extent().prod());
    }

    Vector3I local_begin() const {
        return decomp_.local_begin;
    }

    Vector3I local_extent() const {
        return decomp_.local_extent();
    }

    int owner_rank(int global_index) const {
        int i = 0;
        int j = 0;
        int k = 0;
        split_index(global_index, i, j, k);
        return decomp_.owner_rank(i, j, k);
    }

   private:
    Mpi::DomainDecomp decomp_;
    std::vector<T> data_;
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

    int2 sizes() const {
        return size_;
    }

    int64_t size() const {
        return static_cast<int64_t>(size_.total_size());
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

    Field3dBase(const Field3dBase& other)
        : data_(other.data_.rows()),
          size_(other.size_),
          origin_(other.origin_),
          alloc_size_(other.alloc_size_),
          nd_(other.nd_) {
        RECORD_TIMER;
        blas::copy(other.data_, data_);
    }

    template <typename other_t>
    Field3dBase(const Field3dBase<other_t>& other)
        : data_(other.data().rows()),
          size_(other.sizes()),
          origin_(other.origin()),
          alloc_size_(other.alloc_size()),
          nd_(other.nd()) {
        RECORD_TIMER;
        blas::copy(other.data(), data_);
    }

    Field3dBase(Field3dBase&& other) noexcept
        : data_(std::move(other.data_)),
          size_(other.size_),
          origin_(other.origin_),
          alloc_size_(other.alloc_size_),
          nd_(other.nd_) {
        RECORD_TIMER;
        other.size_ = Vector3I(0, 0, 0);
        other.origin_ = Vector3I(0, 0, 0);
        other.alloc_size_ = Vector3I(0, 0, 0);
        other.nd_ = 0;
    }

    Field3dBase() : size_(0, 0, 0), origin_(0, 0, 0), alloc_size_(0, 0, 0), nd_(0) {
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

    static Field3dBase LocalZero(const Vector3I& global_size, const Vector3I& box_begin, const Vector3I& box_end,
                                 int nd) {
        RECORD_TIMER;
        Field3dBase result;
        result.resize_local(global_size, box_begin, box_end, nd);
        result.setZero();
        return result;
    }

    void resize(int n1, int n2, int n3, int d) {
        size_ = Vector3I(n1, n2, n3);
        origin_ = Vector3I(0, 0, 0);
        alloc_size_ = size_;
        nd_ = d;
        data_.resize(static_cast<Eigen::Index>(alloc_size_.prod()) * d);
    }

    void resize(const Vector3I& nn, int d) {
        size_ = nn;
        origin_ = Vector3I(0, 0, 0);
        alloc_size_ = nn;
        nd_ = d;
        data_.resize(static_cast<Eigen::Index>(alloc_size_.prod()) * d);
    }

    void resize(int n) {
        size_ = Vector3I(n, 1, 1);
        origin_ = Vector3I(0, 0, 0);
        alloc_size_ = size_;
        nd_ = 1;
        data_.resize(n);
    }

    // Allocate storage only for the padded subdomain [box_begin, box_end) while
    // retaining logical global grid dimensions `global_size` and global (i,j,k) indexing.
    void resize_local(const Vector3I& global_size, const Vector3I& box_begin, const Vector3I& box_end, int d) {
        size_ = global_size;
        origin_ = box_begin;
        alloc_size_ = box_end - box_begin;
        nd_ = d;
        data_.resize(static_cast<Eigen::Index>(alloc_size_.prod()) * d);
    }

    void setZero() {
        RECORD_TIMER_PARAMS(data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        blas::fill(data_, T{0});
    }

    bool local_contains(int i, int j, int k) const noexcept {
        return i >= origin_[0] && i < origin_[0] + alloc_size_[0] && j >= origin_[1] &&
               j < origin_[1] + alloc_size_[1] && k >= origin_[2] && k < origin_[2] + alloc_size_[2];
    }

    bool checkIndex(int i, int j, int k, int d) const noexcept {
        return local_contains(i, j, k) && d >= 0 && d < nd_;
    }

    int local_flat_index(int i, int j, int k, int d) const noexcept {
        assert(checkIndex(i, j, k, d));
        return d + nd_ * (((i - origin_[0]) * alloc_size_[1] + (j - origin_[1])) * alloc_size_[2] + (k - origin_[2]));
    }

    bool same_layout(const Field3dBase& other) const noexcept {
        return size_ == other.size_ && origin_ == other.origin_ && alloc_size_ == other.alloc_size_ && nd_ == other.nd_;
    }

    Field3dBase& operator=(const Field3dBase& other) {
        RECORD_TIMER;
        if (this == &other) {
            return *this;
        }
        if (!same_layout(other)) {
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
            origin_ = other.origin_;
            alloc_size_ = other.alloc_size_;
            nd_ = other.nd_;
            other.size_ = Vector3I(0, 0, 0);
            other.origin_ = Vector3I(0, 0, 0);
            other.alloc_size_ = Vector3I(0, 0, 0);
            other.nd_ = 0;
        }
        return *this;
    }

    T& operator()(int i, int j, int k, int d) {
        return data_[local_flat_index(i, j, k, d)];
    }

    const T& operator()(int i, int j, int k, int d) const {
        return data_[local_flat_index(i, j, k, d)];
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

    Vector3I origin() const noexcept {
        return origin_;
    }

    Vector3I alloc_size() const noexcept {
        return alloc_size_;
    }

    Vector3I alloc_end() const noexcept {
        return origin_ + alloc_size_;
    }

    // Intersection of the allocated box with logical storage [0, size_).
    Vector3I storage_begin() const noexcept {
        return Vector3I(std::max(0, origin_.x()), std::max(0, origin_.y()), std::max(0, origin_.z()));
    }

    Vector3I storage_end() const noexcept {
        return Vector3I(std::min(size_.x(), origin_.x() + alloc_size_.x()),
                        std::min(size_.y(), origin_.y() + alloc_size_.y()),
                        std::min(size_.z(), origin_.z() + alloc_size_.z()));
    }

    bool is_local() const noexcept {
        return origin_ != Vector3I(0, 0, 0) || alloc_size_ != size_;
    }

    int64_t rows() const {
        return static_cast<int64_t>(nd_) * alloc_size_.prod();
    }

    int64_t size() const {
        return static_cast<int64_t>(nd_) * alloc_size_.prod();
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
        if (!same_layout(other)) {
            fatalDimensionMismatch("operator+=");
        }
        blas::axpby(T{1}, other.data_, T{1}, data_);
        return *this;
    }

    Field3dBase& operator-=(const Field3dBase& other) {
        RECORD_TIMER_PARAMS(data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        if (!same_layout(other)) {
            fatalDimensionMismatch("operator-=");
        }
        blas::axpby(T{-1}, other.data_, T{1}, data_);
        return *this;
    }

    double dot(const Field3dBase& other) const {
        RECORD_TIMER_PARAMS(2 * data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        assert(!is_local() && "use dot_product_sum on distributed local fields");
        if (!same_layout(other)) {
            fatalDimensionMismatch("dot");
        }
        return blas::dot(data_, other.data_);
    }

    double normalizedDot(const Field3dBase& other) const {
        RECORD_TIMER_PARAMS(2 * data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        assert(!is_local() && "use dot_product_sum on distributed local fields");
        if (!same_layout(other)) {
            fatalDimensionMismatch("normalizedDot");
        }
        return blas::normalizedDot(data_, other.data_);
    }

    double squaredNorm() const {
        RECORD_TIMER_PARAMS(data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        assert(!is_local() && "use dot_product_sum / field_system.norm() on distributed local fields");
        return blas::squaredNorm(data_);
    }

    double norm() const {
        RECORD_TIMER_PARAMS(data_.rows() * sizeof(T), timer::MeasureUnit::byte);
        assert(!is_local() && "use dot_product_sum / field_system.norm() on distributed local fields");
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
        Field3dBase res = rows == field.size() ? Field3dBase(field.sizes(), field.nd()) : Field3dBase(rows);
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
    Vector3I origin_;
    Vector3I alloc_size_;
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

}   // namespace blas

using Field3d = Field3dBase<double>;
using Field3dFp32 = Field3dBase<float>;

inline IndexRange owned_subbox(const Vector3I& global_size, const IndexRange& range) {
    IndexRange out = range;
    if (Mpi::num_procs() > 1) {
        const Mpi::DomainDecomp decomp(global_size);
        for (int a = 0; a < 3; ++a) {
            out.start[a] = std::max(out.start[a], decomp.local_begin[a]);
            out.end[a] = std::min(out.end[a], decomp.local_end[a]);
        }
    }
    return out;
}

// Local sum reduction over owned Z-lines in `owned_subbox(ref.sizes(), range)`
// (no MPI communication — lets callers batch several scalars into one Allreduce).
template <typename LineSum>
inline double reduce_owned_lines_local(const Field3d& ref, const IndexRange& range, bool use_omp, LineSum&& line_sum) {
    const IndexRange sub = owned_subbox(ref.sizes(), range);
    const Vector3I b = sub.start;
    const Vector3I e = sub.end;
    double res = 0.0;
    if (b.x() < e.x() && b.y() < e.y() && b.z() < e.z()) {
        const int zlen = (e.z() - b.z()) * ref.nd();
#pragma omp parallel for collapse(2) reduction(+ : res) schedule(static) if (use_omp)
        for (int i = b.x(); i < e.x(); ++i) {
            for (int j = b.y(); j < e.y(); ++j) {
                res += line_sum(i, j, b.z(), zlen);
            }
        }
    }
    return res;
}

template <typename LineSum>
inline double reduce_owned_lines(const Field3d& ref, const IndexRange& range, bool use_omp, LineSum&& line_sum) {
    assert(!omp_in_parallel() && "reduce_owned_lines is an MPI collective");
    double res = reduce_owned_lines_local(ref, range, use_omp, std::forward<LineSum>(line_sum));
    Mpi::allreduce(res, Mpi::Op::Sum);
    return res;
}

// Local (per-rank) owned-box inner product inside `range` (no MPI_Allreduce).
static inline double dot_product_sum_local(const Field3d& f, const Field3d& g, const IndexRange& range) {
    const double* __restrict__ fp = f.data().data();
    const double* __restrict__ gp = g.data().data();
    const bool use_omp = blas::useOmp(static_cast<int>(range.size()));
    return reduce_owned_lines_local(f, range, use_omp, [&](int i, int j, int bz, int zlen) {
        const int fb = f.local_flat_index(i, j, bz, 0);
        const int gb = g.local_flat_index(i, j, bz, 0);
        double s = 0.0;
#pragma omp simd reduction(+ : s)
        for (int k = 0; k < zlen; ++k) {
            s += fp[fb + k] * gp[gb + k];
        }
        return s;
    });
}

// Local (per-rank) owned-box sum_{owned ∩ range} |a + b|^2 (no MPI_Allreduce).
static inline double sum_squared_norm_sum_local(const Field3d& a, const Field3d& b_field, const IndexRange& range) {
    const double* __restrict__ ap = a.data().data();
    const double* __restrict__ bp = b_field.data().data();
    return reduce_owned_lines_local(a, range, true, [&](int i, int j, int bz, int zlen) {
        const int a_off = a.local_flat_index(i, j, bz, 0);
        const int b_off = b_field.local_flat_index(i, j, bz, 0);
        double s = 0.0;
#pragma omp simd reduction(+ : s)
        for (int k = 0; k < zlen; ++k) {
            const double v = ap[a_off + k] + bp[b_off + k];
            s += v * v;
        }
        return s;
    });
}

// Collective inner product over owned nodes inside `range` (must be identical
// across ranks and called outside any OpenMP parallel region; `range` should
// exclude periodic ghost copies, e.g. bc_handler.active_range(domain.grid)).
static inline double dot_product_sum(const Field3d& f, const Field3d& g, const IndexRange& range) {
    RECORD_TIMER_PARAMS(range.size() * sizeof(double));
    assert(!omp_in_parallel() && "dot_product_sum is an MPI collective");
    double res = dot_product_sum_local(f, g, range);
    Mpi::allreduce(res, Mpi::Op::Sum);
    return res;
}

// Collective sum_{owned ∩ range} |a + b|^2 without temporary field allocations.
static inline double sum_squared_norm_sum(const Field3d& a, const Field3d& b_field, const IndexRange& range) {
    assert(!omp_in_parallel() && "sum_squared_norm_sum is an MPI collective");
    double res = sum_squared_norm_sum_local(a, b_field, range);
    Mpi::allreduce(res, Mpi::Op::Sum);
    return res;
}

// Collective sum_{owned ∩ range} (0.5*(e0 + e1) [+ e_ext]) · j without temporaries.
static inline double midpoint_dot_product_sum(const Field3d& e0, const Field3d& e1, const Field3d& j_field,
                                              const IndexRange& range, const Field3d* e_ext = nullptr) {
    const double* __restrict__ p0 = e0.data().data();
    const double* __restrict__ p1 = e1.data().data();
    const double* __restrict__ pj = j_field.data().data();
    const double* __restrict__ pex = e_ext ? e_ext->data().data() : nullptr;
    return reduce_owned_lines(e0, range, true, [&](int i, int j, int bz, int zlen) {
        const int o0 = e0.local_flat_index(i, j, bz, 0);
        const int o1 = e1.local_flat_index(i, j, bz, 0);
        const int oj = j_field.local_flat_index(i, j, bz, 0);
        double s = 0.0;
        if (pex) {
            const int oex = e_ext->local_flat_index(i, j, bz, 0);
#pragma omp simd reduction(+ : s)
            for (int k = 0; k < zlen; ++k) {
                s += (0.5 * (p0[o0 + k] + p1[o1 + k]) + pex[oex + k]) * pj[oj + k];
            }
        } else {
#pragma omp simd reduction(+ : s)
            for (int k = 0; k < zlen; ++k) {
                s += 0.5 * (p0[o0 + k] + p1[o1 + k]) * pj[oj + k];
            }
        }
        return s;
    });
}

// Collective check whether any owned node inside `range` has a nonzero component.
static inline bool has_nonzero_field(const Field3d& field, const IndexRange& range) {
    assert(!omp_in_parallel() && "has_nonzero_field is an MPI collective");
    const IndexRange sub = owned_subbox(field.sizes(), range);
    const Vector3I b = sub.start;
    const Vector3I e = sub.end;
    int nonzero = 0;
    if (b.x() < e.x() && b.y() < e.y() && b.z() < e.z()) {
        const int zlen = (e.z() - b.z()) * field.nd();
        const double* __restrict__ fp = field.data().data();
#pragma omp parallel for collapse(2) schedule(static) reduction(| : nonzero)
        for (int i = b.x(); i < e.x(); ++i) {
            for (int j = b.y(); j < e.y(); ++j) {
                const int base = field.local_flat_index(i, j, b.z(), 0);
                int loc = 0;
#pragma omp simd reduction(| : loc)
                for (int k = 0; k < zlen; ++k) {
                    loc |= fp[base + k] != 0.0;
                }
                nonzero |= loc;
            }
        }
    }
    Mpi::allreduce(nonzero, Mpi::Op::Max);
    return nonzero != 0;
}

// dst = alpha * a + beta * b for fields sharing the same local/global storage layout.
inline void linear_combine(double alpha, const Field3d& a, double beta, const Field3d& b, Field3d& dst) {
    assert(a.origin() == b.origin() && a.origin() == dst.origin());
    assert(a.alloc_size() == b.alloc_size() && a.alloc_size() == dst.alloc_size() && a.nd() == b.nd() &&
           a.nd() == dst.nd());
    blas::sum(alpha, a.data(), beta, b.data(), dst.data());
}

// dst = a + b for fields sharing the same local/global storage layout.
inline void sum_fields(const Field3d& a, const Field3d& b, Field3d& dst) {
    linear_combine(1.0, a, 1.0, b, dst);
}

// dst += alpha * src over dst's storage box (supports adding a global field into a local one).
inline void add_scaled_field(Field3d& dst, double alpha, const Field3d& src) {
    assert(dst.sizes() == src.sizes() && dst.nd() == src.nd());
    if (dst.origin() == src.origin() && dst.alloc_size() == src.alloc_size()) {
        blas::axpby(alpha, src.data(), 1.0, dst.data());
        return;
    }
    const Vector3I b = dst.storage_begin();
    const Vector3I e = dst.storage_end();
    const int zlen = (e.z() - b.z()) * dst.nd();
    double* __restrict__ dp = dst.data().data();
    const double* __restrict__ sp = src.data().data();
#pragma omp parallel for collapse(2) schedule(static)
    for (int i = b.x(); i < e.x(); ++i) {
        for (int j = b.y(); j < e.y(); ++j) {
            const int d_off = dst.local_flat_index(i, j, b.z(), 0);
            const int s_off = src.local_flat_index(i, j, b.z(), 0);
#pragma omp simd
            for (int k = 0; k < zlen; ++k) {
                dp[d_off + k] += alpha * sp[s_off + k];
            }
        }
    }
}

inline void allreduce_fields(Field3d& fields) {
    RECORD_TIMER;
    assert(!fields.is_local() && "allreduce_fields requires a global Field3d");
    if (fields.size() == 0) {
        return;
    }
    Mpi::allreduce(fields.data().data(), static_cast<int>(fields.size()), Mpi::Op::Sum);
}

#endif
