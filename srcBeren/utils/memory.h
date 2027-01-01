#pragma once

#include <cassert>
#include <cstdlib>
#include <memory>
#include <new>
#include <source_location>
#include <vector>

#include "runtime/profiler.h"

struct FreeDeleter {
    void operator()(void* ptr) const noexcept {
        std::free(ptr);
    }
};

template <typename T, bool Profile = true>
struct SmartPtr : public std::unique_ptr<T[], FreeDeleter> {
    using basePtr = std::unique_ptr<T[], FreeDeleter>;

    SmartPtr() = default;

    SmartPtr(SmartPtr&& other) noexcept : basePtr(std::move(other)), size(other.size) {
        other.size = 0;
    }

    explicit SmartPtr(int64_t count) : size(count) {
        if constexpr (Profile) {
            timer::FlatTimer timer(std::source_location::current().function_name());
            allocate();
        } else {
            allocate();
        }
    }

    ~SmartPtr() {
        if constexpr (Profile) {
            if (size > 0) {
                timer::FlatTimer timer(std::source_location::current().function_name(), size * sizeof(T),
                                       timer::MeasureUnit::byte_no_bandwidth);
                basePtr::reset();
            }
        }
    }

    SmartPtr& operator=(SmartPtr&& other) noexcept {
        if (this == &other) {
            return *this;
        }
        basePtr::operator=(std::move(other));
        size = other.size;
        other.size = 0;
        return *this;
    }

    T& operator()(int64_t ix) {
        assert(ix >= 0 && ix < size);
        return get()[ix];
    }

    T& operator[](int64_t ix) {
        assert(ix >= 0 && ix < size);
        return get()[ix];
    }

    const T& operator()(int64_t ix) const {
        assert(ix >= 0 && ix < size);
        return get()[ix];
    }

    const T& operator[](int64_t ix) const {
        assert(ix >= 0 && ix < size);
        return get()[ix];
    }

    static int64_t adjustAllocSize(int64_t minSize) {
        return (minSize + memoryAlign - 1) / memoryAlign * memoryAlign;
    }

    T* get() {
        return basePtr::get();
    }

    const T* get() const {
        return basePtr::get();
    }

    static constexpr int64_t memoryAlign = 128;
    int64_t size = 0;

   private:
    void allocate() {
        if (size > 0) {
            basePtr::reset(static_cast<T*>(std::aligned_alloc(memoryAlign, adjustAllocSize(sizeof(T) * size))));
            if (!get()) {
                throw std::bad_alloc();
            }
        }
    }
};

template <typename T>
struct SimpleArrayBuffer : public std::vector<T> {
    using std::vector<T>::size;
    using std::vector<T>::capacity;
    using std::vector<T>::reserve;

    explicit SimpleArrayBuffer(int64_t size) : std::vector<T>(size) {
    }

    SimpleArrayBuffer() = default;

    T& operator()(const int64_t i) {
        assert(i >= 0 && i < std::ssize(*this));
        return std::vector<T>::operator[](i);
    }

    const T& operator()(const int64_t i) const {
        assert(i >= 0 && i < std::ssize(*this));
        return std::vector<T>::operator[](i);
    }

    T& operator[](const int64_t i) {
        assert(i >= 0 && i < std::ssize(*this));
        return std::vector<T>::operator[](i);
    }

    const T& operator[](const int64_t i) const {
        assert(i >= 0 && i < std::ssize(*this));
        return std::vector<T>::operator[](i);
    }

    // resize buffer to fit new size, does not carry about old storage
    void resizeAndReset(int64_t newSize) {
        RECORD_TIMER_PARAMS(newSize);
        if (newSize <= static_cast<int64_t>(capacity())) {
            timer::commonTimer timerResize("this resize");
            resize(newSize);
            return;
        }
        std::vector<T> other;
        other.reserve(newSize * 2);
        timer::commonTimer timerOtherResize("other resize");
        other.resize(newSize);
        timerOtherResize.finish();
        static_cast<std::vector<T>&>(*this) = std::move(other);
    }

    /// TODO: implement push_back with parallel reallocation
    /// TODO: implement emplace_back with parallel reallocation

   private:
    using std::vector<T>::resize;
};

template <typename T>
class VectorView {
   public:
    VectorView() : data_(nullptr), size_(0) {
    }

    VectorView(T* dataIn, int64_t sizeIn) : data_(dataIn), size_(sizeIn) {
    }

    T& operator()(int64_t ix) const {
        assert(ix >= 0 && ix < size_);
        return data_[ix];
    }

    T& operator[](int64_t ix) const {
        assert(ix >= 0 && ix < size_);
        return data_[ix];
    }

    int64_t rows() const noexcept {
        return size_;
    }

    int64_t size() const noexcept {
        return size_;
    }

    T* data() const noexcept {
        return data_;
    }

    T& back() const {
        return operator()(size_ - 1);
    }

    T& front() const {
        return operator()(0);
    }

   private:
    T* data_;
    int64_t size_;
};
