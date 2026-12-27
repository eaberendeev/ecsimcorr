#pragma once

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <new>

#include "particles/Particle.h"

// One cell's particles in Structure-of-Arrays (SoA) layout:
// six contiguous, 64-byte-aligned planes (x, y, z, vx, vy, vz) backed by a
// single aligned allocation. Empty cells allocate nothing (sizeof == 16).
class ParticleBin {
   public:
    static constexpr std::size_t kAlignment = 64;
    static constexpr uint32_t kLaneAlign = 8;   // 8 doubles == 64 bytes per plane

    ParticleBin() noexcept = default;

    ~ParticleBin() {
        release();
    }

    ParticleBin(const ParticleBin& other) {
        if (other.size_ > 0) {
            allocate(round_up_capacity(other.size_));
            size_ = other.size_;
            for (int p = 0; p < 6; ++p) {
                std::memcpy(plane(p), other.plane(p), static_cast<std::size_t>(size_) * sizeof(double));
            }
        }
    }

    ParticleBin& operator=(const ParticleBin& other) {
        if (this == &other) {
            return *this;
        }
        if (other.size_ == 0) {
            size_ = 0;
            return *this;
        }
        if (cap_ < other.size_) {
            release();
            allocate(round_up_capacity(other.size_));
        }
        size_ = other.size_;
        for (int p = 0; p < 6; ++p) {
            std::memcpy(plane(p), other.plane(p), static_cast<std::size_t>(size_) * sizeof(double));
        }
        return *this;
    }

    ParticleBin(ParticleBin&& other) noexcept : data_(other.data_), size_(other.size_), cap_(other.cap_) {
        other.data_ = nullptr;
        other.size_ = 0;
        other.cap_ = 0;
    }

    ParticleBin& operator=(ParticleBin&& other) noexcept {
        if (this == &other) {
            return *this;
        }
        release();
        data_ = other.data_;
        size_ = other.size_;
        cap_ = other.cap_;
        other.data_ = nullptr;
        other.size_ = 0;
        other.cap_ = 0;
        return *this;
    }

    // Raw 64-byte-aligned plane pointers for vectorized kernels.
    double* x() noexcept {
        return data_;
    }

    double* y() noexcept {
        return data_ + cap_;
    }

    double* z() noexcept {
        return data_ + 2 * static_cast<std::size_t>(cap_);
    }

    double* vx() noexcept {
        return data_ + 3 * static_cast<std::size_t>(cap_);
    }

    double* vy() noexcept {
        return data_ + 4 * static_cast<std::size_t>(cap_);
    }

    double* vz() noexcept {
        return data_ + 5 * static_cast<std::size_t>(cap_);
    }

    const double* x() const noexcept {
        return data_;
    }

    const double* y() const noexcept {
        return data_ + cap_;
    }

    const double* z() const noexcept {
        return data_ + 2 * static_cast<std::size_t>(cap_);
    }

    const double* vx() const noexcept {
        return data_ + 3 * static_cast<std::size_t>(cap_);
    }

    const double* vy() const noexcept {
        return data_ + 4 * static_cast<std::size_t>(cap_);
    }

    const double* vz() const noexcept {
        return data_ + 5 * static_cast<std::size_t>(cap_);
    }

    const double* raw_data() const noexcept {
        return data_;
    }

    std::size_t size() const noexcept {
        return size_;
    }

    uint32_t capacity() const noexcept {
        return cap_;
    }

    bool empty() const noexcept {
        return size_ == 0;
    }

    void clear() noexcept {
        size_ = 0;
    }

    void reserve(uint32_t requested) {
        if (requested <= cap_) {
            return;
        }
        grow_to(round_up_capacity(requested));
    }

    void push_back(double px, double py, double pz, double pvx, double pvy, double pvz) {
        if (size_ == cap_) {
            const uint32_t next_cap = cap_ == 0 ? 16 : round_up_capacity(cap_ + std::max<uint32_t>(cap_ / 2, 16));
            grow_to(next_cap);
        }
        const uint32_t idx = size_++;
        x()[idx] = px;
        y()[idx] = py;
        z()[idx] = pz;
        vx()[idx] = pvx;
        vy()[idx] = pvy;
        vz()[idx] = pvz;
    }

    void push_back(const Particle& p) {
        push_back(p.coord.x(), p.coord.y(), p.coord.z(), p.velocity.x(), p.velocity.y(), p.velocity.z());
    }

    void swap_and_pop(int index) noexcept {
        assert(index >= 0 && static_cast<uint32_t>(index) < size_);
        const uint32_t last = --size_;
        const uint32_t i = static_cast<uint32_t>(index);
        if (i != last) {
            x()[i] = x()[last];
            y()[i] = y()[last];
            z()[i] = z()[last];
            vx()[i] = vx()[last];
            vy()[i] = vy()[last];
            vz()[i] = vz()[last];
        }
    }

    void pop_back() noexcept {
        assert(size_ > 0);
        --size_;
    }

    Particle get(int i) const noexcept {
        assert(i >= 0 && static_cast<uint32_t>(i) < size_);
        return Particle(x()[i], y()[i], z()[i], vx()[i], vy()[i], vz()[i]);
    }

    void set(int i, const Particle& p) noexcept {
        assert(i >= 0 && static_cast<uint32_t>(i) < size_);
        x()[i] = p.coord.x();
        y()[i] = p.coord.y();
        z()[i] = p.coord.z();
        vx()[i] = p.velocity.x();
        vy()[i] = p.velocity.y();
        vz()[i] = p.velocity.z();
    }

    Vector3R coord(int i) const noexcept {
        assert(i >= 0 && static_cast<uint32_t>(i) < size_);
        return Vector3R(x()[i], y()[i], z()[i]);
    }

    Vector3R velocity(int i) const noexcept {
        assert(i >= 0 && static_cast<uint32_t>(i) < size_);
        return Vector3R(vx()[i], vy()[i], vz()[i]);
    }

    void set_coord(int i, const Vector3R& c) noexcept {
        assert(i >= 0 && static_cast<uint32_t>(i) < size_);
        x()[i] = c.x();
        y()[i] = c.y();
        z()[i] = c.z();
    }

    void set_velocity(int i, const Vector3R& v) noexcept {
        assert(i >= 0 && static_cast<uint32_t>(i) < size_);
        vx()[i] = v.x();
        vy()[i] = v.y();
        vz()[i] = v.z();
    }

    // Read-only value accessors: return `const Particle` so accidental writes
    // like `bin[i].velocity = v` fail to compile instead of mutating a temporary.
    const Particle operator[](std::size_t i) const noexcept {
        return get(static_cast<int>(i));
    }

    const Particle front() const noexcept {
        return get(0);
    }

    const Particle back() const noexcept {
        return get(static_cast<int>(size_) - 1);
    }

    // Read-only value iterator: allows `for (const Particle& p : bin)` everywhere.
    struct const_iterator {
        using difference_type = std::ptrdiff_t;
        using value_type = Particle;
        using pointer = void;
        using reference = const Particle;
        using iterator_category = std::input_iterator_tag;
        using iterator_concept = std::random_access_iterator_tag;

        const ParticleBin* bin = nullptr;
        uint32_t idx = 0;

        const Particle operator*() const noexcept {
            return bin->get(static_cast<int>(idx));
        }

        const Particle operator[](difference_type n) const noexcept {
            return bin->get(static_cast<int>(idx) + static_cast<int>(n));
        }

        const_iterator& operator++() noexcept {
            ++idx;
            return *this;
        }

        const_iterator operator++(int) noexcept {
            auto tmp = *this;
            ++idx;
            return tmp;
        }

        const_iterator& operator--() noexcept {
            --idx;
            return *this;
        }

        const_iterator operator--(int) noexcept {
            auto tmp = *this;
            --idx;
            return tmp;
        }

        const_iterator& operator+=(difference_type n) noexcept {
            idx = static_cast<uint32_t>(static_cast<difference_type>(idx) + n);
            return *this;
        }

        const_iterator& operator-=(difference_type n) noexcept {
            idx = static_cast<uint32_t>(static_cast<difference_type>(idx) - n);
            return *this;
        }

        const_iterator operator+(difference_type n) const noexcept {
            return {bin, static_cast<uint32_t>(static_cast<difference_type>(idx) + n)};
        }

        const_iterator operator-(difference_type n) const noexcept {
            return {bin, static_cast<uint32_t>(static_cast<difference_type>(idx) - n)};
        }

        difference_type operator-(const const_iterator& o) const noexcept {
            return static_cast<difference_type>(idx) - static_cast<difference_type>(o.idx);
        }

        bool operator==(const const_iterator& o) const noexcept {
            return idx == o.idx;
        }

        bool operator!=(const const_iterator& o) const noexcept {
            return idx != o.idx;
        }

        bool operator<(const const_iterator& o) const noexcept {
            return idx < o.idx;
        }

        bool operator<=(const const_iterator& o) const noexcept {
            return idx <= o.idx;
        }

        bool operator>(const const_iterator& o) const noexcept {
            return idx > o.idx;
        }

        bool operator>=(const const_iterator& o) const noexcept {
            return idx >= o.idx;
        }
    };

    const_iterator begin() const noexcept {
        return {this, 0};
    }

    const_iterator end() const noexcept {
        return {this, size_};
    }

    const_iterator cbegin() const noexcept {
        return {this, 0};
    }

    const_iterator cend() const noexcept {
        return {this, size_};
    }

   private:
    static uint32_t round_up_capacity(uint32_t n) noexcept {
        return ((n + kLaneAlign - 1) / kLaneAlign) * kLaneAlign;
    }

    double* plane(int p) noexcept {
        return data_ + static_cast<std::size_t>(p) * cap_;
    }

    const double* plane(int p) const noexcept {
        return data_ + static_cast<std::size_t>(p) * cap_;
    }

    void allocate(uint32_t new_cap) {
        assert(new_cap % kLaneAlign == 0);
        const std::size_t bytes = 6 * static_cast<std::size_t>(new_cap) * sizeof(double);
        data_ = static_cast<double*>(::operator new(bytes, std::align_val_t{kAlignment}));
        cap_ = new_cap;
    }

    void release() noexcept {
        if (data_ != nullptr) {
            ::operator delete(data_, std::align_val_t{kAlignment});
            data_ = nullptr;
        }
        size_ = 0;
        cap_ = 0;
    }

    void grow_to(uint32_t new_cap) {
        const std::size_t bytes = 6 * static_cast<std::size_t>(new_cap) * sizeof(double);
        double* next = static_cast<double*>(::operator new(bytes, std::align_val_t{kAlignment}));
        if (size_ > 0) {
            const std::size_t copy_bytes = static_cast<std::size_t>(size_) * sizeof(double);
            for (int p = 0; p < 6; ++p) {
                std::memcpy(next + static_cast<std::size_t>(p) * new_cap, data_ + static_cast<std::size_t>(p) * cap_,
                            copy_bytes);
            }
        }
        if (data_ != nullptr) {
            ::operator delete(data_, std::align_val_t{kAlignment});
        }
        data_ = next;
        cap_ = new_cap;
    }

    double* data_ = nullptr;
    uint32_t size_ = 0;
    uint32_t cap_ = 0;
};
