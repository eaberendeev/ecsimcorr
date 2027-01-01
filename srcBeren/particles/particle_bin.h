#pragma once

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <utility>

#include "particles/Particle.h"
#include "utils/memory.h"

// Non-owning SoA views of all six planes of one ParticleBin.
struct ParticleSpan {
    double* x;
    double* y;
    double* z;
    double* vx;
    double* vy;
    double* vz;
    int n;
};

struct ConstParticleSpan {
    const double* x;
    const double* y;
    const double* z;
    const double* vx;
    const double* vy;
    const double* vz;
    int n;
};

// One cell's particles in Structure-of-Arrays (SoA) layout:
// Six contiguous planes (x, y, z, vx, vy, vz) in one aligned allocation.
// Empty cells allocate nothing.
class ParticleBin {
   public:
    static constexpr int kLaneAlign = 8;   // 8 doubles == 64 bytes per plane

    // Read-only value iterator: allows `for (const Particle& p : bin)` everywhere.
    class const_iterator {
       public:
        using difference_type = std::ptrdiff_t;
        using value_type = Particle;
        using pointer = void;
        using reference = const Particle;
        using iterator_category = std::input_iterator_tag;

        const_iterator() noexcept = default;

        const_iterator(const ParticleBin* bin, int idx) noexcept : bin_(bin), idx_(idx) {
        }

        const Particle operator*() const noexcept {
            return bin_->get(idx_);
        }

        const_iterator& operator++() noexcept {
            ++idx_;
            return *this;
        }

        const_iterator operator++(int) noexcept {
            const_iterator tmp = *this;
            ++idx_;
            return tmp;
        }

        bool operator==(const const_iterator&) const noexcept = default;

       private:
        const ParticleBin* bin_ = nullptr;
        int idx_ = 0;
    };

    ParticleBin() noexcept = default;
    ~ParticleBin() = default;

    ParticleBin(const ParticleBin& other) {
        if (other.size_ > 0) {
            allocate(round_up_capacity(other.size_));
            size_ = other.size_;
            for (int p = 0; p < 6; ++p) {
                std::copy_n(other.plane(p), size_, plane(p));
            }
        }
    }

    ParticleBin(ParticleBin&& other) noexcept : data_(std::move(other.data_)), size_(other.size_), cap_(other.cap_) {
        other.size_ = 0;
        other.cap_ = 0;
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
            allocate(round_up_capacity(other.size_));
        }
        size_ = other.size_;
        for (int p = 0; p < 6; ++p) {
            std::copy_n(other.plane(p), size_, plane(p));
        }
        return *this;
    }

    ParticleBin& operator=(ParticleBin&& other) noexcept {
        if (this == &other) {
            return *this;
        }
        data_ = std::move(other.data_);
        size_ = other.size_;
        cap_ = other.cap_;
        other.size_ = 0;
        other.cap_ = 0;
        return *this;
    }

    // Read-only value accessor: returns `const Particle` so accidental writes
    // like `bin[i].velocity = v` fail to compile instead of mutating a temporary.
    const Particle operator[](int i) const noexcept {
        return get(i);
    }

    // Raw aligned plane pointers for vectorized kernels.
    double* x() noexcept {
        return data_.get();
    }

    double* y() noexcept {
        return data_.get() + cap_;
    }

    double* z() noexcept {
        return data_.get() + 2 * cap_;
    }

    double* vx() noexcept {
        return data_.get() + 3 * cap_;
    }

    double* vy() noexcept {
        return data_.get() + 4 * cap_;
    }

    double* vz() noexcept {
        return data_.get() + 5 * cap_;
    }

    const double* x() const noexcept {
        return data_.get();
    }

    const double* y() const noexcept {
        return data_.get() + cap_;
    }

    const double* z() const noexcept {
        return data_.get() + 2 * cap_;
    }

    const double* vx() const noexcept {
        return data_.get() + 3 * cap_;
    }

    const double* vy() const noexcept {
        return data_.get() + 4 * cap_;
    }

    const double* vz() const noexcept {
        return data_.get() + 5 * cap_;
    }

    ParticleSpan span() noexcept {
        return {x(), y(), z(), vx(), vy(), vz(), size_};
    }

    ConstParticleSpan span() const noexcept {
        return {x(), y(), z(), vx(), vy(), vz(), size_};
    }

    const double* raw_data() const noexcept {
        return data_.get();
    }

    int64_t size() const noexcept {
        return size_;
    }

    bool empty() const noexcept {
        return size_ == 0;
    }

    void clear() noexcept {
        size_ = 0;
    }

    void reserve(int requested) {
        assert(requested >= 0);
        if (requested <= cap_) {
            return;
        }
        grow_to(round_up_capacity(requested));
    }

    void push_back(double px, double py, double pz, double pvx, double pvy, double pvz) {
        if (size_ == cap_) {
            const int next_cap = cap_ == 0 ? 16 : round_up_capacity(cap_ + std::max(cap_ / 2, 16));
            grow_to(next_cap);
        }
        const int idx = size_++;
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
        assert(index >= 0 && index < size_);
        const int last = --size_;
        x()[index] = x()[last];
        y()[index] = y()[last];
        z()[index] = z()[last];
        vx()[index] = vx()[last];
        vy()[index] = vy()[last];
        vz()[index] = vz()[last];
    }

    void pop_back() noexcept {
        assert(size_ > 0);
        --size_;
    }

    Particle get(int i) const noexcept {
        assert(i >= 0 && i < size_);
        return Particle(x()[i], y()[i], z()[i], vx()[i], vy()[i], vz()[i]);
    }

    void set(int i, const Particle& p) noexcept {
        assert(i >= 0 && i < size_);
        x()[i] = p.coord.x();
        y()[i] = p.coord.y();
        z()[i] = p.coord.z();
        vx()[i] = p.velocity.x();
        vy()[i] = p.velocity.y();
        vz()[i] = p.velocity.z();
    }

    Vector3R coord(int i) const noexcept {
        assert(i >= 0 && i < size_);
        return Vector3R(x()[i], y()[i], z()[i]);
    }

    Vector3R velocity(int i) const noexcept {
        assert(i >= 0 && i < size_);
        return Vector3R(vx()[i], vy()[i], vz()[i]);
    }

    void set_coord(int i, const Vector3R& c) noexcept {
        assert(i >= 0 && i < size_);
        x()[i] = c.x();
        y()[i] = c.y();
        z()[i] = c.z();
    }

    void set_velocity(int i, const Vector3R& v) noexcept {
        assert(i >= 0 && i < size_);
        vx()[i] = v.x();
        vy()[i] = v.y();
        vz()[i] = v.z();
    }

    const Particle front() const noexcept {
        return get(0);
    }

    const Particle back() const noexcept {
        return get(size_ - 1);
    }

    const_iterator begin() const noexcept {
        return const_iterator(this, 0);
    }

    const_iterator end() const noexcept {
        return const_iterator(this, size_);
    }

    const_iterator cbegin() const noexcept {
        return const_iterator(this, 0);
    }

    const_iterator cend() const noexcept {
        return const_iterator(this, size_);
    }

   private:
    // A timer per allocation can fill the entire thread trace during cell reservation.
    using Storage = SmartPtr<double, false>;

    static int round_up_capacity(int n) noexcept {
        assert(n >= 0 && n <= std::numeric_limits<int>::max() / 6 - kLaneAlign);
        return ((n + kLaneAlign - 1) / kLaneAlign) * kLaneAlign;
    }

    double* plane(int p) noexcept {
        return data_.get() + p * cap_;
    }

    const double* plane(int p) const noexcept {
        return data_.get() + p * cap_;
    }

    void allocate(int new_cap) {
        assert(new_cap > 0 && new_cap % kLaneAlign == 0);
        data_ = Storage(6 * static_cast<int64_t>(new_cap));
        cap_ = new_cap;
    }

    void grow_to(int new_cap) {
        assert(new_cap > 0 && new_cap % kLaneAlign == 0);
        Storage next(6 * static_cast<int64_t>(new_cap));
        if (size_ > 0) {
            for (int p = 0; p < 6; ++p) {
                std::copy_n(plane(p), size_, next.get() + p * new_cap);
            }
        }
        data_ = std::move(next);
        cap_ = new_cap;
    }

    Storage data_;
    int size_ = 0;
    int cap_ = 0;
};
