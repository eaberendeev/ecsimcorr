// // Author: Evgeny Berendeev
// // Email: evgeny.berendeev@gmail.com
// // Copyright: (C) 2023, for licensing details see the LICENSE file

#pragma once

#include <omp.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <source_location>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// Spin locks striped over the buckets: threads that append to one bucket take turns.
class BucketLocks {
    static constexpr int64_t locks_count = 1 << 16;
    std::vector<std::atomic<int64_t>> locks_;

   public:
    explicit BucketLocks(bool enabled = true) : locks_(enabled ? locks_count : 0) {
        // C++20 value-initializes each atomic to zero. Serial callers skip lock and unlock.
    }

    void lock(int64_t bucket) {
        int64_t expected = 0;
        while (!locks_[bucket & (locks_count - 1)].compare_exchange_strong(expected, 1)) {
            expected = 0;
#if defined(__x86_64__) || defined(__i386__)
            asm volatile("pause");
#elif defined(__aarch64__) || defined(__arm__)
            asm volatile("yield");
#endif
        }
    }

    void unlock(int64_t bucket) {
        locks_[bucket & (locks_count - 1)].store(0);
    }
};

inline int ngp(const double normalized_coord) {
    return std::lround(normalized_coord);
}

bool create_directory(const std::string& path);
void ensure_directory(const std::string& path);
std::vector<std::string> split_string(const std::string& s, const char delim);

template <typename T>
inline int sign(const T val) {
    return (T(0) < val) - (val < T(0));
}

inline std::string to_string(const int i, const int len) {
    std::stringstream ss;
    ss << std::setw(len) << std::setfill('0') << i;
    std::string s = ss.str();
    return s;
}

inline std::vector<double> string_to_doubles(std::vector<std::string> words) {
    std::vector<double> doubles;
    for (const auto& word : words) {
        doubles.push_back(std::stod(word));
    }
    return doubles;
}

template <typename Func>
std::pair<double, double> find_maximum_universal(Func f, double x_min, double x_max, int intervals) {
    // if (intervals <= 0 || x_min >= x_max) {
    //     throw std::invalid_argument("Invalid input parameters");
    // }

    double step = (x_max - x_min) / intervals;
    double max_value = f(x_min);
    double x_optimal = x_min;

    for (int i = 1; i <= intervals; ++i) {
        double x = x_min + i * step;
        double current_value = f(x);
        if (current_value > max_value) {
            max_value = current_value;
            x_optimal = x;
        }
    }

    return {max_value, x_optimal};
}

inline int hash(const std::string& key, int tableSize) {
    int hashVal = 0;

    for (size_t i = 0; i < key.length(); i++) {
        hashVal = 37 * hashVal + key[i];
    }

    hashVal %= tableSize;

    if (hashVal < 0) {
        hashVal += tableSize;
    }

    return hashVal;
}

struct pair_hash {
    size_t operator()(const std::pair<int, int>& p) const {
        return static_cast<size_t>(p.first) << 32 | p.second;
    }
};

void raiseNumThreadException(int64_t obtainedNthr, int64_t desiredNthr, const std::source_location& location);

inline void checkNumThreads(int64_t desiredNthr,
                            const std::source_location& location = std::source_location::current()) {
    const int64_t obtainedNthr = omp_get_num_threads();
    if (obtainedNthr != desiredNthr) {
        raiseNumThreadException(obtainedNthr, desiredNthr, location);
    }
}

// returns start, end of block
inline std::pair<int64_t, int64_t> arrayDivision(int64_t arraySize, int64_t blockIx, int64_t blockCount) {
    const int64_t start = arraySize * blockIx / blockCount;
    const int64_t end = arraySize * (blockIx + 1) / blockCount;

    return {start, end};
}
