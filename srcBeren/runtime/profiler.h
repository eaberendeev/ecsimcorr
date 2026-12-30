#pragma once

#include <omp.h>

#include <chrono>
#include <cstdint>
#include <iostream>

#ifdef USE_TIMERS
#include <algorithm>
#include <cassert>
#include <source_location>
#include <string_view>
#include <vector>
#endif

namespace timer {

enum class MeasureUnit : uint8_t {
    not_set,
    dim,
    byte,
    byte_no_bandwidth,
};

struct NoStart {};

// Set only in serial orchestration, before entering particle/OpenMP kernels.
// Standalone kernel tests and benchmarks profile by default.
inline bool profiling_enabled = true;

class ProfilingPause {
   public:
    ProfilingPause() : previous_(profiling_enabled) {
        profiling_enabled = false;
    }

    ~ProfilingPause() {
        profiling_enabled = previous_;
    }

    ProfilingPause(const ProfilingPause&) = delete;
    ProfilingPause& operator=(const ProfilingPause&) = delete;

   private:
    bool previous_;
};

}   // namespace timer

#ifdef USE_TIMERS

namespace timer {

class TreeTimer {
   public:
    TreeTimer(const char* name) : name(name) {
        init();
    }

    void finish() {
        if (!isInitialized) {
            return;
        }

        if (isFinished) {
            return;
        }

        isFinished = true;
        end = now();
        duration = std::chrono::duration<double>(this->end - this->start).count();

        if (prevTimer != nullptr) {
            activeTimer() = prevTimer;
            std::vector<TreeTimer>::iterator begin = prevTimer->lowerTimers.begin();
            std::vector<TreeTimer>::iterator end = prevTimer->lowerTimers.end();
            std::vector<TreeTimer>::iterator pos = std::find(begin, end, *this);
            calls = 1;
            if (pos == end) {
                prevTimer->lowerTimers.push_back(*this);
            } else {
                pos->mergeTimers(*this);
            }
        }
    }

    ~TreeTimer() {
        finish();
    }

    // Equal names from different literals or translation units merge into one node.
    bool operator==(const TreeTimer& other) const {
        return name == other.name || std::string_view(name) == other.name;
    }

    void printTimers(const double absoluteThreshold, const int64_t nestingDepth, std::ostream& os) const {
        if (duration >= absoluteThreshold) {
            for (int64_t i = 0; i < nestingDepth; ++i) {
                os << "|  ";
            }
            const std::string_view cuttedName = cutName();
            os << "> " << cuttedName << ": " << calls << "[calls], " << duration << "[s]";
            if (calls != 1) {
                os << ", " << duration / calls << "[s/call]";
            }
            os << std::endl;
        }

        double accumulator = 0.0;
        for (const auto& it : lowerTimers) {
            // Try to print underlying timers, to find ill results
            it.printTimers(absoluteThreshold, nestingDepth + 1, os);
            accumulator += it.duration;
        }
        const double selfTimer = duration - accumulator;
        if (selfTimer >= absoluteThreshold) {
            if (std::ssize(lowerTimers)) {
                for (int64_t i = 0; i < nestingDepth; ++i) {
                    os << "|  ";
                }
                os << "\\  > " << "self " << ": " << selfTimer << "[s]" << std::endl;
            }
        }
    }

    double fieldTime(const std::string_view reqName) const {
        double sum = 0.0;
        // std::cout<<"cutName : "<<cutName()<<" req name: "<<reqName<<std::endl;
        if (cutName() == reqName) {
            sum += duration;
        }
        for (const TreeTimer& lower : lowerTimers) {
            sum += lower.fieldTime(reqName);
        }

        return sum;
    }

    int fieldCalls(const std::string_view reqName) const {
        int sum = 0.0;
        // std::cout<<"cutName : "<<cutName()<<" req name: "<<reqName<<std::endl;
        if (cutName() == reqName) {
            sum += calls;
        }
        for (const TreeTimer& lower : lowerTimers) {
            sum += lower.fieldCalls(reqName);
        }

        return sum;
    }

    void clear() {
        isFinished = false;
        duration = 0.0;
        calls = 1;
        lowerTimers.clear();
        start = now();
    }

    double dur() const {
        return duration;
    }

    void sort() {
        std::sort(lowerTimers.begin(), lowerTimers.end(),
                  [](const TreeTimer& a, const TreeTimer& b) { return b.duration < a.duration; });

        for (TreeTimer& it : lowerTimers) {
            it.sort();
        }
    }

   private:
    std::string_view cutName() const {
        const std::string_view nameView = name;
        const size_t endPos = nameView.find('(');
        const std::string_view cuttedName = endPos == std::string_view::npos ? nameView : nameView.substr(0, endPos);
        return cuttedName;
    }

    void mergeTimers(const TreeTimer& other) {
        assert(*this == other);
        duration += other.duration;
        calls += other.calls;

        for (const auto& it : other.lowerTimers) {
            std::vector<TreeTimer>::iterator begin = lowerTimers.begin();
            std::vector<TreeTimer>::iterator end = lowerTimers.end();
            std::vector<TreeTimer>::iterator pos = std::find(begin, end, it);
            if (pos == end) {
                lowerTimers.push_back(it);
            } else {
                pos->mergeTimers(it);
            }
        }
    }

    TreeTimer() : name("no-name") {
    }

    void init() {
        if (!profiling_enabled || omp_in_parallel()) {
            return;
        }
        start = now();
        isInitialized = true;
        prevTimer = activeTimer();

        // this code shall be called only in single-thread mode, so ignore this diagnostic
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdangling-pointer"

        activeTimer() = this;

#pragma GCC diagnostic pop

        if (prevTimer == nullptr) {
            return;
        }

        std::vector<TreeTimer>::iterator begin = prevTimer->lowerTimers.begin();
        std::vector<TreeTimer>::iterator end = prevTimer->lowerTimers.end();
        std::vector<TreeTimer>::iterator pos = std::find(begin, end, *this);
        // duration = std::chrono::duration<double>(this->end - this->start).count();

        if (pos == end) {
            TreeTimer tmp = *this;
            tmp.isFinished = true;
            prevTimer->lowerTimers.push_back(tmp);
        }
    }

    static std::chrono::high_resolution_clock::time_point now() {
        return std::chrono::high_resolution_clock::now();
    }

    const char* name;
    bool isFinished{false};
    std::chrono::high_resolution_clock::time_point start;
    std::chrono::high_resolution_clock::time_point end;
    double duration{0.0};
    int64_t calls{0};
    bool isInitialized{false};

    std::vector<TreeTimer> lowerTimers;

    TreeTimer* prevTimer{nullptr};

    static TreeTimer*& activeTimer() {
        static TreeTimer* value{nullptr};
        return value;
    }
};

extern TreeTimer globalTimer;

// Threshold is minumum fraction of global timer to be printed in a tree: 0.01 means print values, which taken >= 1% of
// globalTimer
static inline void printTreeProfile(std::ostream& os = std::cout, double threshold = 0.0) {
    globalTimer.finish();
    globalTimer.sort();
    const double absoluteThreshold = globalTimer.dur() * threshold;
    globalTimer.printTimers(absoluteThreshold, 0, os);
}

void printTableFromTreeImpl(bool isHead, std::ostream& os, const std::vector<std::string_view>& names);
void printSliceImpl(std::ostream& os, const std::vector<std::string_view>& names);

template <typename... Types>
static inline void printTableFromTree(bool isHead, std::ostream& os, Types... names) {
    // if constexpr (sizeof...(Types) != 0)
    printTableFromTreeImpl(isHead, os, {names...});
}

template <typename... Types>
static inline void printSlice(std::ostream& os, Types... names) {
    printSliceImpl(os, {names...});
}

static inline void clearTree() {
    globalTimer.clear();
}

/* ##################################################
 * Timer for full profiling
 * ##################################################
 */

struct Event {
    const char* name;
    std::chrono::high_resolution_clock::time_point start;
    std::chrono::high_resolution_clock::time_point end;
    int64_t m;
    MeasureUnit unit;
    bool isOmp;
};

struct alignas(64) AlignedInt {
    int64_t val;
};

constexpr int64_t maxEvents = 1024 * 1024 * 1024 / sizeof(Event);
constexpr int64_t maxThreads = 128;
constexpr int64_t maxEventsPerThread = maxEvents / maxThreads;

extern Event events[maxEvents];
extern AlignedInt currEvents[maxThreads];

// global zero point for flat timers
extern std::chrono::high_resolution_clock::time_point globalStart;

class FlatTimer {
   public:
    FlatTimer(const char* nameIn, int64_t mIn = -1, MeasureUnit unitIn = MeasureUnit::not_set) {
        start(nameIn, mIn, unitIn);
    }

    // created for handling destructors calling
    FlatTimer(NoStart) {
    }

    ~FlatTimer() {
        finish();
    }

    void start(const char* nameIn, int64_t mIn = -1, MeasureUnit unitIn = MeasureUnit::not_set) {
        if (!profiling_enabled) {
            isActive = false;
            return;
        }
        const int64_t thrnum = omp_get_thread_num();
        if (thrnum >= maxThreads) {
            isActive = false;
            return;
        }
        isActive = true;

        const int64_t currNum = currEvents[thrnum].val;
        if (currNum + 1 >= maxEventsPerThread) {
            name = "record limit per thread";
            eventNumber = maxEventsPerThread * thrnum + maxEventsPerThread - 1;
            static_assert(maxEventsPerThread > 1);
            startTime = events[eventNumber - 1].end;
            currEvents[thrnum].val = maxEventsPerThread;
        } else {
            eventNumber = maxEventsPerThread * thrnum + currNum;
            name = nameIn;
            m = mIn;
            unit = unitIn;

            currEvents[thrnum].val += 1;
            startTime = now();
        }
    }

    void finish() {
        if (!isActive) {
            return;
        }
        events[eventNumber].end = now();
        isActive = false;
        events[eventNumber].name = name;
        events[eventNumber].start = startTime;
        events[eventNumber].m = m;
        events[eventNumber].unit = unit;
        events[eventNumber].isOmp = omp_in_parallel();
    }

    static std::chrono::high_resolution_clock::time_point now() {
        return std::chrono::high_resolution_clock::now();
    }

    const char* name{};
    std::chrono::high_resolution_clock::time_point startTime;
    int64_t m{-1};
    MeasureUnit unit;
    int64_t eventNumber{};
    bool isActive = false;
};

class commonTimer {
   public:
    commonTimer(const char* nameIn, int64_t mIn = -1, MeasureUnit unitIn = MeasureUnit::not_set)
        : flat(nameIn, mIn, unitIn), tree(nameIn) {
    }

    void finish() {
        flat.finish();
        tree.finish();
    }

    FlatTimer flat;
    TreeTimer tree;
};

extern void writeFullProfile(const char* filename);
extern void writeFullProfile(const std::string&);
extern void clearFullProfile();
extern void resetGlobalStart();
}   // namespace timer

#define RECORD_TIMER_PARAMS(...)                                                  \
    timer::TreeTimer _treeTimer(std::source_location::current().function_name()); \
    timer::FlatTimer _flatTimer(std::source_location::current().function_name(), __VA_ARGS__)

#define RECORD_TIMER                                                              \
    timer::TreeTimer _treeTimer(std::source_location::current().function_name()); \
    timer::FlatTimer _flatTimer(std::source_location::current().function_name())

#define RECORD_TIMER_NAMED(NAME)       \
    timer::TreeTimer _treeTimer(NAME); \
    timer::FlatTimer _flatTimer(NAME)

#else   // USE_TIMERS

namespace timer {

class TreeTimer {
   public:
    TreeTimer(const char*) {
    }

    void finish() {
    }

    ~TreeTimer() {
    }
};

class FlatTimer {
   public:
    FlatTimer(const char* nameIn, int64_t mIn = -1, MeasureUnit unitIn = MeasureUnit::not_set) {
        (void) nameIn;
        (void) mIn;
        (void) unitIn;
    }

    // created for handling destructors calling
    FlatTimer(NoStart) {
    }

    ~FlatTimer() {
        finish();
    }

    void start(const char* nameIn, int64_t mIn = -1, MeasureUnit unitIn = MeasureUnit::not_set) {
        (void) nameIn;
        (void) mIn;
        (void) unitIn;
    }

    void finish() {
    }

    // Assignment targets used by memory instrumentation even when timers are
    // compiled out. Keep the same public counter/unit interface as FlatTimer.
    int64_t m{-1};
    MeasureUnit unit{MeasureUnit::not_set};
};

class commonTimer {
   public:
    commonTimer(const char* nameIn, int64_t mIn = -1, MeasureUnit unitIn = MeasureUnit::not_set) {
        (void) nameIn;
        (void) mIn;
        (void) unitIn;
    }

    void finish() {
    }

    // Mirrors the timers-enabled layout so `commonTimer.flat.m = ...` compiles.
    FlatTimer flat{NoStart{}};
};

static inline void writeFullProfile(const char*) {};
static inline void writeFullProfile(const std::string&) {};
static inline void clearFullProfile() {};
static inline void resetGlobalStart() {};

static inline void printTreeProfile(std::ostream& os = std::cout, double threshold = 0.0) {
    (void) os;
    (void) threshold;
};

static inline void clearTree() {
}

static inline void clear() {
}

template <typename... Types>
static inline void printTableFromTree(bool isHead, std::ostream& os, Types... names) {
    (void) isHead;
    (void) os;
    ((void) names, ...);
}

template <typename... Types>
static inline void printSlice(std::ostream& os, Types... names) {
    (void) os;
    ((void) names, ...);
}

#define RECORD_TIMER_PARAMS(...)
#define RECORD_TIMER
#define RECORD_TIMER_NAMED(NAME)

}   // namespace timer

#endif   // USE_TIMERS
