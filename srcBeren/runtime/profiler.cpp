#ifdef USE_TIMERS

#include "runtime/profiler.h"

#include <algorithm>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <unordered_map>
#include <vector>

#include "runtime/env_options.h"
#include "runtime/mpi_comm.h"

namespace timer {
TreeTimer globalTimer("all");

std::chrono::high_resolution_clock::time_point globalStart = std::chrono::high_resolution_clock::now();
double globalStartWtime = 0.0;
Event events[maxEvents];
AlignedInt currEvents[maxThreads]{0};

template <typename T>
inline void putField(std::ostream& fout, const char* name, const T& val) {
    fout << '"' << name << "\": " << std::setprecision(17) << val;
}

template <typename T>
inline void putFieldString(std::ostream& fout, const char* name, const T& val) {
    fout << '"' << name << "\": \"" << val << '"';
}

void writeFullProfile(const std::string& filename) {
    writeFullProfile(filename.c_str());
}

struct JsonAuxPrinter {
    explicit JsonAuxPrinter(const std::filesystem::path& path) : fout(path) {
        fout << "[\n";
        isBlockEmpty.push_back(true);
    }

    ~JsonAuxPrinter() {
        assert(isBlockEmpty.size() == 1);
        fout << "]";
    }

    inline void startBlock() {
        if (isBlockEmpty.back() == false) {
            fout << ",\n";
        }
        isBlockEmpty.back() = false;
        fout << "{\n";
        isBlockEmpty.push_back(true);
    }

    inline void startBlockNamed(const char* name) {
        if (isBlockEmpty.back() == false) {
            fout << ",\n";
        }
        isBlockEmpty.back() = false;
        fout << '"' << name << "\": " << "{\n";
        isBlockEmpty.push_back(true);
    }

    inline void finishBlock() {
        fout << "\n}";
        isBlockEmpty.pop_back();
    }

    template <typename T>
    inline void putField(const char* name, const T& val) {
        if (!isBlockEmpty.back()) {
            fout << ",\n";
        }
        fout << '"' << name << "\": " << std::setprecision(17) << val;
        isBlockEmpty.back() = false;
    }

    inline void putTimeNanoSeconds(const char* name, int64_t val) {
        if (!isBlockEmpty.back()) {
            fout << ",\n";
        }
        const char oldFill = fout.fill();

        fout << '"' << name << "\": ";
        if (val < 0) {
            fout << '-';
        }
        val = std::abs(val);
        fout << val / 1000 << "." << std::setw(3) << std::setfill('0') << val % 1000 << std::setfill(oldFill);
        isBlockEmpty.back() = false;
    }

    template <typename T>
    inline void putFieldQuoted(const char* name, const T& val) {
        if (!isBlockEmpty.back()) {
            fout << ",\n";
        }
        fout << '"' << name << "\": \"" << val << '"';
        isBlockEmpty.back() = false;
    }

    std::ofstream fout;
    std::vector<bool> isBlockEmpty;
};

void resetGlobalStart() {
    Mpi::barrier();
    globalStartWtime = Mpi::wtime();
    globalStart = std::chrono::high_resolution_clock::now();
}

namespace {
struct RankTimeOrigin {
    std::chrono::high_resolution_clock::time_point chrono_start;
    double wtime_start = 0.0;
};

constexpr int64_t kProfileEventChunk = 262144;

void write_thread_events(JsonAuxPrinter& jsonPrinter, const std::filesystem::path& tmpOutFile, int proc, int64_t thrNum,
                         const Event* eventPtr, int64_t eventsCount,
                         std::chrono::high_resolution_clock::time_point rankStart, int64_t timeOffsetNs,
                         bool& write_ok) {
    std::vector<double> prevBandwidths({0.0});
    std::vector<double> prevEndTimes({std::numeric_limits<double>::max()});
    const std::string nameBandwidthOmp = "bandwidth for thr" + std::to_string(thrNum);
    const std::string nameBandwidthMaster = "bandwidth for master thr";

    for (int64_t j = 0; j < eventsCount; ++j) {
        if (!write_ok) {
            return;
        }
        const Event& event = eventPtr[j];

        // handle case, when some timers still unfinished before this function
        if (event.name == nullptr) {
            continue;
        }

        using DurationNanoSec = std::chrono::duration<double, std::ratio<1L, 1'000'000'000L>>;
        const int64_t start = static_cast<int64_t>(DurationNanoSec(event.start - rankStart).count()) + timeOffsetNs;
        const int64_t duration = static_cast<int64_t>(DurationNanoSec(event.end - event.start).count());
        const int64_t end = start + duration;

        if (duration < envOptions::timerThresholdNs()) {
            continue;
        }

        const double gb = event.unit == MeasureUnit::byte ? event.m / 1024.0 / 1024.0 / 1024.0 : 0.0;
        const double bandwidth = duration > 0 ? gb / (1e-9 * duration) : 0.0;

        jsonPrinter.startBlock();
        jsonPrinter.putFieldQuoted("name", event.name);
        jsonPrinter.putFieldQuoted("ph", 'X');
        jsonPrinter.putTimeNanoSeconds("ts", start);
        jsonPrinter.putTimeNanoSeconds("dur", duration);
        jsonPrinter.putField("tid", thrNum);
        jsonPrinter.putField("pid", proc);
        jsonPrinter.startBlockNamed("args");
        if (event.unit == MeasureUnit::byte) {
            jsonPrinter.putField("size Gb", gb);
            if (event.m != -1) {
                jsonPrinter.putField("bandwidth Gb/s ", bandwidth);
            }
        } else if (event.unit == MeasureUnit::byte_no_bandwidth) {
            jsonPrinter.putField("size Gb (no bandwidth)", gb);
        } else {
            if (event.m != -1) {
                jsonPrinter.putField("m", event.m);
                jsonPrinter.putField("perf", duration > 0 ? static_cast<double>(event.m) / duration : 0.0);
            }
        }
        jsonPrinter.finishBlock();
        jsonPrinter.finishBlock();

        if (thrNum == 0 && event.isOmp) {
            continue;
        }

        assert(thrNum == 0 || event.isOmp);
        const std::string& nameBandwidth = event.isOmp ? nameBandwidthOmp : nameBandwidthMaster;

        jsonPrinter.startBlock();
        jsonPrinter.putFieldQuoted("name", nameBandwidth);
        jsonPrinter.putFieldQuoted("ph", 'C');
        jsonPrinter.putTimeNanoSeconds("ts", start);
        jsonPrinter.putField("tid", thrNum);
        jsonPrinter.putField("pid", proc);
        jsonPrinter.startBlockNamed("args");
        jsonPrinter.putField("value", bandwidth);
        jsonPrinter.finishBlock();
        jsonPrinter.finishBlock();

        while (end > prevEndTimes.back()) {
            prevBandwidths.pop_back();
            prevEndTimes.pop_back();
        }

        jsonPrinter.startBlock();
        jsonPrinter.putFieldQuoted("name", nameBandwidth);
        jsonPrinter.putFieldQuoted("ph", 'C');
        jsonPrinter.putTimeNanoSeconds("ts", end);
        jsonPrinter.putField("tid", thrNum);
        jsonPrinter.putField("pid", proc);
        jsonPrinter.startBlockNamed("args");
        jsonPrinter.putField("value", prevBandwidths.back());
        jsonPrinter.finishBlock();
        jsonPrinter.finishBlock();

        prevBandwidths.push_back(bandwidth);
        prevEndTimes.push_back(end);

        if (!jsonPrinter.fout) {
            std::cerr << "Unable to write profile data to temporary file " << tmpOutFile << ", abort writing"
                      << std::endl;
            write_ok = false;
            return;
        }
    }
}
}   // namespace

void writeFullProfile(const char* filename) {
    const int nprocs = Mpi::num_procs();
    const int myproc = Mpi::proc_rank();

    // Pause profiling during trace transfer so MPI sends/recvs don't append
    // profiler events while draining the event buffers.
    const bool prev_profiling = profiling_enabled;
    profiling_enabled = false;

    if (myproc != 0) {
        const RankTimeOrigin origin{globalStart, globalStartWtime};
        Mpi::send(&origin, 1, 0, Mpi::Tag::ProfileHeader);

        // Build deduplicated string table for all function names on this rank.
        std::vector<char> strings;
        std::unordered_map<const char*, uint32_t> name_offsets;
        int64_t thread_counts[maxThreads]{};
        for (int64_t thrNum = 0; thrNum < maxThreads; ++thrNum) {
            thread_counts[thrNum] = currEvents[thrNum].val;
            const Event* src = events + thrNum * maxEventsPerThread;
            for (int64_t j = 0; j < thread_counts[thrNum]; ++j) {
                if (src[j].name != nullptr && !name_offsets.contains(src[j].name)) {
                    const uint32_t off = static_cast<uint32_t>(strings.size());
                    const size_t len = std::strlen(src[j].name);
                    strings.insert(strings.end(), src[j].name, src[j].name + len + 1);
                    name_offsets.emplace(src[j].name, off);
                }
            }
        }

        Mpi::send(thread_counts, static_cast<int>(maxThreads), 0, Mpi::Tag::ProfileHeader);
        const int64_t strings_size = static_cast<int64_t>(strings.size());
        Mpi::send(&strings_size, 1, 0, Mpi::Tag::ProfileHeader);
        if (strings_size > 0) {
            Mpi::send(strings.data(), static_cast<int>(strings_size), 0, Mpi::Tag::ProfileStrings);
        }

        std::vector<uint32_t> offsets;
        for (int64_t thrNum = 0; thrNum < maxThreads; ++thrNum) {
            const int64_t total = thread_counts[thrNum];
            const Event* src = events + thrNum * maxEventsPerThread;
            for (int64_t pos = 0; pos < total; pos += kProfileEventChunk) {
                const int chunk = static_cast<int>(std::min(kProfileEventChunk, total - pos));
                offsets.resize(static_cast<size_t>(chunk));
                for (int j = 0; j < chunk; ++j) {
                    const char* nm = src[pos + j].name;
                    offsets[j] = nm ? name_offsets.at(nm) : std::numeric_limits<uint32_t>::max();
                }
                Mpi::send(src + pos, chunk, 0, Mpi::Tag::ProfileEvents);
                Mpi::send(offsets.data(), chunk, 0, Mpi::Tag::ProfileNameOffsets);
            }
        }
        profiling_enabled = prev_profiling;
        return;
    }

    const std::filesystem::path outFile = std::filesystem::absolute(filename);
    const std::filesystem::path tmpOutFile =
        std::filesystem::absolute(filename).replace_filename("." + outFile.filename().string());

    bool write_ok = true;
    {
        JsonAuxPrinter jsonPrinter(tmpOutFile);

        for (int64_t thrNum = 0; thrNum < maxThreads; ++thrNum) {
            write_thread_events(jsonPrinter, tmpOutFile, 0, thrNum, events + thrNum * maxEventsPerThread,
                                currEvents[thrNum].val, globalStart, 0, write_ok);
        }

        const bool wtime_global = Mpi::wtime_is_global();
        std::vector<char> strings;
        std::vector<Event> remote_events;
        std::vector<uint32_t> offsets;
        for (int proc = 1; proc < nprocs; ++proc) {
            RankTimeOrigin origin{};
            Mpi::recv(&origin, 1, proc, Mpi::Tag::ProfileHeader);
            const int64_t offset_ns =
                wtime_global ? static_cast<int64_t>((origin.wtime_start - globalStartWtime) * 1e9) : 0;

            int64_t thread_counts[maxThreads]{};
            Mpi::recv(thread_counts, static_cast<int>(maxThreads), proc, Mpi::Tag::ProfileHeader);
            int64_t strings_size = 0;
            Mpi::recv(&strings_size, 1, proc, Mpi::Tag::ProfileHeader);
            strings.resize(static_cast<size_t>(strings_size));
            if (strings_size > 0) {
                Mpi::recv(strings.data(), static_cast<int>(strings_size), proc, Mpi::Tag::ProfileStrings);
            }

            for (int64_t thrNum = 0; thrNum < maxThreads; ++thrNum) {
                const int64_t total = thread_counts[thrNum];
                if (total <= 0) {
                    continue;
                }
                remote_events.resize(static_cast<size_t>(total));
                for (int64_t pos = 0; pos < total; pos += kProfileEventChunk) {
                    const int chunk = static_cast<int>(std::min(kProfileEventChunk, total - pos));
                    offsets.resize(static_cast<size_t>(chunk));
                    Mpi::recv(remote_events.data() + pos, chunk, proc, Mpi::Tag::ProfileEvents);
                    Mpi::recv(offsets.data(), chunk, proc, Mpi::Tag::ProfileNameOffsets);
                    for (int j = 0; j < chunk; ++j) {
                        const uint32_t off = offsets[j];
                        remote_events[static_cast<size_t>(pos + j)].name =
                            (off == std::numeric_limits<uint32_t>::max()) ? nullptr : (strings.data() + off);
                    }
                }
                write_thread_events(jsonPrinter, tmpOutFile, proc, thrNum, remote_events.data(), total,
                                    origin.chrono_start, offset_ns, write_ok);
            }
        }
    }

    if (write_ok) {
        std::filesystem::rename(tmpOutFile, outFile);
    }
    profiling_enabled = prev_profiling;
}

void clearFullProfile() {
    for (int64_t thrNum = 0; thrNum < maxThreads; ++thrNum) {
        const int64_t eventsCount = currEvents[thrNum].val;
        for (int64_t j = 0; j < eventsCount; ++j) {
            events[thrNum * maxEventsPerThread + j] = Event{};
        }
        currEvents[thrNum].val = 0;
    }
}

void printTableFromTreeImpl(bool isHead, std::ostream& os, const std::vector<std::string_view>& names) {
    if (isHead) {
        for (const std::string_view& name : names) {
            const int width = std::max<int>(6, name.length());
            os << std::setw(width) << name << " ";
        }
        os << std::endl;
        return;
    }

    for (const std::string_view& name : names) {
        const double time = globalTimer.fieldTime(name);
        const int width = std::max<int>(6, name.length());
        os << std::setw(width) << std::setprecision(5) << time << " ";
    }
    os << std::endl;
}

void printSliceImpl(std::ostream& os, const std::vector<std::string_view>& names) {
    int maxNameLen = 0;
    for (const std::string_view& name : names) {
        maxNameLen = std::max<int>(maxNameLen, name.length());
    }
    for (const std::string_view& name : names) {
        const double time = globalTimer.fieldTime(name);
        const double calls = globalTimer.fieldCalls(name);
        os << std::setw(maxNameLen) << std::left << name << " " << time << "[s], " << calls << "[calls]" << std::endl;
    }
}

#if defined(MEMORY_TIMERS_LEVEL) && MEMORY_TIMERS_LEVEL > 0

extern "C" void* __real_malloc(size_t size);
extern "C" void __real_free(void* p);
extern "C" void* __real_calloc(size_t n, size_t size);
extern "C" void* __real_realloc(void* p, size_t size);
extern "C" void* __real_reallocarray(void* p, size_t n, size_t size);
// operator new(unsigned long)
extern "C" void* __real__Znwm(size_t size);
// operator new[](unsigned long)
extern "C" void* __real__Znam(size_t size);
// operator delete(void*, unsigned long)
extern "C" void __real__ZdlPvm(void* p, size_t size);

extern "C" void* __wrap_malloc(size_t size) {
    FlatTimer timer(std::source_location::current().function_name(), size, MeasureUnit::byte);
    return __real_malloc(size);
}

extern "C" void __wrap_free(void* p) {
    FlatTimer timer(std::source_location::current().function_name());
    __real_free(p);
}

extern "C" void* __wrap_calloc(size_t n, size_t size) {
    FlatTimer timer(std::source_location::current().function_name(), size * n, MeasureUnit::byte);
    return __real_calloc(n, size);
}

extern "C" void* __wrap_realloc(void* p, size_t size) {
    FlatTimer timer(std::source_location::current().function_name(), size, MeasureUnit::byte);
    return __real_realloc(p, size);
}

extern "C" void* __wrap_reallocarray(void* p, size_t n, size_t size) {
    FlatTimer timer(std::source_location::current().function_name(), size * n, MeasureUnit::byte);
    return __real_reallocarray(p, n, size);
}

// operator new(unsigned long)
extern "C" void* __wrap__Znwm(size_t size) {
    FlatTimer timer(std::source_location::current().function_name(), size, MeasureUnit::byte);
    return __real__Znwm(size);
}

// operator new[](unsigned long)
extern "C" void* __wrap__Znam(size_t size) {
    FlatTimer timer(std::source_location::current().function_name(), size, MeasureUnit::byte);
    return __real__Znam(size);
}

// operator delete(void*, unsigned long)
extern "C" void __wrap__ZdlPvm(void* p, size_t size) {
    FlatTimer timer(std::source_location::current().function_name(), size, MeasureUnit::byte);
    __real__ZdlPvm(p, size);
}

#endif
#if defined(MEMORY_TIMERS_LEVEL) && MEMORY_TIMERS_LEVEL > 1

extern "C" void* __real_memcpy(void* dest, const void* src, size_t count);
extern "C" void* __real_memset(void* dest, int ch, size_t count);

extern "C" void* __wrap_memcpy(void* dest, const void* src, size_t count) {
    FlatTimer timer(std::source_location::current().function_name(), count, MeasureUnit::byte);
    return __real_memcpy(dest, src, count);
}

extern "C" void* __wrap_memset(void* dest, int ch, std::size_t count) {
    FlatTimer timer(std::source_location::current().function_name(), count, MeasureUnit::byte);
    return __real_memset(dest, ch, count);
}
#endif

}   // namespace timer

#endif   // USE_TIMERS
