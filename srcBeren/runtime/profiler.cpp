#ifdef USE_TIMERS

#include "runtime/profiler.h"

#ifdef BEREN_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <unordered_map>
#include <vector>

#include "runtime/env_options.h"

namespace timer {
namespace {
int runtime_mpi_num_procs() {
#ifdef BEREN_USE_MPI
    int init = 0;
    MPI_Initialized(&init);
    if (init != 0) {
        int n = 1;
        MPI_Comm_size(MPI_COMM_WORLD, &n);
        return n;
    }
#endif
    return 1;
}

int runtime_mpi_proc_rank() {
#ifdef BEREN_USE_MPI
    int init = 0;
    MPI_Initialized(&init);
    if (init != 0) {
        int r = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &r);
        return r;
    }
#endif
    return 0;
}

// Position-independent wire record: avoids sending raw `const char*` across MPI
// processes (which breaks under PIE/ASLR).
struct SerializedEvent {
    int64_t start_ns;
    int64_t duration_ns;
    int64_t m;
    int32_t thread_id;
    uint32_t name_offset;
    uint8_t unit;
    uint8_t is_omp;
};
}   // namespace

TreeTimer globalTimer("all");

std::chrono::high_resolution_clock::time_point globalStart = std::chrono::high_resolution_clock::now();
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
    JsonAuxPrinter(const std::filesystem::path& path) : fout(path) {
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
#ifdef BEREN_USE_MPI
    if (runtime_mpi_num_procs() > 1) {
        MPI_Barrier(MPI_COMM_WORLD);
    }
#endif
    globalStart = std::chrono::high_resolution_clock::now();
}

void writeFullProfile(const char* filename) {
    const int nprocs = runtime_mpi_num_procs();
    const int myproc = runtime_mpi_proc_rank();

    // Pack local filtered events + deduplicated string table into a flat wire buffer.
    std::vector<SerializedEvent> local_events;
    std::vector<char> local_strings;
    std::unordered_map<const char*, uint32_t> name_offsets;
    const int64_t threshold_ns = envOptions::timerThresholdNs();

    for (int64_t thrNum = 0; thrNum < maxThreads; ++thrNum) {
        const int64_t eventsCount = currEvents[thrNum].val;
        for (int64_t j = 0; j < eventsCount; ++j) {
            const Event& event = events[thrNum * maxEventsPerThread + j];
            if (event.name == nullptr) {
                continue;
            }
            using DurationNanoSec = std::chrono::duration<double, std::ratio<1L, 1'000'000'000L>>;
            const int64_t start = static_cast<int64_t>(DurationNanoSec(event.start - globalStart).count());
            const int64_t duration = static_cast<int64_t>(DurationNanoSec(event.end - event.start).count());
            if (duration < threshold_ns) {
                continue;
            }
            uint32_t offset = 0;
            std::unordered_map<const char*, uint32_t>::const_iterator it = name_offsets.find(event.name);
            if (it == name_offsets.end()) {
                offset = static_cast<uint32_t>(local_strings.size());
                const size_t len = std::strlen(event.name);
                local_strings.insert(local_strings.end(), event.name, event.name + len + 1);
                name_offsets.emplace(event.name, offset);
            } else {
                offset = it->second;
            }
            local_events.push_back(SerializedEvent{start, duration, event.m, static_cast<int32_t>(thrNum), offset,
                                                   static_cast<uint8_t>(event.unit),
                                                   static_cast<uint8_t>(event.isOmp ? 1 : 0)});
        }
    }

    if (myproc != 0) {
#ifdef BEREN_USE_MPI
        const int64_t header[2] = {static_cast<int64_t>(local_events.size()),
                                   static_cast<int64_t>(local_strings.size())};
        MPI_Send(header, 2, MPI_INT64_T, 0, 701, MPI_COMM_WORLD);
        if (header[0] > 0) {
            MPI_Send(local_events.data(), static_cast<int>(local_events.size() * sizeof(SerializedEvent)), MPI_BYTE, 0,
                     702, MPI_COMM_WORLD);
        }
        if (header[1] > 0) {
            MPI_Send(local_strings.data(), static_cast<int>(local_strings.size()), MPI_CHAR, 0, 703, MPI_COMM_WORLD);
        }
#endif
        return;
    }

    std::filesystem::path outFile = std::filesystem::absolute(filename);
    std::filesystem::path tmpOutFile =
        std::filesystem::absolute(filename).replace_filename("." + outFile.filename().string());

    bool write_ok = true;
    {
        JsonAuxPrinter jsonPrinter(tmpOutFile);
        auto emit_rank = [&](int proc, const std::vector<SerializedEvent>& rank_events,
                             const std::vector<char>& rank_strings) {
            int64_t cursor = 0;
            const int64_t total = static_cast<int64_t>(rank_events.size());
            for (int64_t thrNum = 0; thrNum < maxThreads; ++thrNum) {
                std::vector<double> prevBandwidths({0.0});
                std::vector<double> prevEndTimes({std::numeric_limits<double>::max()});
                const std::string nameBandwidthOmp = "bandwidth for thr" + std::to_string(thrNum);
                const std::string nameBandwidthMaster = "bandwidth for master thr";

                while (cursor < total && rank_events[cursor].thread_id == thrNum) {
                    const SerializedEvent& ev = rank_events[cursor++];
                    if (!write_ok) {
                        continue;
                    }
                    const char* event_name = rank_strings.data() + ev.name_offset;
                    const int64_t start = ev.start_ns;
                    const int64_t duration = ev.duration_ns;
                    const int64_t end = start + duration;
                    const MeasureUnit unit = static_cast<MeasureUnit>(ev.unit);
                    const bool is_omp = ev.is_omp != 0;

                    const double gb = unit == MeasureUnit::byte ? ev.m / 1024.0 / 1024.0 / 1024.0 : 0.0;
                    const double bandwidth = duration > 0 ? gb / (1e-9 * duration) : 0.0;

                    jsonPrinter.startBlock();
                    jsonPrinter.putFieldQuoted("name", event_name);
                    jsonPrinter.putFieldQuoted("ph", 'X');
                    jsonPrinter.putTimeNanoSeconds("ts", start);
                    jsonPrinter.putTimeNanoSeconds("dur", duration);
                    jsonPrinter.putField("tid", thrNum);
                    jsonPrinter.putField("pid", proc);
                    jsonPrinter.startBlockNamed("args");
                    if (unit == MeasureUnit::byte) {
                        jsonPrinter.putField("size Gb", gb);
                        if (ev.m != -1) {
                            jsonPrinter.putField("bandwidth Gb/s ", bandwidth);
                        }
                    } else if (unit == MeasureUnit::byte_no_bandwidth) {
                        jsonPrinter.putField("size Gb (no bandwidth)", gb);
                    } else {
                        if (ev.m != -1) {
                            jsonPrinter.putField("m", ev.m);
                            jsonPrinter.putField("perf", duration > 0 ? static_cast<double>(ev.m) / duration : 0.0);
                        }
                    }
                    jsonPrinter.finishBlock();
                    jsonPrinter.finishBlock();

                    if (thrNum == 0 && is_omp) {
                        continue;
                    }

                    assert(thrNum == 0 || is_omp);
                    const std::string& nameBandwidth = is_omp ? nameBandwidthOmp : nameBandwidthMaster;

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
                        std::cerr << "Unable to write profile data to temporary file " << tmpOutFile
                                  << ", abort writing" << std::endl;
                        write_ok = false;
                    }
                }
            }
        };

        emit_rank(0, local_events, local_strings);
#ifdef BEREN_USE_MPI
        std::vector<SerializedEvent> remote_events;
        std::vector<char> remote_strings;
        for (int proc = 1; proc < nprocs; ++proc) {
            int64_t header[2] = {0, 0};
            MPI_Recv(header, 2, MPI_INT64_T, proc, 701, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            remote_events.resize(static_cast<size_t>(header[0]));
            remote_strings.resize(static_cast<size_t>(header[1]));
            if (header[0] > 0) {
                MPI_Recv(remote_events.data(), static_cast<int>(remote_events.size() * sizeof(SerializedEvent)),
                         MPI_BYTE, proc, 702, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            }
            if (header[1] > 0) {
                MPI_Recv(remote_strings.data(), static_cast<int>(remote_strings.size()), MPI_CHAR, proc, 703,
                         MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            }
            emit_rank(proc, remote_events, remote_strings);
        }
#endif
    }

    if (write_ok) {
        std::filesystem::rename(tmpOutFile, outFile);
    }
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
