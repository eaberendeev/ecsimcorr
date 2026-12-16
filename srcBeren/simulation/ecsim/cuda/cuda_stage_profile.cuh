#pragma once

#include <array>
#include <cstdio>
#include <vector>

#include "cuda_memory.cuh"

#if __has_include(<nvtx3/nvToolsExt.h>)
#include <nvtx3/nvToolsExt.h>
#endif

namespace ecsim_cuda {
enum class ResidentStage {
    setup,
    sort,
    j1,
    response,
    predictor_setup,
    predictor,
    passes,
    quadratic_current,
    quadratic_solve,
    push_j2,
    corrector,
    finish,
    download,
    count
};

class ResidentStageProfile {
   public:
    explicit ResidentStageProfile(bool enabled) : enabled_(enabled) {
    }

    ~ResidentStageProfile() {
#ifdef NVTX_VERSION
        if (active_ != nullptr)
            nvtxRangePop();
#endif
        for (const std::vector<EventPair>& intervals : events_)
            for (const EventPair& pair : intervals) {
                if (pair.begin != nullptr)
                    cudaEventDestroy(pair.begin);
                if (pair.end != nullptr)
                    cudaEventDestroy(pair.end);
            }
    }

    ResidentStageProfile(const ResidentStageProfile&) = delete;
    ResidentStageProfile& operator=(const ResidentStageProfile&) = delete;

    void start_step() {
        if (!enabled_)
            return;
        ++step_;
        used_.fill(0);
    }

    void begin(ResidentStage stage) {
        if (!enabled_)
            return;
        const std::size_t index = static_cast<std::size_t>(stage);
        std::vector<EventPair>& intervals = events_[index];
        // Sort and J1 alternate by species. Reuse an event pair per occurrence.
        if (used_[index] == intervals.size()) {
            intervals.emplace_back();
            check(cudaEventCreate(&intervals.back().begin), "create CUDA stage start event");
            check(cudaEventCreate(&intervals.back().end), "create CUDA stage end event");
        }
        EventPair& pair = intervals[used_[index]++];
        check(cudaEventRecord(pair.begin), "record CUDA stage start");
        active_ = &pair;
#ifdef NVTX_VERSION
        nvtxRangePushA(names[index]);
#endif
    }

    void end() {
        if (!enabled_)
            return;
        check(cudaEventRecord(active_->end), "record CUDA stage end");
#ifdef NVTX_VERSION
        nvtxRangePop();
#endif
        active_ = nullptr;
    }

    void report(std::size_t predictor, std::size_t passes, std::size_t corrector, std::size_t particles) {
        if (!enabled_)
            return;
        check(cudaEventSynchronize(events_[static_cast<std::size_t>(ResidentStage::download)].back().end),
              "wait for CUDA stage profile");
        std::size_t free = 0, total = 0;
        check(cudaMemGetInfo(&free, &total), "query CUDA profile memory");
        std::printf(
            "resident_cuda_profile step=%zu particles=%zu device_used_bytes=%zu predictor_iterations=%zu "
            "pass_iterations=%zu corrector_iterations=%zu",
            step_, particles, total - free, predictor, passes, corrector);
        for (std::size_t i = 0; i < events_.size(); ++i) {
            double total_ms = 0.0;
            for (std::size_t j = 0; j < used_[i]; ++j) {
                float ms = 0.0f;
                const EventPair& pair = events_[i][j];
                check(cudaEventElapsedTime(&ms, pair.begin, pair.end), "read CUDA stage interval");
                total_ms += ms;
            }
            std::printf(" %s_ms=%.6f", names[i], total_ms);
        }
        std::printf("\n");
    }

   private:
    struct EventPair {
        cudaEvent_t begin = nullptr, end = nullptr;
    };

    static constexpr const char* names[] = {"setup",           "sort",      "j1",        "response",
                                            "predictor_setup", "predictor", "passes",    "quadratic_current",
                                            "quadratic_solve", "push_j2",   "corrector", "finish",
                                            "download"};
    bool enabled_;
    std::size_t step_ = 0;
    static constexpr std::size_t stages = static_cast<std::size_t>(ResidentStage::count);
    std::array<std::vector<EventPair>, stages> events_;
    std::array<std::size_t, stages> used_{};
    EventPair* active_ = nullptr;
};
}   // namespace ecsim_cuda
