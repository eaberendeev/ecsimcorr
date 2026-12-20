#pragma once

#include <cub/block/block_reduce.cuh>

#include <algorithm>
#include <limits>

#include "cuda_csr_matrix.cuh"
#include "runtime/env_options.h"

namespace ecsim_cuda {
namespace bicgstab {
template <typename T>
struct State {
    T rho;
    T next_rho;
    T alpha;
    T omega;
    T threshold;
    T residual;
    T* x;
    unsigned budget;
    unsigned iterations;
    Status status;
};

template <typename T>
struct Products {
    T first;
    T second;
};

template <typename T>
struct SumProducts {
    __host__ __device__ Products<T> operator()(Products<T> a, Products<T> b) const {
        return {a.first + b.first, a.second + b.second};
    }
};

constexpr int reducer_threads = 512;

// Total of the per-block partial pairs written by the vector and matrix kernels.
template <typename T>
__device__ Products<T> total(const T* sums, int count) {
    using Reduction = cub::BlockReduce<Products<T>, reducer_threads>;
    __shared__ typename Reduction::TempStorage temp;
    Products<T> part{};
    for (int i = threadIdx.x; i < count; i += reducer_threads) {
        part.first += sums[2 * i];
        part.second += sums[2 * i + 1];
    }
    return Reduction(temp).Reduce(part, SumProducts<T>{});
}

template <typename T>
__device__ void check_residual(State<T>& state, T square) {
    state.residual = sqrt(square);
    if (!isfinite(state.residual))
        state.status = Status::breakdown;
    else if (state.residual <= state.threshold)
        state.status = Status::converged;
}

template <typename T>
__global__ void dot_partials(int rows, const T* y, DotPartials<T> dots) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    store_partials(dots, row, rows, row < rows ? y[row] : T(0));
}

// The initial residual is also the shadow residual, so r.r starts both recurrences.
template <typename T>
__global__ void initialize(State<T>* state, T tolerance, T* x, unsigned budget, const T* sums, int count,
                           bool zero_guess) {
    const Products<T> dot = total(sums, count);
    if (threadIdx.x != 0)
        return;
    const T threshold = zero_guess ? tolerance * sqrt(dot.first) : tolerance;
    *state = {0, dot.first, 0, 0, threshold, 0, x, budget, 0, Status::active};
    check_residual(*state, dot.first);
    if (state->status == Status::active && dot.first == T(0))
        state->status = Status::breakdown;
}

template <typename T>
__global__ void update_direction(int rows, const State<T>* state, const T* r, const T* v, const T* inv_diag, T* p,
                                 T* p_hat) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= rows || state->status != Status::active)
        return;
    T value;
    if (state->iterations == 0) {
        value = r[row];
    } else {
        const T beta = (state->next_rho / state->rho) * (state->alpha / state->omega);
        value = r[row] + beta * (p[row] - state->omega * v[row]);
    }
    p[row] = value;
    if (inv_diag != nullptr)
        p_hat[row] = inv_diag[row] * value;
}

template <typename T>
__global__ void finish_direction(State<T>* state, const T* sums, int count) {
    if (state->status != Status::active)
        return;
    const Products<T> dot = total(sums, count);
    if (threadIdx.x != 0)
        return;
    const T alpha = state->next_rho / dot.first;
    if (dot.first == T(0) || !isfinite(alpha)) {
        state->status = Status::breakdown;
        return;
    }
    state->alpha = alpha;
    state->rho = state->next_rho;
}

template <typename T>
__global__ void advance_alpha(int rows, const State<T>* state, const T* r, const T* p_step, const T* v,
                              const T* inv_diag, T* s, T* s_hat, DotPartials<T> dots) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    const bool active = state->status == Status::active;
    T value = 0;
    if (row < rows && active) {
        state->x[row] += state->alpha * p_step[row];
        value = r[row] - state->alpha * v[row];
        s[row] = value;
        if (inv_diag != nullptr)
            s_hat[row] = inv_diag[row] * value;
    }
    store_partials(dots, row, rows, value);
}

template <typename T>
__global__ void finish_alpha(State<T>* state, const T* sums, int count) {
    if (state->status != Status::active)
        return;
    const Products<T> dot = total(sums, count);
    if (threadIdx.x != 0)
        return;
    ++state->iterations;
    check_residual(*state, dot.first);
}

template <typename T>
__global__ void finish_omega(State<T>* state, const T* sums, int count) {
    if (state->status != Status::active)
        return;
    const Products<T> dot = total(sums, count);
    if (threadIdx.x != 0)
        return;
    const T omega = dot.first / dot.second;
    if (dot.second == T(0) || !isfinite(omega) || omega == T(0))
        state->status = Status::breakdown;
    else
        state->omega = omega;
}

template <typename T>
__global__ void advance_omega(int rows, const State<T>* state, const T* s, const T* s_step, const T* t, T* r,
                              DotPartials<T> dots) {
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    const bool active = state->status == Status::active;
    T value = 0;
    if (row < rows && active) {
        state->x[row] += state->omega * s_step[row];
        value = s[row] - state->omega * t[row];
        r[row] = value;
    }
    store_partials(dots, row, rows, value);
}

template <typename T>
__global__ void finish_iteration(State<T>* state, const T* sums, int count) {
    if (state->status != Status::active)
        return;
    const Products<T> dot = total(sums, count);
    if (threadIdx.x != 0)
        return;
    check_residual(*state, dot.first);
    state->next_rho = dot.second;
    if (state->status == Status::active && (dot.second == T(0) || !isfinite(dot.second)))
        state->status = Status::breakdown;
}

#if CUDART_VERSION >= 12040
template <typename T>
__global__ void set_loop_condition(cudaGraphConditionalHandle condition, const State<T>* state) {
#if !defined(__CUDA_ARCH__) || __CUDA_ARCH__ >= 700
    cudaGraphSetConditional(condition, state->status == Status::active && state->iterations < state->budget);
#endif
}

inline void add_graph_node(cudaGraphNode_t* node, cudaGraph_t graph, const cudaGraphNode_t* dependencies,
                           std::size_t count, cudaGraphNodeParams& params) {
#if CUDART_VERSION >= 13000
    check(cudaGraphAddNode(node, graph, dependencies, nullptr, count, &params), "add CUDA BiCGStab graph node");
#else
    check(cudaGraphAddNode(node, graph, dependencies, count, &params), "add CUDA BiCGStab graph node");
#endif
}
#endif

template <typename T>
class DeviceIteration {
   public:
    explicit DeviceIteration(int rows, const T* inv_diag = nullptr)
        : rows_(rows), blocks_(spmv_blocks(rows)), inv_diag_(inv_diag), r_(rows), shadow_(rows), p_(rows), v_(rows),
          s_(rows), t_(rows), p_hat_(inv_diag != nullptr ? rows : 0), s_hat_(inv_diag != nullptr ? rows : 0),
          sums_(2 * std::size_t(blocks_)), state_(1) {
        // The last batch can still issue SpMV after an early exit.
        p_.clear();
        s_.clear();
        if (inv_diag != nullptr) {
            p_hat_.clear();
            s_hat_.clear();
        }
    }

    ~DeviceIteration() {
#if CUDART_VERSION >= 12040
        if (graph_exec_ != nullptr)
            cudaGraphExecDestroy(graph_exec_);
        if (graph_ != nullptr)
            cudaGraphDestroy(graph_);
        if (launch_stream_ != nullptr)
            cudaStreamDestroy(launch_stream_);
        if (ready_ != nullptr)
            cudaEventDestroy(ready_);
        if (done_ != nullptr)
            cudaEventDestroy(done_);
#endif
    }

    // A zero initial guess permits the first residual to alias the initial RHS norm.
    State<T> solve(const DeviceMatrix<T>& matrix, const T* rhs, T* x, unsigned budget, T tolerance,
                   bool zero_guess = false) {
        const std::size_t vector_bytes = std::size_t(rows_) * sizeof(T);
        check(cudaMemcpyAsync(r_.data(), rhs, vector_bytes, cudaMemcpyDeviceToDevice), "initialize BiCGStab residual");
        if (!zero_guess || !matrix_warmed_) {
            matrix.spmv(-1, x, 1, r_.data());
            matrix_warmed_ = true;
        }
        check(cudaMemcpyAsync(shadow_.data(), r_.data(), vector_bytes, cudaMemcpyDeviceToDevice),
              "initialize BiCGStab shadow residual");
        dot_partials<<<blocks_, spmv_threads>>>(rows_, r_.data(), DotPartials<T>{r_.data(), nullptr, sums_.data()});
        initialize<<<1, reducer_threads>>>(state_.data(), tolerance, x, budget, sums_.data(), blocks_, zero_guess);
        check(cudaGetLastError(), "initialize CUDA BiCGStab");

        State<T> host_state{};
#if CUDART_VERSION >= 12040
        if (budget != 0 && envOptions::getenvParsed<bool>("BEREN_CUDA_BICGSTAB_GRAPH", true) && init_graph(matrix)) {
            // A graph launched into the legacy stream blocks the host until earlier work drains;
            // a private stream ordered by events keeps the launch asynchronous.
            check(cudaEventRecord(ready_, nullptr), "order CUDA BiCGStab graph");
            check(cudaStreamWaitEvent(launch_stream_, ready_), "order CUDA BiCGStab graph");
            check(cudaGraphLaunch(graph_exec_, launch_stream_), "launch CUDA BiCGStab graph");
            check(cudaEventRecord(done_, launch_stream_), "order CUDA BiCGStab graph");
            check(cudaStreamWaitEvent(nullptr, done_), "order CUDA BiCGStab graph");
            state_.download(&host_state);
            if (host_state.status != Status::active || host_state.iterations != 0)
                return host_state;
            // A condition setter compiled for an older device can leave the graph idle.
            check(cudaGraphExecDestroy(graph_exec_), "release inactive CUDA BiCGStab graph");
            graph_exec_ = nullptr;
        }
#endif
        constexpr unsigned iterations_per_batch = 4;
        unsigned enqueued = 0;
        do {
            const unsigned batch = std::min(budget - enqueued, iterations_per_batch);
            for (unsigned i = 0; i < batch; ++i)
                iterate(matrix, nullptr);
            check(cudaGetLastError(), "enqueue CUDA BiCGStab batch");
            state_.download(&host_state);
            enqueued += batch;
        } while (host_state.status == Status::active && enqueued < budget);
        return host_state;
    }

   private:
#if CUDART_VERSION >= 12040
    bool init_graph(const DeviceMatrix<T>& matrix) {
        if (graph_attempted_)
            return graph_exec_ != nullptr;
        graph_attempted_ = true;
        int device = 0, major = 0;
        check(cudaGetDevice(&device), "get device for CUDA BiCGStab graph");
        check(cudaDeviceGetAttribute(&major, cudaDevAttrComputeCapabilityMajor, device), "get graph device capability");
        if (major < 7)
            return false;

        cudaStream_t stream = nullptr;
        bool capture_started = false;
        try {
            check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking), "create CUDA graph capture stream");
            check(cudaGraphCreate(&graph_, 0), "create CUDA BiCGStab graph");
            cudaGraphConditionalHandle condition{};
            check(cudaGraphConditionalHandleCreate(&condition, graph_, 0, cudaGraphCondAssignDefault),
                  "create CUDA BiCGStab graph condition");
            State<T>* state = state_.data();
            void* arguments[] = {&condition, &state};
            cudaGraphNodeParams start_params{};
            start_params.type = cudaGraphNodeTypeKernel;
            start_params.kernel.func = reinterpret_cast<void*>(set_loop_condition<T>);
            start_params.kernel.gridDim = dim3(1);
            start_params.kernel.blockDim = dim3(1);
            start_params.kernel.kernelParams = arguments;
            cudaGraphNode_t start = nullptr;
            add_graph_node(&start, graph_, nullptr, 0, start_params);
            cudaGraphNodeParams params{};
            params.type = cudaGraphNodeTypeConditional;
            params.conditional.handle = condition;
            params.conditional.type = cudaGraphCondTypeWhile;
            params.conditional.size = 1;
            cudaGraphNode_t loop = nullptr;
            add_graph_node(&loop, graph_, &start, 1, params);
            matrix.set_stream(stream);
            check(cudaStreamBeginCaptureToGraph(stream, params.conditional.phGraph_out[0], nullptr, nullptr, 0,
                                               cudaStreamCaptureModeThreadLocal), "capture CUDA BiCGStab iteration");
            capture_started = true;
            iterate(matrix, stream);
            set_loop_condition<<<1, 1, 0, stream>>>(condition, state_.data());
            check(cudaGetLastError(), "capture CUDA BiCGStab continuation");
            cudaGraph_t captured = nullptr;
            const cudaError_t end_status = cudaStreamEndCapture(stream, &captured);
            capture_started = false;
            check(end_status, "finish CUDA BiCGStab graph capture");
            check(cudaGraphInstantiate(&graph_exec_, graph_, 0), "instantiate CUDA BiCGStab graph");
            check(cudaStreamCreateWithFlags(&launch_stream_, cudaStreamNonBlocking), "create CUDA BiCGStab stream");
            check(cudaEventCreateWithFlags(&ready_, cudaEventDisableTiming), "create CUDA BiCGStab event");
            check(cudaEventCreateWithFlags(&done_, cudaEventDisableTiming), "create CUDA BiCGStab event");
            check(cudaGraphUpload(graph_exec_, launch_stream_), "upload CUDA BiCGStab graph");
        } catch (const std::runtime_error&) {
            if (capture_started) {
                cudaGraph_t captured = nullptr;
                cudaStreamEndCapture(stream, &captured);
            }
            if (graph_exec_ != nullptr)
                cudaGraphExecDestroy(graph_exec_);
            graph_exec_ = nullptr;
            cudaGetLastError();
        }
        matrix.set_stream(nullptr);
        if (stream != nullptr)
            check(cudaStreamDestroy(stream), "release CUDA BiCGStab capture stream");
        return graph_exec_ != nullptr;
    }
#endif

    // y = A x with block partials of first . y and second . y.
    void multiply(const DeviceMatrix<T>& matrix, const T* x, T* y, const T* first, const T* second,
                  cudaStream_t stream) {
        const DotPartials<T> dots{first, second, sums_.data(), &state_.data()->status};
        if (matrix.spmv_dot(x, y, dots))
            return;
        matrix.spmv(1, x, 0, y);
        dot_partials<<<blocks_, spmv_threads, 0, stream>>>(rows_, y, dots);
    }

    void iterate(const DeviceMatrix<T>& matrix, cudaStream_t stream) {
        State<T>* state = state_.data();
        T* sums = sums_.data();
        const T* p_step = inv_diag_ != nullptr ? p_hat_.data() : p_.data();
        const T* s_step = inv_diag_ != nullptr ? s_hat_.data() : s_.data();
        update_direction<<<blocks_, spmv_threads, 0, stream>>>(rows_, state, r_.data(), v_.data(), inv_diag_, p_.data(),
                                                               p_hat_.data());
        multiply(matrix, p_step, v_.data(), shadow_.data(), nullptr, stream);
        finish_direction<<<1, reducer_threads, 0, stream>>>(state, sums, blocks_);
        advance_alpha<<<blocks_, spmv_threads, 0, stream>>>(rows_, state, r_.data(), p_step, v_.data(), inv_diag_,
                                                            s_.data(), s_hat_.data(),
                                                            DotPartials<T>{s_.data(), nullptr, sums});
        finish_alpha<<<1, reducer_threads, 0, stream>>>(state, sums, blocks_);
        multiply(matrix, s_step, t_.data(), s_.data(), t_.data(), stream);
        finish_omega<<<1, reducer_threads, 0, stream>>>(state, sums, blocks_);
        advance_omega<<<blocks_, spmv_threads, 0, stream>>>(rows_, state, s_.data(), s_step, t_.data(), r_.data(),
                                                            DotPartials<T>{r_.data(), shadow_.data(), sums});
        finish_iteration<<<1, reducer_threads, 0, stream>>>(state, sums, blocks_);
    }

    int rows_;
    int blocks_;
    const T* inv_diag_ = nullptr;
    bool matrix_warmed_ = false;
    DeviceBuffer<T> r_, shadow_, p_, v_, s_, t_, p_hat_, s_hat_, sums_;
    DeviceBuffer<State<T>> state_;
#if CUDART_VERSION >= 12040
    cudaGraph_t graph_ = nullptr;
    cudaGraphExec_t graph_exec_ = nullptr;
    cudaStream_t launch_stream_ = nullptr;
    cudaEvent_t ready_ = nullptr, done_ = nullptr;
    bool graph_attempted_ = false;
#endif
};
}   // namespace bicgstab
}   // namespace ecsim_cuda
