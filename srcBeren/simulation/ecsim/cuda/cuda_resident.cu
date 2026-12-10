#include <algorithm>
#include <cmath>
#include <cfloat>
#include <cstring>
#include <cub/block/block_reduce.cuh>
#include <cub/device/device_scan.cuh>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include "coupling/shape.h"
#include "cuda_field_solver.h"
#include "cuda_gather.cuh"
#include "cuda_memory.cuh"
#include "cuda_periodic_corrector.cuh"
#include "cuda_resident.h"
#include "cuda_stage_profile.cuh"
#include "cuda_yee_stencil.h"
#include "include/config.h"
#include "particles/boris_velocity.h"
#include "particles/cylinder_path.h"
#include "cuda_response.h"
#include "runtime/env_options.h"

#ifdef BEREN_CUDA_CUFFT
#include "cuda_fft_corrector.cuh"
#endif

// Keep read-only stencil parameters in parameter space instead of per-thread local memory.
#if __CUDACC_VER_MAJOR__ >= 12
#define BEREN_CUDA_GRID_PARAMETER __grid_constant__
#else
#define BEREN_CUDA_GRID_PARAMETER
#endif

namespace ecsim_cuda {
namespace {
constexpr int threads = 128;
constexpr int warp_size = 32;
constexpr unsigned full_mask = 0xffffffffu;
constexpr int response_nodes = ecsim_response::cuda::support_nodes;
constexpr int components = ecsim_response::cuda::components;
constexpr int support_groups = ecsim_response::cuda::support_groups;
constexpr int cell_columns = components * ecsim_response::cuda::nodes_per_component;
constexpr int cell_entries = ecsim_response::cuda::block_entries;
constexpr int response_pairs = components * components;
constexpr int path_nodes = 4;
constexpr int path_planes = path_nodes - 1;
constexpr int mma_particles = 4;
// Particles are sorted by storage cell and the octant that selects the linear support.
// A key keeps this bit when the drift already resolved a wall and stored the final state.
constexpr int final_key = 1 << 30;

// A path tile is a run of envelope bins along the fastest storage axis (z); its brick holds
// the four-node envelopes of these bins.
constexpr int tile_cells = 4;
constexpr int tile_warps = 4;
constexpr int tile_threads = tile_warps * warp_size;
// Staged operands of a warp chunk; the padding spreads the four-particle slices over banks.
constexpr int stage_pitch = warp_size + mma_particles;
constexpr int brick_side = path_nodes;
constexpr int brick_depth = tile_cells + path_planes;
constexpr int brick_nodes = brick_side * brick_side * brick_depth;

// One block assembles the response of one cell; its warps take 32-particle chunks.
constexpr int response_warps = 4;
constexpr int response_threads = response_warps * warp_size;
// Cells with at most this many particles skip the shared cell block: each octant
// writes its products straight to the predictor.
constexpr int sparse_cell_population = 32;
constexpr int total_slots = 64;
static_assert(response_nodes * mma_particles == warp_size && 2 * path_nodes * mma_particles == warp_size);

// SM 8.0 FP64 m8n8k4 lane layout: A is (lane/4, lane%4), B is the transpose,
// and C is (lane/4, 2*(lane%4) + {0,1}). See the PTX ISA fragment layout.
struct MmaAccumulator {
    double first = 0.0;
    double second = 0.0;

    // Every lane of the warp must call it, as for mma.sync.
    __device__ void add(double left, double right) {
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
        asm("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 {%0, %1}, {%2}, {%3}, {%0, %1};"
            : "+d"(first), "+d"(second)
            : "d"(left), "d"(right));
#else
        // Without FP64 tensor cores: the same product from the fragments of the other lanes.
        const int lane = threadIdx.x % warp_size;
        const int row = lane / 4, column = 2 * (lane % 4);
#pragma unroll
        for (int k = 0; k < 4; ++k) {
            const double a = __shfl_sync(0xffffffffu, left, 4 * row + k);
            const double b0 = __shfl_sync(0xffffffffu, right, 4 * column + k);
            const double b1 = __shfl_sync(0xffffffffu, right, 4 * (column + 1) + k);
            first = fma(a, b0, first);
            second = fma(a, b1, second);
        }
#endif
    }
};

unsigned blocks(std::size_t count) {
    return (count + threads - 1) / threads;
}

__device__ int thread_index() {
    return blockIdx.x * blockDim.x + threadIdx.x;
}

__device__ double normalized_coordinate(double point, const ResidentGrid& grid, int axis) {
    const double inverse = grid.exact_inverse_cell_size[axis];
    // An exact reciprocal preserves the rounding of division at stencil boundaries.
    return inverse != 0.0 ? __dmul_rn(point, inverse) : point / grid.cell_size[axis];
}

__device__ Vector3R normalized(const Vector3R& point, const ResidentGrid& grid) {
    return {normalized_coordinate(point[0], grid, 0), normalized_coordinate(point[1], grid, 1),
            normalized_coordinate(point[2], grid, 2)};
}

__device__ PointStencil linear_stencil(const Vector3R& coord, const Vector3I& origin, const Vector3I& strides) {
    PointStencil stencil{};
    Vector3I storage;
    for (int axis = 0; axis < 3; ++axis) {
        const double shifted = coord[axis] - 0.5;
        const int offset = shifted < origin[axis] ? -1 : 0;
        const double fraction = coord[axis] - origin[axis];
        const double shifted_fraction = shifted - (origin[axis] + offset);
        stencil.weights[0][axis][0] = 1.0 - fraction;
        stencil.weights[0][axis][1] = fraction;
        stencil.weights[1][axis][0] = 1.0 - shifted_fraction;
        stencil.weights[1][axis][1] = shifted_fraction;
        stencil.shifted_origin_offset[axis] = offset;
        storage[axis] = origin[axis] + GHOST_CELLS;
    }
    stencil.base = storage.dot(strides);
    return stencil;
}

__device__ Vector3I cell_origin(const Vector3R& coordinates) {
    return {static_cast<int>(floor(coordinates[0])), static_cast<int>(floor(coordinates[1])),
            static_cast<int>(floor(coordinates[2]))};
}

__device__ PointStencil linear_stencil(const Vector3R& position, const ResidentGrid& grid) {
    const Vector3R coord = normalized(position, grid);
    return linear_stencil(coord, cell_origin(coord), grid.strides);
}

__device__ int particle_key(const PointStencil& stencil) {
    return stencil.base / components * support_groups +
           ecsim_response::cuda::support_group(stencil.shifted_origin_offset);
}

__device__ double wrap_coordinate(double coord, double lo, double hi) {
    if (coord >= lo && coord < hi)
        return coord;
    const double length = hi - lo;
    coord = lo + fmod(coord - lo, length);
    if (coord < lo)
        coord += length;
    return coord >= hi ? lo : coord;
}

__device__ Vector3R wrap(Vector3R coord, const ResidentGrid& grid, const Vector3I& periods) {
    for (int axis = 0; axis < 3; ++axis)
        if (periods[axis] != 0)
            coord[axis] = wrap_coordinate(coord[axis], grid.lower[axis], grid.upper[axis]);
    return coord;
}

// Positions and velocities of one species, one plane per coordinate.
struct ParticleView {
    double* data;
    std::size_t pitch;

    __device__ Vector3R position(int i) const {
        return {data[i], data[pitch + i], data[2 * pitch + i]};
    }

    __device__ Vector3R velocity(int i) const {
        return {data[3 * pitch + i], data[4 * pitch + i], data[5 * pitch + i]};
    }

    __device__ void store(int i, const Vector3R& position, const Vector3R& velocity) const {
        for (int axis = 0; axis < 3; ++axis) {
            data[axis * pitch + i] = position[axis];
            data[(3 + axis) * pitch + i] = velocity[axis];
        }
    }

    // A particle lost after the last sort keeps its slot until the next one.
    __device__ void remove(int i) const {
        data[i] = __longlong_as_double(0x7ff8000000000000ll);
    }

    __device__ bool removed(int i) const {
        return isnan(data[i]);
    }
};

struct SpeciesTotals {
    double power;
    double kinetic;
    double work;
    double scale;
    double kinetic_components[3];
    double lost_energy[ALL_FACES.size()];
    double late_lost_energy[ALL_FACES.size()];
    double lost_predictor_work[ALL_FACES.size()];
    double outgoing_power[ALL_FACES.size()];
    double wall_work;
    int lost[ALL_FACES.size()];
    int reflected[ALL_FACES.size()];
    int late_lost;
    int stored;
};

// Block sums of the push are spread over a few slots to keep same-address atomics rare.
struct PushSums {
    double power;
    double kinetic;
    double components[3];
};

struct SumPush {
    __device__ PushSums operator()(const PushSums& a, const PushSums& b) const {
        return {
            a.power + b.power,
            a.kinetic + b.kinetic,
            {a.components[0] + b.components[0], a.components[1] + b.components[1], a.components[2] + b.components[2]}};
    }
};

template <int Threads>
__device__ void add_push_sums(const PushSums& contribution, PushSums* slots) {
    using Reduction = cub::BlockReduce<PushSums, Threads>;
    __shared__ typename Reduction::TempStorage temp;
    const PushSums total = Reduction(temp).Reduce(contribution, SumPush{});
    if (threadIdx.x == 0) {
        PushSums& slot = slots[blockIdx.x % total_slots];
        atomicAdd(&slot.power, total.power);
        atomicAdd(&slot.kinetic, total.kinetic);
        for (int axis = 0; axis < 3; ++axis) atomicAdd(&slot.components[axis], total.components[axis]);
    }
}

struct ResponseOutput {
    // Rows of the slot-major predictor pattern; zero when the response is a CSR matrix.
    int stencil_rows;
    const int* row_offsets;
    const int* slot_offsets;
    const int* irregular_slots;
    const ecsim_response::cuda::RegularPositions* positions;
    double* coefficients;
    float* response_fp32;
    const char* response_mask;
    const int* response_row_index;
    int response_rows;
    double* current;
    int* error;
    // Active response rows: the boundary mask by unknown row (slot * mask_rows + row).
    const char* row_mask = nullptr;
    int mask_rows = 0;

    __device__ void add(std::size_t entry, double value) const {
        if (response_fp32 != nullptr) {
            if (response_mask == nullptr || response_mask[entry] != 0)
                atomicAdd(response_fp32 + entry, static_cast<float>(value));
        } else {
            atomicAdd(coefficients + entry, value);
        }
    }

    __device__ void add_stencil(int row, int slot, double value) const {
        const int index = response_row_index == nullptr ? row : response_row_index[row];
        if (index < 0)
            return;
        if (row_mask != nullptr && row_mask[std::size_t(slot) * mask_rows + row] == 0)
            return;
        add(std::size_t(slot) * response_rows + index, value);
    }
};

__device__ Vector3R response_column(int component, const Vector3R& b, double factor) {
    const Vector3R unit(component == 0, component == 1, component == 2);
    return factor * (unit + unit.cross(b) + b[component] * b);
}

__device__ Vector3R predicted_current(const Vector3R& velocity, const Vector3R& b, double beta) {
    return beta * (velocity + velocity.cross(b) + b * velocity.dot(b));
}

__device__ int warp_reserve(int* heads, int key) {
    const unsigned peers = __match_any_sync(__activemask(), key);
    const int lane = threadIdx.x % warp_size;
    const int leader = __ffs(peers) - 1;
    int base = 0;
    if (lane == leader)
        base = atomicAdd(heads + key, __popc(peers));
    return __shfl_sync(peers, base, leader) + __popc(peers & ((1u << lane) - 1u));
}

__device__ int period_index(int logical, int period) {
    if (period == 0 || static_cast<unsigned>(logical) < static_cast<unsigned>(period))
        return logical + GHOST_CELLS;
    const int value = logical % period;
    return (value < 0 ? value + period : value) + GHOST_CELLS;
}

// Unknown rows that the response of the particles in occupied cells can reach: every component of
// the nodes cell-1..cell+2 (the half-shifted linear support of the electric components).
__global__ void mark_response_rows(int cell_count, const int* const* offsets, int species_count, ResidentGrid grid,
                                   const int* unknown, int* flags) {
    const int cell = thread_index();
    if (cell >= cell_count)
        return;
    int population = 0;
    for (int s = 0; s < species_count; ++s)
        population += offsets[s][(cell + 1) * support_groups] - offsets[s][cell * support_groups];
    if (population == 0)
        return;
    int base[components];
    for (int axis = 0; axis < components; ++axis)
        base[axis] = (cell * components / grid.strides[axis]) % grid.size[axis];
    for (int x = -1; x <= 2; ++x)
        for (int y = -1; y <= 2; ++y)
            for (int z = -1; z <= 2; ++z) {
                const int node[components] = {base[0] + x, base[1] + y, base[2] + z};
                bool inside = true;
                for (int axis = 0; axis < components; ++axis)
                    inside &= node[axis] >= 0 && node[axis] < grid.size[axis];
                if (!inside)
                    continue;
                const int point = node[0] * grid.strides[0] + node[1] * grid.strides[1] + node[2] * grid.strides[2];
                for (int component = 0; component < components; ++component) {
                    const int row = unknown[point + component];
                    // Neighbouring cells share rows.
                    if (row >= 0)
                        atomicOr(flags + row, 1);
                }
            }
}

__global__ void index_response_rows(int rows, const int* flags, const int* positions, int* index) {
    const int row = thread_index();
    if (row < rows)
        index[row] = flags[row] != 0 ? positions[row] : -1;
}

__global__ void deposit_charge(ParticleView particles, int count, ResidentGrid grid, Vector3I periods,
                               double macro_charge, double* density) {
    const int i = thread_index();
    if (i >= count || particles.removed(i))
        return;
    const Vector3R coord = normalized(particles.position(i), grid);
    int nodes[3][4];
    double weights[3][4];
    for (int axis = 0; axis < 3; ++axis) {
        const int origin = static_cast<int>(floor(coord[axis])) - 1;
        for (int k = 0; k < 4; ++k) {
            nodes[axis][k] = period_index(origin + k, periods[axis]);
            weights[axis][k] = Shape2(double(origin + k) - coord[axis]);
            if (nodes[axis][k] < 0 || nodes[axis][k] >= grid.size[axis])
                weights[axis][k] = 0.0;
        }
    }
    for (int x = 0; x < 4; ++x)
        for (int y = 0; y < 4; ++y)
            for (int z = 0; z < 4; ++z) {
                const double value = macro_charge * weights[0][x] * weights[1][y] * weights[2][z];
                if (value != 0.0) {
                    const Vector3I node(nodes[0][x], nodes[1][y], nodes[2][z]);
                    atomicAdd(density + node.dot(grid.strides) / 3, value);
                }
            }
}

// Planes of the diagnostic second moments (storage node index along `axis`).
struct MomentPlanes {
    static constexpr int capacity = 16;
    int count;
    int axis[capacity];
    int position[capacity];
};

// deposit_second_moments_on_planes of the host: m mpw v_a v_b (rr, pp, zz, rp, rz, zp) with the
// linear node shape, from the particles whose shape reaches a requested plane. Nodes off the
// planes receive partial sums and are not read.
__global__ void deposit_second_moments(ParticleView particles, int count, int scaled, double scale,
                                       ResidentGrid grid, double weight, Vector3R center, MomentPlanes planes,
                                       double* moments) {
    const int i = thread_index();
    if (i >= count || particles.removed(i))
        return;
    const Vector3R position = particles.position(i);
    const Vector3R coord = normalized(position, grid);
    const Vector3I origin = cell_origin(coord);
    bool near = false;
    for (int plane = 0; plane < planes.count; ++plane) {
        const int offset = planes.position[plane] - (origin[planes.axis[plane]] + GHOST_CELLS);
        near |= offset == 0 || offset == 1;
    }
    if (!near)
        return;
    // The pending energy correction of the first `scaled` particles, as in the particle snapshot.
    const Vector3R velocity = (i < scaled ? scale : 1.0) * particles.velocity(i);
    const double x = position[0] - center[0], y = position[1] - center[1];
    const double radius2 = x * x + y * y;
    Vector3R v = velocity;
    if (radius2 != 0.0) {
        const double inverse = 1.0 / sqrt(radius2);
        v = Vector3R((x * velocity[0] + y * velocity[1]) * inverse, (-y * velocity[0] + x * velocity[1]) * inverse,
                     velocity[2]);
    }
    const double moment[6] = {v[0] * v[0], v[1] * v[1], v[2] * v[2], v[0] * v[1], v[0] * v[2], v[2] * v[1]};
    for (int n = 0; n < 8; ++n) {
        const int offsets[3] = {(n >> 2) & 1, (n >> 1) & 1, n & 1};
        double w = weight;
        Vector3I node;
        for (int axis = 0; axis < 3; ++axis) {
            const double fraction = coord[axis] - origin[axis];
            w *= offsets[axis] ? fraction : 1.0 - fraction;
            node[axis] = origin[axis] + GHOST_CELLS + offsets[axis];
        }
        if (w == 0.0)
            continue;
        const int index = node.dot(grid.strides) / components;
        for (int c = 0; c < 6; ++c) atomicAdd(moments + std::size_t(index) * 6 + c, w * moment[c]);
    }
}

// ParticlesArray::calculate_energy_spectrum: kinetic energies of the stored particles with their
// pending correction, range first (non-negative doubles order as their bit patterns), then bins.
__device__ double particle_energy(const ParticleView& particles, int i, int scaled, double scale,
                                  double kinetic_scale) {
    const double factor = i < scaled ? scale : 1.0;
    return kinetic_scale * factor * factor * particles.velocity(i).squaredNorm();
}

__global__ void energy_range(ParticleView particles, int count, int scaled, double scale, double kinetic_scale,
                             unsigned long long* range) {
    const int i = thread_index();
    if (i >= count || particles.removed(i))
        return;
    const double energy = particle_energy(particles, i, scaled, scale, kinetic_scale);
    const unsigned long long bits = __double_as_longlong(energy);
    atomicMin(range, bits);
    atomicMax(range + 1, bits);
}

constexpr int spectrum_bins = 1000;

__global__ void energy_histogram(ParticleView particles, int count, int scaled, double scale, double kinetic_scale,
                                 double minimum, double width, int* counts) {
    __shared__ int bins[spectrum_bins];
    for (int b = threadIdx.x; b < spectrum_bins; b += blockDim.x) bins[b] = 0;
    __syncthreads();
    const int i = thread_index();
    if (i < count && !particles.removed(i)) {
        const double energy = particle_energy(particles, i, scaled, scale, kinetic_scale);
        const int index = min(max(static_cast<int>((energy - minimum) / width), 0), spectrum_bins - 1);
        atomicAdd(bins + index, 1);
    }
    __syncthreads();
    for (int b = threadIdx.x; b < spectrum_bins; b += blockDim.x)
        if (bins[b] != 0)
            atomicAdd(counts + b, bins[b]);
}

// The CPU diagnostic includes periodic aliases and all halo rows.
struct ContinuityReduction {
    double square_sum;
    unsigned long long max_bits;
};

struct CombineContinuity {
    __device__ ContinuityReduction operator()(ContinuityReduction left, ContinuityReduction right) const {
        return {left.square_sum + right.square_sum, left.max_bits > right.max_bits ? left.max_bits : right.max_bits};
    }
};

__global__ void reduce_continuity(DeviceCsr divergence, const int* storage_owner, const double* density_scale,
                                  const double* current_scale, const double* before, const double* after,
                                  const double* current, double inv_dt, ContinuityReduction* result) {
    using Reduction = cub::BlockReduce<ContinuityReduction, threads>;
    __shared__ Reduction::TempStorage temp;
    const int i = thread_index();
    ContinuityReduction contribution{};
    if (i < divergence.rows) {
        const int owner = storage_owner[3 * i] / 3;
        double div = 0.0;
        for (int p = divergence.offsets[i]; p < divergence.offsets[i + 1]; ++p) {
            const int column = divergence.columns[p];
            div += divergence.values[p] * (current_scale[column] * current[storage_owner[column]]);
        }
        const double residual = density_scale[i] * (after[owner] - before[owner]) * inv_dt + div;
        contribution = {residual * residual, static_cast<unsigned long long>(__double_as_longlong(fabs(residual)))};
    }
    const ContinuityReduction total = Reduction(temp).Reduce(contribution, CombineContinuity{});
    if (threadIdx.x == 0) {
        atomicAdd(&result->square_sum, total.square_sum);
        atomicMax(&result->max_bits, total.max_bits);
    }
}

template <int Component>
__device__ void deposit_path_component(const double (&before)[3][4], const double (&after)[3][4],
                                       const int (&offsets)[3][4], double scale, double* current) {
    constexpr int t0 = (Component + 1) % 3, t1 = (Component + 2) % 3;
    double longitudinal[3];
#pragma unroll
    for (int k = 0; k < 3; ++k) longitudinal[k] = scale * (after[Component][k] - before[Component][k]);
    for (int i = 0; i < 4; ++i) {
        if (offsets[t0][i] < 0)
            continue;
        for (int j = 0; j < 4; ++j) {
            if (offsets[t1][j] < 0)
                continue;
            const double transverse = after[t0][i] * (2.0 * after[t1][j] + before[t1][j]) +
                                      before[t0][i] * (2.0 * before[t1][j] + after[t1][j]);
            if (transverse == 0.0)
                continue;
            const int base = offsets[t0][i] + offsets[t1][j] + Component;
            double value = 0.0;
#pragma unroll
            for (int k = 0; k < 3; ++k) {
                value -= longitudinal[k] * transverse;
                if (value != 0.0 && offsets[Component][k] >= 0)
                    atomicAdd(current + base + offsets[Component][k], value);
            }
        }
    }
}

__device__ bool path_origin(const Vector3R& start, const Vector3R& end, Vector3I& origin) {
#pragma unroll
    for (int axis = 0; axis < 3; ++axis) {
        origin[axis] = static_cast<int>(floor(fmin(start[axis], end[axis]) + 0.5)) - 1;
        if (fmax(start[axis], end[axis]) > origin[axis] + 2.5)
            return false;
    }
    return true;
}

// Path current of one particle straight into the global grid. Tiles use it for
// paths that leave their brick: wall legs and moves beyond the neighbor cell.
__device__ void deposit_path(const Vector3R& start, const Vector3R& end, const ResidentGrid& grid,
                             const Vector3I& periods, double macro_charge, double dt, double* current, int* error) {
    const Vector3R a = normalized(start, grid), b = normalized(end, grid);
    Vector3I origin;
    if (!path_origin(a, b, origin)) {
        atomicExch(error, 2);
        return;
    }
    double wa[3][4], wb[3][4];
    int offsets[3][4];
#pragma unroll
    for (int axis = 0; axis < 3; ++axis) {
#pragma unroll
        for (int i = 0; i < 4; ++i) {
            const int node = period_index(origin[axis] + i, periods[axis]);
            offsets[axis][i] = node >= 0 && node < grid.size[axis] ? node * grid.strides[axis] : -1;
            wa[axis][i] = Shape2(double(origin[axis] + i) - a[axis]);
            wb[axis][i] = Shape2(double(origin[axis] + i) - b[axis]);
        }
    }
    const double denominator = 6.0 * dt;
    deposit_path_component<0>(wa, wb, offsets, macro_charge * grid.cell_size[0] / denominator, current);
    deposit_path_component<1>(wa, wb, offsets, macro_charge * grid.cell_size[1] / denominator, current);
    deposit_path_component<2>(wa, wb, offsets, macro_charge * grid.cell_size[2] / denominator, current);
}

// A boundary leg or a particle moving farther than one cell can leave the
// four-node envelope. Keep the original dt on each subsegment.
__device__ __noinline__ void deposit_complete_path(const Vector3R& start, const Vector3R& end,
                                                    const ResidentGrid& grid, const Vector3I& periods,
                                                    double macro_charge, double dt, double* current, int* error) {
    Vector3I origin;
    if (path_origin(normalized(start, grid), normalized(end, grid), origin)) {
        deposit_path(start, end, grid, periods, macro_charge, dt, current, error);
        return;
    }
    const Vector3R span = end - start;
    const int pieces = max(2, static_cast<int>(ceil(normalized(span, grid).abs_max())));
    Vector3R previous = start;
    for (int piece = 1; piece <= pieces; ++piece) {
        const Vector3R next = piece == pieces ? end : start + (double(piece) / pieces) * span;
        deposit_path(previous, next, grid, periods, macro_charge, dt, current, error);
        previous = next;
    }
}

__device__ bool outside_wall(Face face, const Vector3R& point, const ResidentGrid& grid, double eps = 0.0) {
    if (face == Face::CYLINDER) {
        const double x = point[0] - grid.cylinder_center[0], y = point[1] - grid.cylinder_center[1];
        return grid.use_cylinder && x * x + y * y > grid.cylinder_radius * grid.cylinder_radius - eps;
    }
    const int direction = static_cast<int>(face);
    const int axis = direction / 2;
    return direction % 2 == 0 ? point[axis] < grid.lower[axis] + eps : point[axis] >= grid.upper[axis] - eps;
}

__device__ bool inside_domain(const Vector3R& point, const ResidentGrid& grid, double eps = 0.0) {
    bool inside = true;
    for (int direction = 0; direction < 6; ++direction)
        inside &= !outside_wall(static_cast<Face>(direction), point, grid, eps);
    return inside && !outside_wall(Face::CYLINDER, point, grid, eps);
}

__device__ Face first_wall(const Vector3R& start, const Vector3R& end, const ResidentGrid& grid, unsigned wall_mask,
                           Vector3R& hit) {
    Face face = Face::UNAVAILABLE;
    double first = 1.0;
    for (int direction = 0; direction < 6; ++direction) {
        if ((wall_mask & (1u << direction)) == 0)
            continue;
        const int axis = direction / 2;
        const bool lower = direction % 2 == 0;
        const double plane = lower ? grid.lower[axis] : grid.upper[axis];
        if (lower ? (start[axis] < plane || end[axis] >= plane)
                  : (start[axis] > plane || end[axis] < plane || end[axis] <= start[axis]))
            continue;
        const double t = (plane - start[axis]) / (end[axis] - start[axis]);
        if (t < first || face == Face::UNAVAILABLE) {
            first = t;
            face = static_cast<Face>(direction);
        }
    }
    if (grid.use_cylinder && (wall_mask & (1u << static_cast<int>(Face::CYLINDER)))) {
        const double time = cylinder_exit_fraction(start, end, grid.cylinder_center, grid.cylinder_radius);
        if (time < first) {
            first = time;
            face = Face::CYLINDER;
        }
    }
    if (face != Face::UNAVAILABLE) {
        hit = start + first * (end - start);
        if (face != Face::CYLINDER) {
            const int direction = static_cast<int>(face);
            const int axis = direction / 2;
            hit[axis] = direction % 2 == 0 ? grid.lower[axis] : grid.upper[axis];
        }
    }
    return face;
}

__device__ const ResidentWall* select_wall(const ResidentWall* walls, int count, Face hit, const Vector3R& end,
                                           const ResidentGrid& grid) {
    for (int i = 0; i < count; ++i) {
        const ResidentWall& wall = walls[i];
        if (hit != Face::UNAVAILABLE) {
            if (wall.face == hit)
                return &wall;
            continue;
        }
        const double eps = wall.reflects_electrons ? 1e-12 : 0.0;
        if (!outside_wall(wall.face, end, grid, eps))
            continue;
        bool other_face = false;
        if (wall.reflects_electrons)
            for (int direction = 0; direction < 6; ++direction) {
                const Face other = static_cast<Face>(direction);
                other_face |= other != wall.face && outside_wall(other, end, grid, eps);
            }
        if (wall.reflects_electrons)
            other_face |= outside_wall(Face::CYLINDER, end, grid, eps);
        if (!other_face)
            return &wall;
    }
    return nullptr;
}

__device__ bool reflects(const ResidentWall& wall, bool electron, double mass, const Vector3R& point,
                         const Vector3R& velocity, const ResidentGrid& grid) {
    const double x = point[0] - grid.reflection_center[0];
    const double y = point[1] - grid.reflection_center[1];
    return wall.reflects_electrons && electron && x * x + y * y <= wall.radius * wall.radius &&
           0.5 * mass * velocity[2] * velocity[2] <= wall.energy_threshold;
}

struct CylinderFieldNodes {
    const unsigned char* inside;
    Vector3I size;

    BEREN_HOST_DEVICE bool operator()(int i, int j) const {
        i += GHOST_CELLS;
        j += GHOST_CELLS;
        return i >= 0 && i < size[0] && j >= 0 && j < size[1] && inside[i * size[1] + j] != 0;
    }
};

struct WallTransport {
    const ResidentWall* walls;
    const unsigned char* cylinder_nodes;
    int count;
    unsigned mask;
    bool electron;
    bool follow_path;
    double mass;
};

// The physical legs are accumulated by exit face. The absorption tails
// share one field because their work belongs to the wall in the energy balance.
struct WallCurrent {
    double* fields = nullptr;
    unsigned mask = 0;
    int pitch = 0;
    int faces = 0;

    __device__ double* flight(int face) const {
        return fields + std::size_t(__popc(mask & ((1u << face) - 1))) * pitch;
    }

    __device__ double* tail() const { return fields + std::size_t(faces) * pitch; }
};

enum class WallOutcome { reflected, absorbed, removed };

// A path that ends outside the box: deposit its legs, mirror or drop the particle.
// The velocity flip of a reflected particle is left to the caller.
__device__ __noinline__ WallOutcome finish_wall_path(Vector3R& position, const Vector3R& velocity, const Vector3R& start,
                                        const Vector3R& trial, const ResidentGrid& grid, const Vector3I& periods,
                                        const WallTransport& transport, double macro_charge, double dt, double* current,
                                        int* error, int& face, WallCurrent wall_current) {
    const Vector3R wrapped = wrap(trial, grid, periods);
    Vector3R point = trial;
    const Face hit = transport.follow_path ? first_wall(start, trial, grid, transport.mask, point) : Face::UNAVAILABLE;
    const ResidentWall* wall = select_wall(transport.walls, transport.count, hit, wrapped, grid);
    face = wall != nullptr ? static_cast<int>(wall->face) : -1;
    const Vector3R& reflection_point = hit == Face::UNAVAILABLE ? wrapped : point;
    bool reflected =
        wall != nullptr && reflects(*wall, transport.electron, transport.mass, reflection_point, velocity, grid);
    Vector3R reflected_end = trial;
    position = wrapped;
    if (reflected) {
        const double plane = wall->face == Face::ZMIN ? grid.lower[2] : grid.upper[2];
        reflected_end[2] = 2.0 * plane - trial[2];
        position = wrap(reflected_end, grid, periods);
        // A particle can leave the box through a second face in the same step.
        // Mirroring one axis then leaves it outside another, and every gather or
        // assembly at such a position would index outside the field storage.
        reflected = inside_domain(position, grid);
    }
    if (current != nullptr) {
        const bool account = wall_current.fields != nullptr && hit != Face::UNAVAILABLE && !reflected;
        if (account)
            deposit_complete_path(start, point, grid, periods, macro_charge, dt, wall_current.flight(face), error);
        if (hit != Face::UNAVAILABLE && reflected) {
            deposit_complete_path(start, point, grid, periods, macro_charge, dt, current, error);
            deposit_complete_path(point, reflected_end, grid, periods, macro_charge, dt, current, error);
        } else if (hit == Face::CYLINDER) {
            const Vector3R tail = cylinder_absorption_end(point, grid.cylinder_center, normalized(point, grid),
                                                         grid.cell_size, 1.5,
                                                         CylinderFieldNodes{transport.cylinder_nodes, grid.size});
            deposit_complete_path(start, point, grid, periods, macro_charge, dt, current, error);
            deposit_complete_path(point, tail, grid, periods, macro_charge, dt, current, error);
            if (account)
                deposit_complete_path(point, tail, grid, periods, macro_charge, dt, wall_current.tail(), error);
        } else {
            Vector3R endpoint = point;
            if (hit != Face::UNAVAILABLE) {
                const int direction = static_cast<int>(hit);
                const int axis = direction / 2;
                endpoint[axis] += (direction % 2 == 0 ? -0.5 : 0.5) * grid.cell_size[axis];
            }
            deposit_complete_path(start, endpoint, grid, periods, macro_charge, dt, current, error);
            if (account) {
                // A planar wall deposits a single extended leg. Its transfer is
                // the difference between that current and the physical flight.
                deposit_complete_path(start, endpoint, grid, periods, macro_charge, dt, wall_current.tail(), error);
                deposit_complete_path(start, point, grid, periods, -macro_charge, dt, wall_current.tail(), error);
            }
        }
    }
    if (reflected)
        return WallOutcome::reflected;
    return wall != nullptr ? WallOutcome::absorbed : WallOutcome::removed;
}

struct DriftArguments {
    ResidentGrid grid;
    Vector3I periods;
    double drift;
    double dt;
    double macro_charge;
    double kinetic_scale;
    WallTransport transport;
    bool has_walls;
};

__device__ __noinline__ void deposit_first_leg_of_lost_particle(const Vector3R& middle, Vector3R velocity,
                                                                const DriftArguments& args, double* flight,
                                                                int* error) {
    const ResidentGrid& grid = args.grid;
    const Vector3R rewind = middle - args.drift * velocity;
    Vector3R start = wrap(rewind, grid, args.periods);
    Vector3R end = middle + (start - rewind);
    const double tolerance = 16.0 * DBL_EPSILON * fmax(1.0, grid.upper.abs_max());
    if (inside_domain(start, grid, -tolerance)) {
        deposit_complete_path(start, end, grid, args.periods, args.macro_charge, args.dt, flight, error);
        return;
    }
    const double plane = start[2] < grid.lower[2] ? grid.lower[2] : grid.upper[2];
    start[2] = 2.0 * plane - start[2];
    end[2] = 2.0 * plane - end[2];
    velocity[2] = -velocity[2];
    Vector3R hit;
    const Face face = first_wall(start, end, grid, args.transport.mask, hit);
    const ResidentWall* wall = select_wall(args.transport.walls, args.transport.count, face, end, grid);
    if (!inside_domain(start, grid, -tolerance) || face == Face::UNAVAILABLE || wall == nullptr ||
        !reflects(*wall, args.transport.electron, args.transport.mass, hit, velocity, grid)) {
        atomicExch(error, 4);
        return;
    }
    deposit_complete_path(start, hit, grid, args.periods, args.macro_charge, args.dt, flight, error);
    end[2] = 2.0 * plane - end[2];
    deposit_complete_path(hit, end, grid, args.periods, args.macro_charge, args.dt, flight, error);
}

__device__ Vector3R stored_velocity(ParticleView particles, int i, int scaled, const double* scale) {
    const Vector3R velocity = particles.velocity(i);
    return i < scaled ? *scale * velocity : velocity;
}

// Paths are binned by the first node of their four-node envelope. One warp reduces a whole
// bin by tensor-core products, so the nine (axis, plane) accumulators are flushed once per bin.
struct BinGrid {
    Vector3I size;
    int count;
};

__device__ int path_bin(const Vector3I& origin, const BinGrid& bins) {
    Vector3I bin;
    for (int axis = 0; axis < 3; ++axis) {
        bin[axis] = origin[axis] + GHOST_CELLS + 2;
        if (bin[axis] < 0 || bin[axis] >= bins.size[axis])
            return -1;
    }
    return (bin[0] * bins.size[1] + bin[1]) * bins.size[2] + bin[2];
}

// Bin of the path that ends at `end` after a drift by `drift` at `velocity`.
__device__ int path_bin_of(const Vector3R& end, const Vector3R& velocity, const DriftArguments& args,
                           const BinGrid& bins) {
    const Vector3R start = end - args.drift * velocity;
    Vector3I origin;
    if (!path_origin(normalized(start, args.grid), normalized(end, args.grid), origin))
        return -1;
    return path_bin(origin, bins);
}

// Drift every stored particle, settle its walls, and count its sort key.
// The sort recomputes the same drift, so only wall-resolved particles store a state here.
__global__ void classify_particles(ParticleView particles, int count, int scaled, const double* scale,
                                   const BEREN_CUDA_GRID_PARAMETER DriftArguments args, double* current, int* keys,
                                   int* counts, SpeciesTotals* totals, int* error, WallCurrent wall_current) {
    const int i = thread_index();
    if (i >= count)
        return;
    if (particles.removed(i)) {
        keys[i] = -1;
        return;
    }
    Vector3R velocity = stored_velocity(particles, i, scaled, scale);
    const Vector3R start = particles.position(i);
    const Vector3R trial = start + args.drift * velocity;
    Vector3R position = wrap(trial, args.grid, args.periods);
    int key = -1;
    if (!args.has_walls || inside_domain(position, args.grid)) {
        key = particle_key(linear_stencil(position, args.grid));
    } else {
        int face = -1;
        const WallOutcome outcome = finish_wall_path(position, velocity, start, trial, args.grid, args.periods,
                                                     args.transport, args.macro_charge, args.dt, current, error, face, wall_current);
        if (outcome == WallOutcome::reflected) {
            velocity[2] = -velocity[2];
            atomicAdd(&totals->reflected[face], 1);
            particles.store(i, position, velocity);
            key = particle_key(linear_stencil(position, args.grid)) | final_key;
        } else if (outcome == WallOutcome::absorbed) {
            atomicAdd(&totals->lost[face], 1);
            atomicAdd(&totals->lost_energy[face], args.kinetic_scale * velocity.squaredNorm());
        }
    }
    keys[i] = key;
    if (key >= 0)
        warp_reserve(counts, key & ~final_key);
}

// Move every particle to its sorted slot. Flags mark particles whose drift path is already deposited;
// the other paths are binned for the first half-step deposit when `path_keys` is given.
template <bool DirectCurrent>
__global__ void sort_particles(ParticleView from, ParticleView to, int count, int scaled, const double* scale,
                               const BEREN_CUDA_GRID_PARAMETER DriftArguments args, const int* keys, const int* offsets,
                               int* heads, PushSums* sums, BinGrid bins, int* path_keys,
                               int* path_counts, double* current, int* error) {
    const int i = thread_index();
    PushSums contribution{};
    int path_key = -1;
    if (i < count && keys[i] >= 0) {
        const int key = keys[i] & ~final_key;
        const bool final = (keys[i] & final_key) != 0;
        const int slot = offsets[key] + warp_reserve(heads, key);
        Vector3R position = from.position(i);
        Vector3R velocity = from.velocity(i);
        if (!final) {
            if (i < scaled)
                velocity = *scale * velocity;
            position = wrap(position + args.drift * velocity, args.grid, args.periods);
        }
        to.store(slot, position, velocity);
        if (sums != nullptr)
            for (int axis = 0; axis < 3; ++axis)
                contribution.components[axis] = args.kinetic_scale * velocity[axis] * velocity[axis];
        if constexpr (DirectCurrent) {
            if (!final)
                deposit_complete_path(position - args.drift * velocity, position, args.grid, args.periods, args.macro_charge,
                             args.dt, current, error);
        } else if (path_keys != nullptr) {
            path_key = final ? -1 : path_bin_of(position, velocity, args, bins);
            path_keys[slot] = path_key;
            if (!final && path_key < 0)
                deposit_complete_path(position - args.drift * velocity, position, args.grid, args.periods,
                                      args.macro_charge, args.dt, current, error);
        }
    }
    if (path_key >= 0)
        warp_reserve(path_counts, path_key);
    if (sums != nullptr)
        add_push_sums<threads>(contribution, sums);
}

// Keep the SoA slots stable between physical reorders and sort only their indices.
// This path is used for charged, periodic species, which have no removed slots.
__global__ void drift_indexed_particles(ParticleView particles, int count, int scaled, const double* scale,
                                        const BEREN_CUDA_GRID_PARAMETER DriftArguments args, BinGrid bins,
                                        int* keys, int* counts, int* path_keys, int* path_counts, double* current, int* error) {
    const int i = thread_index();
    if (i >= count)
        return;
    const Vector3R velocity = stored_velocity(particles, i, scaled, scale);
    const Vector3R position = wrap(particles.position(i) + args.drift * velocity, args.grid, args.periods);
    const int key = particle_key(linear_stencil(position, args.grid));
    // Positions always advance, and appended particles already have their physical velocity.
    for (int axis = 0; axis < 3; ++axis) {
        particles.data[axis * particles.pitch + i] = position[axis];
        if (i < scaled)
            particles.data[(axis + 3) * particles.pitch + i] = velocity[axis];
    }
    keys[i] = key;
    warp_reserve(counts, key);
    const int bin = path_bin_of(position, velocity, args, bins);
    path_keys[i] = bin;
    if (bin >= 0)
        warp_reserve(path_counts, bin);
    else
        deposit_complete_path(position - args.drift * velocity, position, args.grid, args.periods, args.macro_charge,
                              args.dt, current, error);
}

__global__ void order_particles(int count, const int* keys, const int* offsets, int* heads, int* order) {
    const int i = thread_index();
    if (i < count) {
        const int key = keys[i];
        order[offsets[key] + warp_reserve(heads, key)] = i;
    }
}

struct PushArguments {
    const double* electric;
    const double* magnetic;
    double dt_qm;
    PushSums* sums;
    SpeciesTotals* totals;
    WallCurrent wall_current;
};

// Second half-step: advance the velocity at the sorted position, drift, and bin the path.
// Paths that reach a wall are deposited here; the rest wait for their bin.
template <bool Commit, bool DirectCurrent>
__global__ void push_particles(ParticleView particles, ParticleView destination, const int* stored,
                               const BEREN_CUDA_GRID_PARAMETER DriftArguments args, PushArguments push, BinGrid bins,
                               int* keys, int* counts, double* current, int* error) {
    const int i = thread_index();
    PushSums sums{};
    int key = -1;
    if (i < *stored) {
        const ResidentGrid& grid = args.grid;
        Vector3R position = particles.position(i);
        // The ECSIM-Corr force: the weights of the short-path Esirkepov current.
        const Vector3R coord = normalized(position, grid);
        const Vector3I origin = cell_origin(coord);
        const PointStencil stencil = linear_stencil(coord, origin, grid.strides);
        const Vector3R e =
            gather_compatible_electric(push.electric, stencil, quadratic_across(coord, origin), grid.strides);
        const Vector3R b = gather<true>(push.magnetic, stencil, grid.strides);
        const Vector3R velocity = particles.velocity(i);
        Vector3R next = borisPusher::updated_velocity(velocity, push.dt_qm, e, b);
        if constexpr (Commit) {
            sums.power = 0.5 * args.macro_charge * (velocity + next).dot(e);
            sums.kinetic = args.kinetic_scale * next.squaredNorm();
        }
        const Vector3R start = position;
        const Vector3R end = position + args.drift * next;
        position = wrap(end, grid, args.periods);
        if (args.has_walls && !inside_domain(position, grid)) {
            int face = -1;
            const WallOutcome outcome = finish_wall_path(position, next, start, end, grid, args.periods, args.transport,
                                                         args.macro_charge, args.dt, current, error, face, push.wall_current);
            if constexpr (Commit) {
                if (outcome == WallOutcome::reflected) {
                    next[2] = -next[2];
                    atomicAdd(&push.totals->reflected[face], 1);
                    destination.store(i, position, next);
                    for (int axis = 0; axis < 3; ++axis)
                        sums.components[axis] = args.kinetic_scale * next[axis] * next[axis];
                } else {
                    if (outcome == WallOutcome::absorbed) {
                        // Count the energy of a lost particle after the velocity correction.
                        atomicAdd(&push.totals->lost[face], 1);
                        atomicAdd(&push.totals->late_lost_energy[face], sums.kinetic);
                        if (push.wall_current.fields != nullptr) {
                            const double before = args.kinetic_scale * velocity.squaredNorm();
                            atomicAdd(&push.totals->lost_predictor_work[face], sums.kinetic - before);
                            deposit_first_leg_of_lost_particle(start, velocity, args, push.wall_current.flight(face),
                                                               error);
                        }
                    }
                    atomicAdd(&push.totals->late_lost, 1);
                    destination.remove(i);
                }
            }
        } else {
            if constexpr (Commit || !DirectCurrent)
                destination.store(i, position, next);
            if constexpr (DirectCurrent)
                deposit_complete_path(position - args.drift * next, position, grid, args.periods, args.macro_charge, args.dt,
                             current, error);
            else {
                key = path_bin_of(position, next, args, bins);
                if (key < 0)
                    deposit_complete_path(position - args.drift * next, position, grid, args.periods, args.macro_charge,
                                          args.dt, current, error);
            }
            if constexpr (Commit)
                for (int axis = 0; axis < 3; ++axis)
                    sums.components[axis] = args.kinetic_scale * next[axis] * next[axis];
        }
        if constexpr (!DirectCurrent)
            keys[i] = key;
    }
    if constexpr (!DirectCurrent)
        if (key >= 0)
            warp_reserve(counts, key);
    if constexpr (Commit)
        add_push_sums<threads>(sums, push.sums);
}

// Cell-grouped second half-step: caches the cell's 4^3 electric and 3^3 magnetic
// patches in shared memory once per cell block, avoiding per-particle global field loads.
template <bool Commit, bool DirectCurrent>
__global__ void __launch_bounds__(threads, 4)
    push_particles_cells(ParticleView particles, ParticleView destination, const int* offsets,
                         const BEREN_CUDA_GRID_PARAMETER DriftArguments args, PushArguments push, BinGrid bins,
                         int* keys, int* counts, double* current, int* error) {
    const int cell = blockIdx.x;
    const int begin = offsets[cell * support_groups], end = offsets[(cell + 1) * support_groups];
    if (begin == end)
        return;
    const ResidentGrid& grid = args.grid;
    const int cx = (cell * components / grid.strides[0]) % grid.size[0];
    const int cy = (cell * components / grid.strides[1]) % grid.size[1];
    const int cz = (cell * components / grid.strides[2]) % grid.size[2];

    constexpr int e_side = 4;
    constexpr int e_entries = e_side * e_side * e_side * components;
    constexpr int b_side = 3;
    constexpr int b_entries = b_side * b_side * b_side * components;
    __shared__ double s_electric[e_entries];
    __shared__ double s_magnetic[b_entries];
    for (int n = threadIdx.x; n < e_entries; n += threads) {
        const int node = n / components, comp = n % components;
        const int gx = cx + node / (e_side * e_side) - 1;
        const int gy = cy + (node / e_side) % e_side - 1;
        const int gz = cz + node % e_side - 1;
        const bool stored =
            gx >= 0 && gx < grid.size[0] && gy >= 0 && gy < grid.size[1] && gz >= 0 && gz < grid.size[2];
        s_electric[n] = stored
                            ? __ldg(push.electric + gx * grid.strides[0] + gy * grid.strides[1] + gz * grid.strides[2] +
                                    comp)
                            : 0.0;
    }
    if (threadIdx.x < b_entries) {
        const int node = threadIdx.x / components, comp = threadIdx.x % components;
        const int gx = cx + node / (b_side * b_side) - 1;
        const int gy = cy + (node / b_side) % b_side - 1;
        const int gz = cz + node % b_side - 1;
        const bool stored =
            gx >= 0 && gx < grid.size[0] && gy >= 0 && gy < grid.size[1] && gz >= 0 && gz < grid.size[2];
        s_magnetic[threadIdx.x] =
            stored ? __ldg(push.magnetic + gx * grid.strides[0] + gy * grid.strides[1] + gz * grid.strides[2] + comp)
                   : 0.0;
    }
    __syncthreads();

    const Vector3I e_strides(e_side * e_side * components, e_side * components, static_cast<int>(components));
    const Vector3I b_strides(b_side * b_side * components, b_side * components, static_cast<int>(components));
    constexpr int e_base = ((1 * e_side + 1) * e_side + 1) * components;
    constexpr int b_base = ((1 * b_side + 1) * b_side + 1) * components;

    PushSums sums{};
    for (int base = begin; base < end; base += threads) {
        const int i = base + threadIdx.x;
        int key = -1;
        if (i < end) {
            Vector3R position = particles.position(i);
            const Vector3R coord = normalized(position, grid);
            const Vector3I origin = cell_origin(coord);
            PointStencil stencil_e = linear_stencil(coord, origin, e_strides);
            stencil_e.base = e_base;
            PointStencil stencil_b = stencil_e;
            stencil_b.base = b_base;
            const Vector3R e =
                gather_compatible_electric(s_electric, stencil_e, quadratic_across(coord, origin), e_strides);
            const Vector3R b = gather<true>(s_magnetic, stencil_b, b_strides);
            const Vector3R velocity = particles.velocity(i);
            Vector3R next = borisPusher::updated_velocity(velocity, push.dt_qm, e, b);
            double particle_kinetic = 0.0;
            if constexpr (Commit) {
                sums.power += 0.5 * args.macro_charge * (velocity + next).dot(e);
                particle_kinetic = args.kinetic_scale * next.squaredNorm();
                sums.kinetic += particle_kinetic;
            }
            const Vector3R start = position;
            const Vector3R end_pos = position + args.drift * next;
            position = wrap(end_pos, grid, args.periods);
            if (args.has_walls && !inside_domain(position, grid)) {
                int face = -1;
                const WallOutcome outcome = finish_wall_path(position, next, start, end_pos, grid, args.periods,
                                                             args.transport, args.macro_charge, args.dt, current, error,
                                                             face, push.wall_current);
                if constexpr (Commit) {
                    if (outcome == WallOutcome::reflected) {
                        next[2] = -next[2];
                        atomicAdd(&push.totals->reflected[face], 1);
                        destination.store(i, position, next);
                        for (int axis = 0; axis < 3; ++axis)
                            sums.components[axis] += args.kinetic_scale * next[axis] * next[axis];
                    } else {
                        if (outcome == WallOutcome::absorbed) {
                            atomicAdd(&push.totals->lost[face], 1);
                            atomicAdd(&push.totals->late_lost_energy[face], particle_kinetic);
                            if (push.wall_current.fields != nullptr) {
                                const double before = args.kinetic_scale * velocity.squaredNorm();
                                atomicAdd(&push.totals->lost_predictor_work[face], particle_kinetic - before);
                                deposit_first_leg_of_lost_particle(start, velocity, args,
                                                                   push.wall_current.flight(face), error);
                            }
                        }
                        atomicAdd(&push.totals->late_lost, 1);
                        destination.remove(i);
                    }
                }
            } else {
                if constexpr (Commit || !DirectCurrent)
                    destination.store(i, position, next);
                if constexpr (DirectCurrent)
                    deposit_complete_path(position - args.drift * next, position, grid, args.periods, args.macro_charge,
                                          args.dt, current, error);
                else {
                    key = path_bin_of(position, next, args, bins);
                    if (key < 0)
                        deposit_complete_path(position - args.drift * next, position, grid, args.periods,
                                              args.macro_charge, args.dt, current, error);
                }
                if constexpr (Commit)
                    for (int axis = 0; axis < 3; ++axis)
                        sums.components[axis] += args.kinetic_scale * next[axis] * next[axis];
            }
            if constexpr (!DirectCurrent)
                keys[i] = key;
        }
        if constexpr (!DirectCurrent)
            if (key >= 0)
                warp_reserve(counts, key);
    }
    if constexpr (Commit)
        add_push_sums<threads>(sums, push.sums);
}

__global__ void order_paths(const int* stored, const int* keys, const int* offsets, int* heads, int* order) {
    const int i = thread_index();
    if (i < *stored && keys[i] >= 0)
        order[offsets[keys[i]] + warp_reserve(heads, keys[i])] = i;
}

struct PathStage {
    double before[components][path_nodes][stage_pitch];
    double after[components][path_nodes][stage_pitch];
    double longitudinal[components][path_planes][stage_pitch];
};

struct PathTile {
    PathStage stage[tile_warps];
    double brick[components * brick_nodes];
};

// The floor used by path_origin selects this bin precisely when min + 1/2
// lies in [origin + 1, origin + 2). The far endpoint must fit its envelope.
__device__ bool path_fits_bin(const Vector3R& start, const Vector3R& end, const Vector3I& origin) {
    bool fits = true;
#pragma unroll
    for (int axis = 0; axis < components; ++axis) {
        const double lower = fmin(start[axis], end[axis]) + 0.5;
        fits &= lower >= double(origin[axis]) + 1.0 && lower < double(origin[axis]) + 2.0 &&
                fmax(start[axis], end[axis]) <= double(origin[axis]) + 2.5;
    }
    return fits;
}

// A fitting endpoint touches only three consecutive quadratic nodes in this
// four-node envelope. Compute the center and the two side weights once.
__device__ void quadratic_path_weights(double coordinate, int origin, double (&weights)[path_nodes]) {
    const bool upper = coordinate >= double(origin) + 1.5;
    const double d = coordinate - (double(origin) + (upper ? 2.0 : 1.0));
    const double a = d - 0.5, b = d + 0.5;
    const double left = 0.5 * (a * a), center = 0.75 - d * d, right = 0.5 * (b * b);
    weights[0] = upper ? 0.0 : left;
    weights[1] = upper ? left : center;
    weights[2] = upper ? center : right;
    weights[3] = upper ? right : 0.0;
}

__device__ int brick_index(int component, int x, int y, int z) {
    return ((component * brick_side + x) * brick_side + y) * brick_depth + z;
}

__device__ void stage_path(PathStage& stage, int q, const Vector3I& origin, const Vector3R& a, const Vector3R& b,
                           const Vector3R& scale) {
#pragma unroll
    for (int axis = 0; axis < 3; ++axis) {
        double before[path_nodes], after[path_nodes];
        quadratic_path_weights(a[axis], origin[axis], before);
        quadratic_path_weights(b[axis], origin[axis], after);
        double prefix = 0.0;
#pragma unroll
        for (int n = 0; n < path_nodes; ++n) {
            const double wa = before[n];
            const double wb = after[n];
            stage.before[axis][n][q] = wa;
            stage.after[axis][n][q] = wb;
            if (n < path_planes) {
                prefix -= scale[axis] * (wb - wa);
                stage.longitudinal[axis][n][q] = prefix;
            }
        }
    }
}

struct PathRejects {
    int* count;
    int* particles;
};

// The bins of a tile run along z; each block owns a brick of their envelopes and every warp
// reduces whole bins. The two diagonal 4x4 blocks of every 8x8 product hold the two
// transverse terms of the Esirkepov current.
__global__ void __launch_bounds__(tile_threads, 4)
    deposit_bins(ParticleView particles, const int* order, const int* offsets,
                 const BEREN_CUDA_GRID_PARAMETER DriftArguments args, BinGrid bins, double* current,
                 PathRejects rejects) {
    extern __shared__ __align__(16) unsigned char shared[];
    PathTile& tile = *reinterpret_cast<PathTile*>(shared);
    const ResidentGrid& grid = args.grid;
    const Vector3I first_bin(blockIdx.z, blockIdx.y, blockIdx.x * tile_cells);
    const int depth = min(tile_cells, bins.size[2] - first_bin[2]);
    const int first_index = (first_bin[0] * bins.size[1] + first_bin[1]) * bins.size[2] + first_bin[2];
    if (offsets[first_index] == offsets[first_index + depth])
        return;
    for (int entry = threadIdx.x; entry < components * brick_nodes; entry += tile_threads) tile.brick[entry] = 0.0;
    __syncthreads();
    Vector3I brick_origin;
    for (int axis = 0; axis < 3; ++axis) brick_origin[axis] = first_bin[axis] - GHOST_CELLS - 2;
    const int warp = threadIdx.x / warp_size, lane = threadIdx.x % warp_size;
    const int packed_node = lane / mma_particles, node = packed_node % path_nodes, k = lane % mma_particles;
    const bool first_term = packed_node < path_nodes;
    PathStage& stage = tile.stage[warp];
    const Vector3R scale = args.macro_charge / (6.0 * args.dt) * grid.cell_size;
    for (int z = warp; z < depth; z += tile_warps) {
        const int first = offsets[first_index + z], last = offsets[first_index + z + 1];
        if (first == last)
            continue;
        const Vector3I origin(brick_origin[0], brick_origin[1], brick_origin[2] + z);
        MmaAccumulator planes[components][path_planes];
        for (int chunk = first; chunk < last; chunk += warp_size) {
            const int staged = min(warp_size, last - chunk);
            bool own = false;
            if (lane < staged) {
                const int p = order[chunk + lane];
                const Vector3R end = particles.position(p);
                const Vector3R start = end - args.drift * particles.velocity(p);
                const Vector3R a = normalized(start, grid), b = normalized(end, grid);
                own = path_fits_bin(a, b, origin);
                if (own)
                    stage_path(stage, lane, origin, a, b, scale);
                else
                    rejects.particles[atomicAdd(rejects.count, 1)] = p;
            }
            const unsigned owned = __ballot_sync(full_mask, own);
            __syncwarp();
            for (int base = 0; base < staged; base += mma_particles) {
                const int p = base + k;
                const bool valid = ((owned >> p) & 1u) != 0;
#pragma unroll
                for (int axis = 0; axis < components; ++axis) {
                    const int t0 = (axis + 1) % components, t1 = (axis + 2) % components;
                    const double left = first_term ? stage.after[t0][node][p] : stage.before[t0][node][p];
                    const double ra = stage.before[t1][node][p], rb = stage.after[t1][node][p];
                    const double right = valid ? (first_term ? 2.0 * rb + ra : 2.0 * ra + rb) : 0.0;
#pragma unroll
                    for (int m = 0; m < path_planes; ++m)
                        planes[axis][m].add(valid ? stage.longitudinal[axis][m][p] * left : 0.0, right);
                }
            }
            __syncwarp();
        }
        constexpr int partner = path_nodes * mma_particles + path_nodes / 2;
        const int i = lane / mma_particles, j = 2 * k;
#pragma unroll
        for (int axis = 0; axis < components; ++axis) {
            const int t0 = (axis + 1) % components, t1 = (axis + 2) % components;
#pragma unroll
            for (int m = 0; m < path_planes; ++m) {
                const double first_value =
                    planes[axis][m].first + __shfl_xor_sync(full_mask, planes[axis][m].first, partner);
                const double second_value =
                    planes[axis][m].second + __shfl_xor_sync(full_mask, planes[axis][m].second, partner);
                if (i < path_nodes && j < path_nodes) {
                    int local[3] = {0, 0, z};
                    local[axis] += m;
                    local[t0] += i;
                    local[t1] += j;
                    const int index = brick_index(axis, local[0], local[1], local[2]);
                    const int step = t1 == 2 ? 1 : (t1 == 1 ? brick_depth : brick_depth * brick_side);
                    // Neighboring bins of the tile share nodes.
                    atomicAdd(tile.brick + index, first_value);
                    atomicAdd(tile.brick + index + step, second_value);
                }
            }
        }
    }
    __syncthreads();
    for (int entry = threadIdx.x; entry < components * brick_nodes; entry += tile_threads) {
        const double value = tile.brick[entry];
        if (value == 0.0)
            continue;
        const int z = entry % brick_depth, y = entry / brick_depth % brick_side,
                  x = entry / (brick_depth * brick_side) % brick_side, component = entry / brick_nodes;
        const Vector3I local(x, y, z);
        int index = component;
        bool stored = true;
        for (int axis = 0; axis < 3; ++axis) {
            const int point = period_index(brick_origin[axis] + local[axis], args.periods[axis]);
            stored &= point >= 0 && point < grid.size[axis];
            index += point * grid.strides[axis];
        }
        if (stored)
            atomicAdd(current + index, value);
    }
}

// A mismatch is unusual because classification and deposit reconstruct the same path.
__global__ void deposit_rejected_paths(ParticleView particles, const BEREN_CUDA_GRID_PARAMETER DriftArguments args,
                                       PathRejects rejects, double* current, int* error) {
    const int count = *rejects.count;
    for (int index = thread_index(); index < count; index += blockDim.x * gridDim.x) {
        const int p = rejects.particles[index];
        const Vector3R end = particles.position(p);
        const Vector3R start = end - args.drift * particles.velocity(p);
        deposit_complete_path(start, end, args.grid, args.periods, args.macro_charge, args.dt, current, error);
    }
}

// ECSIM: push at the stored position and deposit the point current of the new velocity.
__global__ void push_point_current(ParticleView particles, const int* stored, ResidentGrid grid, double dt_qm,
                                   double macro_charge, double kinetic_scale, const double* electric,
                                   const double* magnetic, const int* storage_owner, double* current, PushSums* sums) {
    const int i = thread_index();
    PushSums contribution{};
    if (i < *stored) {
        const Vector3R position = particles.position(i);
        const PointStencil stencil = linear_stencil(position, grid);
        Vector3R velocity = particles.velocity(i);
        if (electric != nullptr) {
            velocity = borisPusher::updated_velocity(velocity, dt_qm, gather<false>(electric, stencil, grid.strides),
                                                     gather<true>(magnetic, stencil, grid.strides));
            particles.store(i, position, velocity);
        }
        for (int axis = 0; axis < 3; ++axis)
            contribution.components[axis] = kinetic_scale * velocity[axis] * velocity[axis];
        if (current != nullptr) {
            const Vector3R moment = macro_charge * velocity;
            for (int component = 0; component < 3; ++component)
                for (int node = 0; node < response_nodes; ++node) {
                    double weight;
                    const int index = point_node<false>(stencil, grid.strides, component, node, weight);
                    if (weight != 0.0)
                        atomicAdd(current + storage_owner[index], weight * moment[component]);
                }
        }
    }
    add_push_sums<threads>(contribution, sums);
}

// SimulationEcsimCorr::deposit_compatible_point_current: the particles at x^{n+1/2}, v^n are
// pushed by E' with the compatible force (not stored) and deposit q mpw (v^n + v')/2 with the
// weights of that force, half-shifted linear along each component and quadratic across it.
// The current condition masks the deposit before the periodic owner fold, as on the host.
__global__ void deposit_quadratic_point_current(ParticleView particles, const int* stored, ResidentGrid grid,
                                                double dt_qm, double macro_charge, const double* electric,
                                                const double* magnetic, const int* storage_owner,
                                                const double* current_scale, double* current) {
    // Particles are sorted by cell and support octant, so a warp nearly always shares the
    // nodes of its first particle: the warp then sums each node before one atomic.
    constexpr unsigned full = 0xffffffffu;
    const int i = thread_index();
    const bool active = i < *stored;
    PointStencil stencil{};
    QuadraticAcross across{};
    Vector3R value(0.0, 0.0, 0.0);
    long long key = -1;
    if (active) {
        const Vector3R coord = normalized(particles.position(i), grid);
        const Vector3I origin = cell_origin(coord);
        stencil = linear_stencil(coord, origin, grid.strides);
        across = quadratic_across(coord, origin);
        const Vector3R velocity = particles.velocity(i);
        const Vector3R next = borisPusher::updated_velocity(
            velocity, dt_qm, gather_compatible_electric(electric, stencil, across, grid.strides),
            gather<true>(magnetic, stencil, grid.strides));
        value = (0.5 * macro_charge) * (velocity + next);
        key = 64LL * stencil.base;
        for (int axis = 0; axis < 3; ++axis)
            key += (stencil.shifted_origin_offset[axis] + 1) << axis | (across.origin_offset[axis] + 1) << (axis + 3);
    }
    const long long leader = __shfl_sync(full, key, 0);
    const bool uniform = __all_sync(full, !active || key == leader);
    const bool lane_zero = (threadIdx.x % warp_size) == 0;
    if (uniform && leader < 0)
        return;
#pragma unroll
    for (int component = 0; component < 3; ++component) {
        const int a = (component + 1) % 3;
        const int b = (component + 2) % 3;
        const int first = stencil.base + component +
                          stencil.shifted_origin_offset[component] * grid.strides[component] +
                          across.origin_offset[a] * grid.strides[a] + across.origin_offset[b] * grid.strides[b];
#pragma unroll
        for (int along = 0; along < 2; ++along)
#pragma unroll
            for (int j = 0; j < 3; ++j)
#pragma unroll
                for (int k = 0; k < 3; ++k) {
                    double contribution = stencil.weights[1][component][along] * across.weights[a][j] *
                                          across.weights[b][k] * value[component];
                    if (uniform) {
#pragma unroll
                        for (int offset = warp_size / 2; offset > 0; offset /= 2)
                            contribution += __shfl_xor_sync(full, contribution, offset);
                        if (!lane_zero)
                            continue;
                    } else if (!active) {
                        continue;
                    }
                    const int index = first + along * grid.strides[component] + j * grid.strides[a] + k * grid.strides[b];
                    const double scaled = current_scale[index] * contribution;
                    if (scaled != 0.0)
                        atomicAdd(current + storage_owner[index], scaled);
                }
    }
}

// The same current, one block per cell. Each block caches the cell's 4^3 electric and
// 3^3 magnetic patches in shared memory; four warps process the eight support octants in
// parallel without intra-octant barriers, using FP64 tensor cores (dmma.m8n8k4) for each
// component's 6x3 outer product (2 along x 3 across_a) x (3 across_b).
constexpr int quadratic_side = 4;
constexpr int quadratic_warps = 4;
constexpr int quadratic_cell_threads = quadratic_warps * warp_size;
constexpr int quadratic_electric_entries = quadratic_side * quadratic_side * quadratic_side * components;
constexpr int quadratic_magnetic_side = 3;
constexpr int quadratic_magnetic_entries =
    quadratic_magnetic_side * quadratic_magnetic_side * quadratic_magnetic_side * components;

struct QuadraticWarpStage {
    double val_along[components][2][stage_pitch];
    double across[components][3][stage_pitch];
};

__device__ int quadratic_node(const int first[2][components], int component, int entry) {
    const int a = (component + 1) % components, b = (component + 2) % components;
    int node[components];
    node[component] = first[0][component] + entry / 9;
    node[a] = first[1][a] + (entry / 3) % 3;
    node[b] = first[1][b] + entry % 3;
    return ((node[0] * quadratic_side + node[1]) * quadratic_side + node[2]) * components + component;
}

__global__ void __launch_bounds__(quadratic_cell_threads, 4)
    deposit_quadratic_cells(ParticleView particles, const int* offsets, ResidentGrid grid, double dt_qm,
                            double macro_charge, const double* __restrict__ electric,
                            const double* __restrict__ magnetic, const int* storage_owner,
                            const double* current_scale, double* current) {
    const int cell = blockIdx.x;
    if (offsets[cell * support_groups] == offsets[(cell + 1) * support_groups])
        return;
    const int cx = (cell * components / grid.strides[0]) % grid.size[0];
    const int cy = (cell * components / grid.strides[1]) % grid.size[1];
    const int cz = (cell * components / grid.strides[2]) % grid.size[2];

    __shared__ double s_electric[quadratic_electric_entries];
    __shared__ double s_magnetic[quadratic_magnetic_entries];
    __shared__ double block_current[quadratic_electric_entries];
    __shared__ QuadraticWarpStage warp_stages[quadratic_warps];

    for (int n = threadIdx.x; n < quadratic_electric_entries; n += quadratic_cell_threads) {
        block_current[n] = 0.0;
        const int node = n / components, comp = n % components;
        const int gx = cx + node / (quadratic_side * quadratic_side) - 1;
        const int gy = cy + (node / quadratic_side) % quadratic_side - 1;
        const int gz = cz + node % quadratic_side - 1;
        const bool stored =
            gx >= 0 && gx < grid.size[0] && gy >= 0 && gy < grid.size[1] && gz >= 0 && gz < grid.size[2];
        s_electric[n] =
            stored ? __ldg(electric + gx * grid.strides[0] + gy * grid.strides[1] + gz * grid.strides[2] + comp) : 0.0;
    }
    if (threadIdx.x < quadratic_magnetic_entries) {
        const int node = threadIdx.x / components, comp = threadIdx.x % components;
        const int gx = cx + node / (quadratic_magnetic_side * quadratic_magnetic_side) - 1;
        const int gy = cy + (node / quadratic_magnetic_side) % quadratic_magnetic_side - 1;
        const int gz = cz + node % quadratic_magnetic_side - 1;
        const bool stored =
            gx >= 0 && gx < grid.size[0] && gy >= 0 && gy < grid.size[1] && gz >= 0 && gz < grid.size[2];
        s_magnetic[threadIdx.x] =
            stored ? __ldg(magnetic + gx * grid.strides[0] + gy * grid.strides[1] + gz * grid.strides[2] + comp) : 0.0;
    }
    __syncthreads();

    const Vector3I e_strides(quadratic_side * quadratic_side * components, quadratic_side * components,
                             static_cast<int>(components));
    const Vector3I b_strides(quadratic_magnetic_side * quadratic_magnetic_side * components,
                             quadratic_magnetic_side * components, static_cast<int>(components));
    constexpr int e_base = ((1 * quadratic_side + 1) * quadratic_side + 1) * components;
    constexpr int b_base = ((1 * quadratic_magnetic_side + 1) * quadratic_magnetic_side + 1) * components;

    const int warp = threadIdx.x / warp_size, lane = threadIdx.x % warp_size;
    const int row = lane / mma_particles, k = lane % mma_particles;
    const int col0 = 2 * k;
    const int al_row = row / 3, j_row = row % 3;
    QuadraticWarpStage& stage = warp_stages[warp];

    for (int group = warp; group < support_groups; group += quadratic_warps) {
        const int begin = offsets[cell * support_groups + group], end = offsets[cell * support_groups + group + 1];
        if (begin == end)
            continue;
        const int group_first[components] = {(group >> 2) & 1, (group >> 1) & 1, group & 1};
        MmaAccumulator mma[components];
        for (int start = begin; start < end; start += warp_size) {
            const int count = min(warp_size, end - start);
            bool own = false;
            if (lane < count) {
                const int p = start + lane;
                const Vector3R coord = normalized(particles.position(p), grid);
                const Vector3I origin = cell_origin(coord);
                PointStencil stencil_e = linear_stencil(coord, origin, e_strides);
                stencil_e.base = e_base;
                PointStencil stencil_b = stencil_e;
                stencil_b.base = b_base;
                const QuadraticAcross across = quadratic_across(coord, origin);
                const Vector3R velocity = particles.velocity(p);
                const Vector3R next = borisPusher::updated_velocity(
                    velocity, dt_qm, gather_compatible_electric(s_electric, stencil_e, across, e_strides),
                    gather<true>(s_magnetic, stencil_b, b_strides));
                const Vector3R value = (0.5 * macro_charge) * (velocity + next);
                own = true;
#pragma unroll
                for (int axis = 0; axis < components; ++axis)
                    own &= stencil_e.shifted_origin_offset[axis] + 1 == group_first[axis] &&
                           across.origin_offset[axis] + 1 == group_first[axis];
                if (own) {
#pragma unroll
                    for (int axis = 0; axis < components; ++axis) {
                        stage.val_along[axis][0][lane] = value[axis] * stencil_e.weights[1][axis][0];
                        stage.val_along[axis][1][lane] = value[axis] * stencil_e.weights[1][axis][1];
#pragma unroll
                        for (int n = 0; n < 3; ++n) stage.across[axis][n][lane] = across.weights[axis][n];
                    }
                } else {
                    int first[2][components];
#pragma unroll
                    for (int axis = 0; axis < components; ++axis) {
                        first[0][axis] = stencil_e.shifted_origin_offset[axis] + 1;
                        first[1][axis] = across.origin_offset[axis] + 1;
                    }
                    for (int component = 0; component < components; ++component) {
                        const int a = (component + 1) % components, b = (component + 2) % components;
                        for (int e = 0; e < 18; ++e)
                            atomicAdd(&block_current[quadratic_node(first, component, e)],
                                      stencil_e.weights[1][component][e / 9] * across.weights[a][(e / 3) % 3] *
                                          across.weights[b][e % 3] * value[component]);
                    }
                }
            }
            const unsigned owned = __ballot_sync(full_mask, own);
            __syncwarp();
            for (int base = 0; base < count; base += mma_particles) {
                const int q = base + k;
                const bool valid = ((owned >> q) & 1u) != 0;
#pragma unroll
                for (int c = 0; c < components; ++c) {
                    const int a = (c + 1) % components, b = (c + 2) % components;
                    const double left =
                        (valid && row < 6) ? stage.val_along[c][al_row][q] * stage.across[a][j_row][q] : 0.0;
                    const double right = (valid && row < 3) ? stage.across[b][row][q] : 0.0;
                    mma[c].add(left, right);
                }
            }
            __syncwarp();
        }
        if (row < 6 && col0 < 3) {
#pragma unroll
            for (int c = 0; c < components; ++c) {
                const int a = (c + 1) % components, b = (c + 2) % components;
                int node[components];
                node[c] = group_first[c] + al_row;
                node[a] = group_first[a] + j_row;
                node[b] = group_first[b] + col0;
                const int idx0 =
                    ((node[0] * quadratic_side + node[1]) * quadratic_side + node[2]) * components + c;
                if (mma[c].first != 0.0)
                    atomicAdd(&block_current[idx0], mma[c].first);
                if (col0 + 1 < 3 && mma[c].second != 0.0) {
                    node[b] = group_first[b] + col0 + 1;
                    const int idx1 =
                        ((node[0] * quadratic_side + node[1]) * quadratic_side + node[2]) * components + c;
                    atomicAdd(&block_current[idx1], mma[c].second);
                }
            }
        }
    }
    __syncthreads();
    for (int n = threadIdx.x; n < quadratic_electric_entries; n += quadratic_cell_threads) {
        const double total = block_current[n];
        if (total == 0.0)
            continue;
        const int node = n / components;
        const int gx = cx + node / (quadratic_side * quadratic_side) - 1;
        const int gy = cy + (node / quadratic_side) % quadratic_side - 1;
        const int gz = cz + node % quadratic_side - 1;
        const int index = gx * grid.strides[0] + gy * grid.strides[1] + gz * grid.strides[2] + (n % components);
        const double scaled = current_scale[index] * total;
        if (scaled != 0.0)
            atomicAdd(current + storage_owner[index], scaled);
    }
}

constexpr int max_response_species = 4;

struct ResponseSpecies {
    ParticleView particles;
    const int* offsets;
    const int* order;
    double half_qmdt;
    double macro_charge;
};

struct ResponseSpeciesList {
    ResponseSpecies species[max_response_species];
    int count;
};

// Particles of one warp chunk: weight fractions, rotation and predicted current.
struct ResponseLane {
    double fraction[components][stage_pitch];
    double shifted[components][stage_pitch];
    double rotation[response_pairs][stage_pitch];
    double current[components][stage_pitch];
};

struct ResponseCell {
    ResponseLane lanes[response_warps];
    double matrix[cell_entries];
    double cell_current[cell_columns];
    int storage[cell_columns];
    int owners[cell_columns];
    int row_base[cell_columns];
    int row_slots[cell_columns];
    unsigned char cell_node[support_groups][components][response_nodes];
    signed char cell_slot[cell_entries];
};

// A Yee magnetic component uses two transverse half shifts. A three-node
// halo along each axis covers all eight octants of a storage cell.
constexpr int magnetic_cell_side = 3;
constexpr int magnetic_cell_entries = magnetic_cell_side * magnetic_cell_side * magnetic_cell_side * components;

template <bool Cached>
__device__ void stage_response(ResponseLane& stage, int q, const ResponseSpecies& species, int p,
                               const ResidentGrid& grid, const double* magnetic, double half_dt) {
    if (species.order != nullptr)
        p = species.order[p];
    const Vector3R position = species.particles.position(p);
    PointStencil stencil = linear_stencil(position, grid);
    Vector3I strides = grid.strides;
    if constexpr (Cached) {
        stencil.base = ind(1, 1, 1, 0, magnetic_cell_side, magnetic_cell_side, magnetic_cell_side, components);
        // Vector3I binds its arguments by reference: pass the constant as a value in device code.
        strides = {magnetic_cell_side * magnetic_cell_side * components, magnetic_cell_side * components,
                   static_cast<int>(components)};
    }
    const Vector3R field = species.half_qmdt * gather<true>(magnetic, stencil, strides);
    const double beta = species.macro_charge / (1.0 + field.squaredNorm());
    const Vector3R j = predicted_current(species.particles.velocity(p), field, beta);
    const double factor = half_dt * species.half_qmdt * beta;
#pragma unroll
    for (int component = 0; component < components; ++component) {
        stage.fraction[component][q] = stencil.weights[0][component][1];
        stage.shifted[component][q] = stencil.weights[1][component][1];
        stage.current[component][q] = j[component];
        const Vector3R column = response_column(component, field, factor);
#pragma unroll
        for (int r = 0; r < components; ++r) stage.rotation[r * components + component][q] = column[r];
    }
}

struct OctantResponse {
    MmaAccumulator products[response_pairs];
    double currents[components];
};

// Tensor-core products of all particles of one support octant of the cell. The lane
// (row, k) rebuilds the weight of node `row` for particle k from broadcast reads.
template <bool Cached>
__device__ void accumulate_octant(OctantResponse& result, ResponseLane& stage, const ResponseSpeciesList& list, int key,
                                  const ResidentGrid& grid, const double* magnetic, double half_dt) {
    const int lane = threadIdx.x % warp_size, row = lane / mma_particles, k = lane % mma_particles;
    const int bit[components] = {(row >> 2) & 1, (row >> 1) & 1, row & 1};
    for (int s = 0; s < list.count; ++s) {
        const ResponseSpecies& species = list.species[s];
        const int last = species.offsets[key + 1];
        for (int chunk = species.offsets[key]; chunk < last; chunk += warp_size) {
            const int staged = min(warp_size, last - chunk);
            if (lane < staged)
                stage_response<Cached>(stage, lane, species, chunk + lane, grid, magnetic, half_dt);
            __syncwarp();
            for (int base = 0; base < staged; base += mma_particles) {
                const int p = base + k;
                const bool valid = p < staged;
                double plain[components], half[components];
#pragma unroll
                for (int axis = 0; axis < components; ++axis) {
                    const double f = stage.fraction[axis][p], g = stage.shifted[axis][p];
                    plain[axis] = bit[axis] ? f : 1.0 - f;
                    half[axis] = bit[axis] ? g : 1.0 - g;
                }
                double weight[components];
#pragma unroll
                for (int a = 0; a < components; ++a) {
                    double w = 1.0;
#pragma unroll
                    for (int axis = 0; axis < components; ++axis) w *= axis == a ? half[axis] : plain[axis];
                    weight[a] = valid ? w : 0.0;
                }
#pragma unroll
                for (int a = 0; a < components; ++a) {
#pragma unroll
                    for (int b = 0; b < components; ++b)
                        result.products[a * components + b].add(
                            valid ? weight[a] * stage.rotation[a * components + b][p] : 0.0, weight[b]);
                    double contribution = valid ? weight[a] * stage.current[a][p] : 0.0;
                    contribution += __shfl_xor_sync(full_mask, contribution, 1);
                    contribution += __shfl_xor_sync(full_mask, contribution, 2);
                    result.currents[a] += contribution;
                }
            }
            __syncwarp();
        }
    }
}

__device__ void merge_octant(const OctantResponse& result, ResponseCell& cell_data, int group) {
    const int lane = threadIdx.x % warp_size, row = lane / mma_particles, k = lane % mma_particles;
#pragma unroll
    for (int a = 0; a < components; ++a) {
        const int cell_row = cell_data.cell_node[group][a][row];
        double* target = cell_data.matrix + cell_row * cell_columns;
#pragma unroll
        for (int b = 0; b < components; ++b) {
            target[cell_data.cell_node[group][b][2 * k]] += result.products[a * components + b].first;
            target[cell_data.cell_node[group][b][2 * k + 1]] += result.products[a * components + b].second;
        }
        if (k == 0)
            cell_data.cell_current[cell_row] += result.currents[a];
    }
}

// Response of all particles of one cell. Warp w reduces the support octants w and w + 4 of
// every species; the warps merge their octants into the cell block one after another.
template <bool Cached>
__global__ void __launch_bounds__(response_threads, 4)
    assemble_cells(const BEREN_CUDA_GRID_PARAMETER ResponseSpeciesList list,
                   const BEREN_CUDA_GRID_PARAMETER ResidentGrid grid, const double* magnetic, const int* unknown,
                   double half_dt, int sparse_limit, ResponseOutput output) {
    extern __shared__ __align__(16) unsigned char shared[];
    ResponseCell& cell_data = *reinterpret_cast<ResponseCell*>(shared);
    const int cell = blockIdx.x;
    int population = 0;
    for (int s = 0; s < list.count; ++s)
        population +=
            list.species[s].offsets[(cell + 1) * support_groups] - list.species[s].offsets[cell * support_groups];
    // Cells up to `sparse_limit` particles are left to assemble_sparse_cells.
    if (population == 0 || population <= sparse_limit)
        return;
    const ecsim_response::cuda::RegularPositions& positions = *output.positions;
    for (int entry = threadIdx.x; entry < cell_entries; entry += response_threads) {
        cell_data.matrix[entry] = 0.0;
        cell_data.cell_slot[entry] = positions.cell_slot[entry];
    }
    for (int entry = threadIdx.x; entry < support_groups * components * response_nodes; entry += response_threads)
        (&cell_data.cell_node[0][0][0])[entry] = (&positions.cell_node[0][0][0])[entry];
    if (threadIdx.x < cell_columns) {
        const int component = threadIdx.x / ecsim_response::cuda::nodes_per_component;
        const int node = threadIdx.x % ecsim_response::cuda::nodes_per_component;
        const Vector3I& offset = positions.cell_offset[component][node];
        Vector3I coordinate;
        for (int axis = 0; axis < components; ++axis)
            coordinate[axis] = (cell * components / grid.strides[axis]) % grid.size[axis] + offset[axis];
        const bool stored = coordinate[0] >= 0 && coordinate[0] < grid.size[0] && coordinate[1] >= 0 &&
                            coordinate[1] < grid.size[1] && coordinate[2] >= 0 && coordinate[2] < grid.size[2];
        const int point = stored ? coordinate.dot(grid.strides) + component : -1;
        const int owner = stored ? unknown[point] : -1;
        cell_data.cell_current[threadIdx.x] = 0.0;
        cell_data.storage[threadIdx.x] = point;
        cell_data.owners[threadIdx.x] = owner;
        cell_data.row_base[threadIdx.x] = owner >= 0 ? output.row_offsets[owner] : 0;
        cell_data.row_slots[threadIdx.x] = owner >= 0 ? output.slot_offsets[owner] : -1;
    }
    if constexpr (Cached) {
        double* cache = reinterpret_cast<double*>(shared + sizeof(ResponseCell));
        if (threadIdx.x < magnetic_cell_entries) {
            const Vector3I strides(magnetic_cell_side * magnetic_cell_side * components,
                                   magnetic_cell_side * components, components);
            Vector3I coordinate;
            for (int axis = 0; axis < components; ++axis)
                coordinate[axis] = (cell * components / grid.strides[axis]) % grid.size[axis] +
                                   (threadIdx.x / strides[axis]) % magnetic_cell_side - 1;
            const bool stored = coordinate[0] >= 0 && coordinate[0] < grid.size[0] && coordinate[1] >= 0 &&
                                coordinate[1] < grid.size[1] && coordinate[2] >= 0 && coordinate[2] < grid.size[2];
            cache[threadIdx.x] = stored ? magnetic[coordinate.dot(grid.strides) + threadIdx.x % components] : 0.0;
        }
        magnetic = cache;
    }
    __syncthreads();
    const int warp = threadIdx.x / warp_size;
    ResponseLane& stage = cell_data.lanes[warp];
    for (int group = warp; group < support_groups; group += response_warps) {
        OctantResponse result{};
        accumulate_octant<Cached>(result, stage, list, cell * support_groups + group, grid, magnetic, half_dt);
        for (int turn = 0; turn < response_warps; ++turn) {
            if (turn == warp)
                merge_octant(result, cell_data, group);
            __syncthreads();
        }
    }
    if (threadIdx.x < cell_columns && cell_data.storage[threadIdx.x] >= 0 && cell_data.cell_current[threadIdx.x] != 0.0)
        atomicAdd(output.current + cell_data.storage[threadIdx.x], cell_data.cell_current[threadIdx.x]);
    for (int entry = threadIdx.x; entry < cell_entries; entry += response_threads) {
        const double value = cell_data.matrix[entry];
        const int r = entry / cell_columns;
        const int canonical = cell_data.cell_slot[entry];
        if (value == 0.0 || cell_data.owners[r] < 0 || cell_data.owners[entry % cell_columns] < 0 || canonical < 0)
            continue;
        const int irregular = cell_data.row_slots[r];
        const int slot = irregular < 0 ? canonical : output.irregular_slots[irregular + canonical];
        if (slot < 0)
            atomicExch(output.error, 1);
        else if (output.stencil_rows != 0)
            output.add_stencil(cell_data.owners[r], canonical, value);
        else
            output.add(cell_data.row_base[r] + slot, value);
    }
}

struct SparseCell {
    ResponseLane stage;
    int storage[cell_columns];
    int owners[cell_columns];
    int row_slots[cell_columns];
};

// Response of a cell with few particles: one warp per cell, no block barriers.
__global__ void __launch_bounds__(response_threads)
    assemble_sparse_cells(const BEREN_CUDA_GRID_PARAMETER ResponseSpeciesList list,
                          const BEREN_CUDA_GRID_PARAMETER ResidentGrid grid, const double* magnetic, const int* unknown,
                          double half_dt, int cell_count, int sparse_limit, ResponseOutput output) {
    extern __shared__ __align__(16) unsigned char shared[];
    const int warp = threadIdx.x / warp_size, lane = threadIdx.x % warp_size;
    SparseCell& cell_data = reinterpret_cast<SparseCell*>(shared)[warp];
    const int cell = blockIdx.x * response_warps + warp;
    if (cell >= cell_count)
        return;
    int population = 0;
    for (int s = 0; s < list.count; ++s)
        population +=
            list.species[s].offsets[(cell + 1) * support_groups] - list.species[s].offsets[cell * support_groups];
    if (population == 0 || population > sparse_limit)
        return;
    const ecsim_response::cuda::RegularPositions& positions = *output.positions;
    for (int column = lane; column < cell_columns; column += warp_size) {
        const int component = column / ecsim_response::cuda::nodes_per_component;
        const Vector3I& offset = positions.cell_offset[component][column % ecsim_response::cuda::nodes_per_component];
        Vector3I coordinate;
        for (int axis = 0; axis < components; ++axis)
            coordinate[axis] = (cell * components / grid.strides[axis]) % grid.size[axis] + offset[axis];
        const bool stored = coordinate[0] >= 0 && coordinate[0] < grid.size[0] && coordinate[1] >= 0 &&
                            coordinate[1] < grid.size[1] && coordinate[2] >= 0 && coordinate[2] < grid.size[2];
        const int point = stored ? coordinate.dot(grid.strides) + component : -1;
        const int owner = stored ? unknown[point] : -1;
        cell_data.storage[column] = point;
        cell_data.owners[column] = owner;
        cell_data.row_slots[column] = owner >= 0 ? output.slot_offsets[owner] : -1;
    }
    __syncwarp();
    const int row = lane / mma_particles, k = lane % mma_particles;
    for (int group = 0; group < support_groups; ++group) {
        bool occupied = false;
        for (int s = 0; s < list.count; ++s)
            occupied |= list.species[s].offsets[cell * support_groups + group + 1] !=
                        list.species[s].offsets[cell * support_groups + group];
        if (!occupied)
            continue;
        OctantResponse result{};
        accumulate_octant<false>(result, cell_data.stage, list, cell * support_groups + group, grid, magnetic, half_dt);
#pragma unroll
        for (int a = 0; a < components; ++a) {
            const int cell_row = positions.cell_node[group][a][row];
            const int r = cell_data.owners[cell_row];
            if (k == 0 && cell_data.storage[cell_row] >= 0 && result.currents[a] != 0.0)
                atomicAdd(output.current + cell_data.storage[cell_row], result.currents[a]);
            if (r < 0)
                continue;
#pragma unroll
            for (int b = 0; b < components; ++b)
#pragma unroll
                for (int item = 0; item < 2; ++item) {
                    const int cell_col = positions.cell_node[group][b][2 * k + item];
                    const double value = item == 0 ? result.products[a * components + b].first
                                                   : result.products[a * components + b].second;
                    const int canonical = positions.cell_slot[cell_row * cell_columns + cell_col];
                    if (value == 0.0 || cell_data.owners[cell_col] < 0 || canonical < 0)
                        continue;
                    const int irregular = cell_data.row_slots[cell_row];
                    const int slot = irregular < 0 ? canonical : output.irregular_slots[irregular + canonical];
                    if (slot < 0)
                        atomicExch(output.error, 1);
                    else if (output.stencil_rows != 0)
                        output.add_stencil(r, canonical, value);
                    else
                        output.add(output.row_offsets[r] + slot, value);
                }
        }
    }
}

__global__ void combine(int count, double a, const double* x, double b, const double* y, double* out) {
    const int i = thread_index();
    if (i < count)
        out[i] = a * x[i] + b * y[i];
}

__global__ void apply_curl(int count, const BEREN_CUDA_GRID_PARAMETER YeeCurl curl, const double* input, double scale,
                           double* output) {
    const int i = thread_index();
    if (i < count)
        output[i] = scale * curl.apply(i, input);
}

struct StorageElectricCurl {
    YeeCurl curl;
    const double* electric;

    __device__ double operator()(int row) const { return curl.apply(row, electric); }
};

__global__ void apply_curl_pair(int count, YeeCurl curl_e, YeeCurl curl_b, const double* electric, double scale,
                                double* output) {
    const int row = thread_index();
    if (row < count)
        output[row] = scale * curl_b.apply_field(row, StorageElectricCurl{curl_e, electric});
}

__global__ void advance_magnetic(int count, const BEREN_CUDA_GRID_PARAMETER YeeCurl curl, const double* electric_sum,
                                 const double* magnetic, double half_dt, const double* scale, double* out) {
    const int i = thread_index();
    if (i < count)
        out[i] = scale[i] == 0.0 ? 0.0 : magnetic[i] - half_dt * curl.apply(i, electric_sum);
}

#undef BEREN_CUDA_GRID_PARAMETER

__global__ void damp_fields(int count, const double* damping, double* electric, double* magnetic, double* energy) {
    const int i = thread_index();
    if (i >= count || damping[i] == 1.0)
        return;
    const double factor = damping[i];
    const double electric_before = electric[i];
    const double magnetic_before = magnetic[i];
    electric[i] *= factor;
    magnetic[i] *= factor;
    atomicAdd(energy,
              0.5 * (1.0 - factor * factor) * (electric_before * electric_before + magnetic_before * magnetic_before));
}

__global__ void restrict_combination(int count, const int* owner, double a, const double* first, double b,
                                     const double* second, double* out) {
    const int row = thread_index();
    if (row < count) {
        const int index = owner[row];
        out[row] = a * first[index] + b * second[index];
    }
}

__global__ void restrict_field(int count, const int* owner, const double* storage, double* out) {
    const int i = thread_index();
    if (i < count)
        out[i] = storage[owner[i]];
}

__global__ void expand_energy_response(int count, const int* unknown, const double* response, double* out) {
    const int i = thread_index();
    if (i < count)
        out[i] = unknown[i] >= 0 ? response[unknown[i]] : 0.0;
}

__global__ void prolong_field(int count, const int* unknown, const double* compact, const double* fixed,
                              const double* scale, const double* offset, double* out) {
    const int i = thread_index();
    if (i < count) {
        const double value = unknown[i] >= 0 ? compact[unknown[i]] : fixed[i];
        out[i] = scale[i] == 0.0 ? offset[i] : value;
    }
}

// out += the compact correction on the unknown components; fixed ones keep their value.
__global__ void add_prolonged(int count, const int* unknown, const double* compact, const double* scale, double* out) {
    const int i = thread_index();
    if (i < count && unknown[i] >= 0 && scale[i] != 0.0)
        out[i] += compact[unknown[i]];
}

__global__ void right_hand_side(int count, const int* unknown, const int* storage_owner, const double* electric,
                                const double* curl_magnetic, const double* current, const double* current_scale,
                                const double* extra, bool correction, double dt, double* rhs) {
    const int i = thread_index();
    if (i < count) {
        const double term = correction ? extra[i] : (extra != nullptr && unknown[i] >= 0 ? -extra[unknown[i]] : 0.0);
        rhs[i] = electric[i] + dt * (curl_magnetic[i] - current_scale[i] * current[storage_owner[i]]) + term;
    }
}

__global__ void set_dirichlet(int count, const int* rows, const double* values, double* rhs) {
    const int i = thread_index();
    if (i < count)
        rhs[rows[i]] = values[i];
}

__global__ void compact_rhs(int count, const int* owner, const double* full, const int* offsets, const int* columns,
                            const double* values, double* rhs) {
    const int i = thread_index();
    if (i >= count)
        return;
    double fixed = 0;
    for (int p = offsets[i]; p < offsets[i + 1]; ++p) fixed += values[p] * full[columns[p]];
    rhs[i] = full[owner[i]] - fixed;
}

__global__ void apply_field_mask(int count, const double* scale, const double* offset, double* field) {
    const int i = thread_index();
    if (i < count && scale[i] == 0.0)
        field[i] = offset != nullptr ? offset[i] : 0.0;
}

__global__ void assemble_predictor(int count, const char* mask, const double* fixed, double* response,
                                   double* predictor) {
    const int i = thread_index();
    if (i >= count)
        return;
    const bool allowed = mask[i] != 0;
    const double value = allowed ? response[i] : 0.0;
    if (!allowed)
        response[i] = 0.0;
    const double base = fixed[i];
    predictor[i] = base != 0.0 || fabs(value) > LMAT_VALUE_TOLERANCE ? base + value : 0.0;
}

__global__ void expand_current(int count, const int* storage_owner, const double* scale, const double* current,
                               double* out) {
    const int i = thread_index();
    if (i < count)
        out[i] = scale[i] * current[storage_owner[i]];
}

struct SumFieldEnergies {
    __host__ __device__ ResidentFieldEnergies operator()(const ResidentFieldEnergies& a,
                                                         const ResidentFieldEnergies& b) const {
        return {a.energy_e_old + b.energy_e_old,     a.energy_b_old + b.energy_b_old,
                a.energy_e + b.energy_e,             a.energy_b + b.energy_b,
                a.energy_b_full + b.energy_b_full,   a.external_power + b.external_power,
                a.current_power + b.current_power};
    }
};

__global__ void reduce_field_energies(ResidentGrid grid, const double* e_old, const double* e_new, const double* b_old,
                                      const double* b_new, const double* external_b, const double* external_e,
                                      const double* current_total, const int* storage_owner,
                                      const double* current_scale, ResidentFieldEnergies* out) {
    using Reduction = cub::BlockReduce<ResidentFieldEnergies, threads>;
    __shared__ typename Reduction::TempStorage temp;
    const int nx = grid.active_end[0] - grid.active_start[0];
    const int ny = grid.active_end[1] - grid.active_start[1];
    const int nz = grid.active_end[2] - grid.active_start[2];
    const int total_nodes = nx * ny * nz;
    const int idx = thread_index();
    ResidentFieldEnergies part{};
    if (idx < total_nodes) {
        const int i = grid.active_start[0] + idx / (ny * nz);
        const int j = grid.active_start[1] + (idx / nz) % ny;
        const int k = grid.active_start[2] + idx % nz;
        const int base = i * grid.strides[0] + j * grid.strides[1] + k * grid.strides[2];
#pragma unroll
        for (int c = 0; c < 3; ++c) {
            const int pos = base + c;
            const double eo = e_old[pos];
            const double en = e_new[pos];
            const double bo = b_old[pos];
            const double bn = b_new[pos];
            const double bf = bn + external_b[pos];
            part.energy_e_old += 0.5 * eo * eo;
            part.energy_b_old += 0.5 * bo * bo;
            part.energy_e += 0.5 * en * en;
            part.energy_b += 0.5 * bn * bn;
            part.energy_b_full += 0.5 * bf * bf;
            if (current_total != nullptr) {
                const double jv = current_scale[pos] * current_total[storage_owner[pos]];
                part.external_power += external_e[pos] * jv;
                part.current_power += 0.5 * (eo + en) * jv;
            }
        }
    }
    const ResidentFieldEnergies total = Reduction(temp).Reduce(part, SumFieldEnergies{});
    if (threadIdx.x == 0) {
        atomicAdd(&out->energy_e_old, total.energy_e_old);
        atomicAdd(&out->energy_b_old, total.energy_b_old);
        atomicAdd(&out->energy_e, total.energy_e);
        atomicAdd(&out->energy_b, total.energy_b);
        atomicAdd(&out->energy_b_full, total.energy_b_full);
        atomicAdd(&out->external_power, total.external_power);
        atomicAdd(&out->current_power, total.current_power);
    }
}

__global__ void pack_field_plane(ResidentGrid grid, int axis, int position, const double* field,
                                 const int* storage_owner, const double* scale, double* out) {
    const int a0 = axis == 0 ? 1 : 0;
    const int a1 = axis == 2 ? 1 : 2;
    const int n0 = grid.size[a0], n1 = grid.size[a1];
    const int total = n0 * n1 * components;
    const int idx = thread_index();
    if (idx >= total)
        return;
    const int comp = idx % components;
    const int node = idx / components;
    const int i0 = node / n1, i1 = node % n1;
    int coords[3];
    coords[axis] = position;
    coords[a0] = i0;
    coords[a1] = i1;
    const int pos = coords[0] * grid.strides[0] + coords[1] * grid.strides[1] + coords[2] * grid.strides[2] + comp;
    out[idx] = scale != nullptr ? scale[pos] * field[storage_owner[pos]] : field[pos];
}

__global__ void fold_predicted_current(int count, const int* storage_owner, const double* raw,
                                       const double* port_field, double* current, double* power) {
    const int i = thread_index();
    if (i >= count)
        return;
    const int owner = storage_owner[i];
    const double value = raw[i];
    if (owner == i && port_field[i] != 0.0)
        atomicAdd(power, port_field[i] * value);
    if (value != 0.0)
        atomicAdd(current + owner, value);
}


__global__ void work(int count, const int* storage_owner, const double* e, const double* en, const double* external,
                     const double* current, const double* scale, double* result) {
    using Reduction = cub::BlockReduce<double, threads>;
    __shared__ Reduction::TempStorage temp;
    const int i = thread_index();
    double contribution = 0.0;
    if (i < count && storage_owner[i] == i)
        contribution = (0.5 * (e[i] + en[i]) + external[i]) * scale[i] * current[i];
    const double total = Reduction(temp).Sum(contribution);
    if (threadIdx.x == 0)
        atomicAdd(result, total);
}

__global__ void measure_wall_work(int count, const int* storage_owner, const double* e, const double* en,
                                   const double* external, const double* scale, WallCurrent current,
                                   SpeciesTotals* totals) {
    const int slot = blockIdx.y;
    const bool tail = slot == current.faces;
    int face = 0;
    if (tail) {
        bool absorbed = false;
        for (int i = 0; i < static_cast<int>(Face::Count); ++i)
            absorbed |= totals->lost[i] != 0;
        if (!absorbed)
            return;
    } else {
        unsigned mask = current.mask;
        for (int i = 0; i < slot; ++i) mask &= mask - 1;
        face = __ffs(mask) - 1;
        if (totals->lost[face] == 0)
            return;
    }
    using Reduction = cub::BlockReduce<double, threads>;
    __shared__ typename Reduction::TempStorage scratch;
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    double* grid = current.fields + std::size_t(slot) * current.pitch;
    double value = 0.0;
    if (row < count && grid[row] != 0.0) {
        if (storage_owner[row] == row)
            value = (0.5 * (e[row] + en[row]) + external[row]) * scale[row] * grid[row];
        grid[row] = 0.0;
    }
    const double result = Reduction(scratch).Sum(value);
    if (threadIdx.x == 0 && result != 0.0)
        atomicAdd(tail ? &totals->wall_work : &totals->outgoing_power[face], result);
}

__global__ void reset_totals(SpeciesTotals* totals, PushSums* sums) {
    const int i = threadIdx.x;
    if (i < total_slots)
        sums[i] = PushSums{};
    if (i == 0) {
        *totals = SpeciesTotals{};
        totals->scale = 1.0;
    }
}

__global__ void record_stored(const int* end, SpeciesTotals* totals, double* pending_scale) {
    totals->stored = *end;
    *pending_scale = 1.0;
}

// Merge the push slots and, after the corrector, the energy correction factor of the velocities.
__global__ void finish_totals(SpeciesTotals* totals, const PushSums* sums, bool rescale, bool account_walls, double dt,
                              double* pending_scale, int* error) {
    using Reduction = cub::BlockReduce<PushSums, total_slots>;
    __shared__ Reduction::TempStorage temp;
    const PushSums total = Reduction(temp).Reduce(sums[threadIdx.x], SumPush{});
    if (threadIdx.x != 0)
        return;
    totals->power = total.power;
    totals->kinetic = total.kinetic;
    for (int axis = 0; axis < 3; ++axis) totals->kinetic_components[axis] = total.components[axis];
    if (!rescale)
        return;
    double kinetic = total.kinetic;
    double correction = dt * (totals->work - total.power);
    if (account_walls) {
        totals->wall_work *= dt;
        correction -= totals->wall_work;
        for (int face = 0; face < static_cast<int>(Face::Count); ++face) {
            const double outgoing = dt * totals->outgoing_power[face] - totals->lost_predictor_work[face];
            totals->lost_energy[face] += outgoing;
            correction -= outgoing;
            kinetic -= totals->late_lost_energy[face];
        }
    }
    if (kinetic <= 0.0)
        return;
    const double lambda = sqrt(1.0 + correction / kinetic);
    if (!isfinite(lambda) || lambda <= 0.0) {
        atomicExch(error, 3);
        return;
    }
    totals->scale = lambda;
    *pending_scale = lambda;
}
}   // namespace

namespace {
constexpr int max_resident_particles = std::numeric_limits<int>::max() / threads * threads;

int checked_particle_count(std::size_t count) {
    if (count > max_resident_particles)
        throw std::length_error("Resident CUDA species exceeds the particle index range");
    return static_cast<int>(count);
}

constexpr int particle_planes = 6;

void upload_particles(DeviceBuffer<double>& planes, std::size_t pitch, std::size_t first,
                      const std::vector<ResidentParticle>& particles) {
    if (particles.empty())
        return;
    std::vector<double> staging(particles.size());
    for (int plane = 0; plane < particle_planes; ++plane) {
        for (std::size_t i = 0; i < particles.size(); ++i)
            staging[i] = plane < 3 ? particles[i].position[plane] : particles[i].velocity[plane - 3];
        check(cudaMemcpy(planes.data() + plane * pitch + first, staging.data(), staging.size() * sizeof(double),
                         cudaMemcpyHostToDevice),
              "upload resident CUDA particles");
    }
}

// The two old-field terms have no dependency on sorting or the response.
class RhsStream {
   public:
    RhsStream() {
        check(cudaEventCreateWithFlags(&ready, cudaEventDisableTiming), "create resident CUDA RHS event");
        const cudaError_t status = cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking);
        if (status != cudaSuccess) {
            cudaEventDestroy(ready);
            check(status, "create resident CUDA RHS stream");
        }
    }

    ~RhsStream() {
        cudaStreamDestroy(stream);
        cudaEventDestroy(ready);
    }

    RhsStream(const RhsStream&) = delete;
    RhsStream& operator=(const RhsStream&) = delete;

    cudaStream_t stream = nullptr;
    cudaEvent_t ready = nullptr;
};

struct DeviceSpecies {
    DeviceSpecies(const ResidentSpeciesInput& input, int field_count, int key_count)
        : stored(checked_particle_count(input.particles.size())),
          alive(stored),
          mass(input.mass),
          electron(input.reflects_as_electron),
          charge_to_mass(input.neutral ? 0.0 : input.charge / input.mass),
          macro_charge(input.neutral ? 0.0 : input.charge * input.weight),
          point_current_charge(input.charge * input.weight),
          kinetic_scale(0.5 * input.mass * input.weight),
          current(field_count),
          counts(key_count + 1),
          offsets(key_count + 1),
          totals(1),
          sums(total_slots),
          pending_scale(1) {
        reserve(std::max<std::size_t>(stored, 1));
        upload_particles(particles, capacity, 0, input.particles);
        const double one = 1.0;
        pending_scale.upload(&one);
        offsets.clear();
    }

    void reserve(std::size_t count) {
        if (count <= capacity)
            return;
        const std::size_t next = std::min<std::size_t>(max_resident_particles, std::max(count, capacity + capacity / 4));
        DeviceBuffer<double> grown(particle_planes * next);
        for (int plane = 0; plane < particle_planes && capacity != 0; ++plane)
            check(cudaMemcpy(grown.data() + plane * next, particles.data() + plane * capacity,
                             std::size_t(stored) * sizeof(double), cudaMemcpyDeviceToDevice),
                  "grow resident CUDA population");
        particles.swap(grown);
        spare.reserve(particle_planes * next);
        keys.reserve(next);
        path_keys.reserve(next);
        capacity = next;
    }

    ParticleView view() const {
        return {particles.data(), capacity};
    }

    int stored;
    int alive;
    // Velocities of the first `scaled` particles still wait for the last energy correction factor.
    int scaled = 0;
    double scale = 1.0;
    double mass;
    bool electron;
    double charge_to_mass;
    double macro_charge;
    double point_current_charge;
    double kinetic_scale;
    std::size_t capacity = 0;
    DeviceBuffer<double> particles, spare;
    DeviceBuffer<int> keys, path_keys, response_order;
    bool indexed_response = false, direct_current = false;
    DeviceBuffer<double> current, wall_currents;
    DeviceBuffer<int> counts, offsets;
    DeviceBuffer<SpeciesTotals> totals;
    DeviceBuffer<PushSums> sums;
    DeviceBuffer<double> pending_scale;
    PinnedValue<SpeciesTotals> downloaded_totals;
    SpeciesTotals host_totals{};
};

}   // namespace

struct ResidentState::Storage {
    Storage(const ResidentInput& input, const std::vector<ResidentSpeciesInput>& initial_species)
        : grid(input.grid),
          periods(input.periods),
          dt(input.dt),
          response_tolerance(input.response_tolerance),
          field_count(grid.field_count),
          cell_count(field_count / components),
          key_count(cell_count * support_groups),
          unknown_count(input.correction.rows),
          nonzeros(input.response_offsets[unknown_count]),
          has_nonperiodic(periods[0] == 0 || periods[1] == 0 || periods[2] == 0),
          use_fft(fft_enabled(input)),
          matrix_free_open(has_nonperiodic && input.divergence.rows != 0 &&
                           envOptions::getenvParsed<bool>("BEREN_CUDA_MATRIX_FREE_OPEN_CORRECTOR", true)),
          chebyshev(!use_fft && !has_nonperiodic && input.divergence.rows != 0 &&
                            envOptions::getenvParsed<bool>("BEREN_CUDA_CHEBYSHEV_CORRECTOR", false)
                        ? periodic_corrector_schedule(dt, grid.cell_size)
                        : ChebyshevSchedule{}),
          has_imposed_e(std::count(input.imposed_electric, input.imposed_electric + field_count, 0.0) != field_count),
          wall_count(static_cast<int>(input.walls.size())),
          dirichlet_count(input.boundary.dirichlet_count),
          divergence_nonzeros(input.divergence.rows == 0 ? 0 : input.divergence.offsets[input.divergence.rows]),
          stencil(!input.response_columns->row_layout.empty()),
          compact_predictor(stencil && input.divergence.rows != 0 &&
                            envOptions::getenvParsed<bool>("BEREN_CUDA_FP32_RESPONSE", false)),
          mask_compact_response(compact_predictor &&
                                std::find(input.boundary.response_mask, input.boundary.response_mask + nonzeros, 0) !=
                                    input.boundary.response_mask + nonzeros),
          active_response(compact_predictor && envOptions::getenvParsed<bool>("BEREN_CUDA_ACTIVE_RESPONSE", false)),
          padded_stencil(stencil && envOptions::getenvParsed<bool>("BEREN_CUDA_PADDED_STENCIL", true)),
          cache_magnetic(envOptions::getenvParsed<bool>("BEREN_CUDA_RESPONSE_SHARED_B", true)),
          sparse_cutoff(envOptions::getenvParsed<int>("BEREN_CUDA_SPARSE_CELL_POP", 8)),
          reorder_interval(envOptions::getenvParsed<int>("BEREN_CUDA_REORDER_INTERVAL", 1)),
          sparse_direct_current(envOptions::getenvParsed<bool>("BEREN_CUDA_SPARSE_DIRECT_CURRENT", false)),
          matrix_entries(stencil ? std::size_t(unknown_count) * response_stencil_slots : nonzeros),
          owner(unknown_count),
          unknown(field_count),
          response_offsets(unknown_count + 1),
          response_columns(stencil ? 0 : nonzeros),
          stencil_layout(stencil ? unknown_count : 0),
          stencil_offsets(stencil ? 1 : 0),
          response_slot_offsets(input.response_slots->offsets.size()),
          irregular_response_slots(input.response_slots->slots.size()),
          regular_positions(1),
          storage_owner(field_count),
          fixed_offsets(unknown_count + 1),
          fixed_indices(input.boundary.fixed_columns.offsets[unknown_count]),
          dirichlet_rows(dirichlet_count),
          fixed_coefficients(fixed_indices.capacity()),
          dirichlet_values(dirichlet_count),
          electric_scale(field_count),
          electric_offset(field_count),
          magnetic_scale(field_count),
          current_scale(field_count),
          port_field(field_count),
          port_power(1),
          response_mask(compact_predictor ? 0 : matrix_entries),
          walls(wall_count),
          cylinder_nodes(grid.use_cylinder ? std::size_t(grid.size.x()) * grid.size.y() : 0),
          fixed(compact_predictor ? 0 : matrix_entries),
          response(compact_predictor ? 0 : matrix_entries),
          predictor_values(compact_predictor ? 0 : matrix_entries),
          error(1),
          field_energies_device(1),
          e(field_count),
          en(field_count),
          b(field_count),
          bn(field_count),
          ep(field_count),
          external_e(field_count),
          external_b(field_count),
          damping(input.damping != nullptr ? field_count : 0),
          damping_energy(input.damping != nullptr ? 1 : 0),
          combined_e(field_count),
          combined_b(field_count),
          curl(field_count),
          dynamic_term(field_count),
          fixed_term(unknown_count),
          storage_rhs(field_count),
          rhs(unknown_count),
          guess(unknown_count),
          cheb_work(chebyshev.degree != 0 ? unknown_count : 0),
          corrector_norms(use_fft || chebyshev.degree != 0 ? 1 : 0),
          raw_predicted(field_count),
          current_predicted(field_count),
          current_total(field_count),
          divergence_offsets(input.divergence.rows == 0 ? 0 : input.divergence.rows + 1),
          divergence_columns(divergence_nonzeros),
          divergence_values(divergence_nonzeros),
          density_scale(input.divergence.rows),
          curl_e_flags(field_count),
          curl_b_flags(field_count),
          identity_rows((compact_predictor || matrix_free_open) && dirichlet_count != 0 ? unknown_count : 0),
          bins{{grid.size[0] + 4, grid.size[1] + 4, grid.size[2] + 4},
               (grid.size[0] + 4) * (grid.size[1] + 4) * (grid.size[2] + 4)},
          heads(std::max(key_count, bins.count)),
          path_counts(bins.count + 1),
          path_offsets(bins.count + 1),
          path_reject_count(1),
          curl_e(yee_curl<1>(grid.strides, periods, grid.cell_size, curl_e_flags.data())),
          curl_b(yee_curl<-1>(grid.strides, periods, grid.cell_size, curl_b_flags.data())),
          compact_yee{curl_e, curl_b, owner.data(), unknown.data(), 0.25 * dt * dt, identity_rows.data()},
          divergence_csr{input.divergence.rows, divergence_nonzeros, divergence_offsets.data(),
                         divergence_columns.data(), divergence_values.data()},
          profile(envOptions::getenvParsed<bool>("BEREN_CUDA_PROFILE_STAGES", false)),
          rhs_stream(envOptions::getenvParsed<bool>("BEREN_CUDA_OVERLAP_RHS", false)
                         ? std::make_unique<RhsStream>()
                         : nullptr) {
#ifdef BEREN_CUDA_CUFFT
        if (use_fft)
            fft_solver = std::make_unique<fft_corrector::Solver>(input);
#endif
        if (matrix_free_open) {
            corrector = std::make_unique<FieldSolver>(unknown_count, compact_yee, input.mixed_precision);
        } else if (!use_fft && chebyshev.degree == 0 && input.divergence.rows != 0) {
            corrector = std::make_unique<FieldSolver>(input.correction.rows, input.correction.offsets,
                                                      input.correction.columns, input.correction.values,
                                                      input.mixed_precision);
        }
        if (reorder_interval < 1)
            throw std::invalid_argument("BEREN_CUDA_REORDER_INTERVAL must be positive");
        if (grid.size[0] > 65535 || grid.size[1] > 65535)
            throw std::invalid_argument("Resident CUDA tiles need fewer than 65536 storage cells along x and y");
        if (key_count >= final_key)
            throw std::invalid_argument("Resident CUDA sort keys exceed the key range");
        check(cudaFuncSetAttribute(deposit_bins, cudaFuncAttributeMaxDynamicSharedMemorySize, sizeof(PathTile)),
              "configure resident CUDA path bins");
        if (cache_magnetic)
            check(cudaFuncSetAttribute(assemble_cells<true>, cudaFuncAttributeMaxDynamicSharedMemorySize,
                                       sizeof(ResponseCell) + magnetic_cell_entries * sizeof(double)),
                  "configure resident CUDA response cells with shared B");
        else
            check(cudaFuncSetAttribute(assemble_cells<false>, cudaFuncAttributeMaxDynamicSharedMemorySize,
                                       sizeof(ResponseCell)),
                  "configure resident CUDA response cells");
        owner.upload(input.unknown_to_storage);
        unknown.upload(input.storage_to_unknown);
        storage_owner.upload(input.boundary.storage_owner);
        fixed_offsets.upload(input.boundary.fixed_columns.offsets);
        fixed_indices.upload(input.boundary.fixed_columns.columns);
        fixed_coefficients.upload(input.boundary.fixed_columns.values);
        dirichlet_rows.upload(input.boundary.dirichlet_rows);
        dirichlet_values.upload(input.boundary.dirichlet_values);
        if (identity_rows.capacity() != 0) {
            std::vector<unsigned char> identity(unknown_count, 0);
            for (int i = 0; i < dirichlet_count; ++i) {
                const int row = input.storage_to_unknown[input.boundary.dirichlet_rows[i]];
                if (row >= 0)
                    identity[row] = 1;
            }
            identity_rows.upload(identity.data());
        }
        electric_scale.upload(input.boundary.electric_scale);
        electric_offset.upload(input.boundary.electric_offset);
        magnetic_scale.upload(input.boundary.magnetic_scale);
        current_scale.upload(input.boundary.current_scale);
        density_scale.upload(input.boundary.density_scale);
        curl_e_flags.upload(
            yee_curl_flags<1>(field_count, input.curl_e_offsets, grid.strides, grid.size, periods).data());
        curl_b_flags.upload(
            yee_curl_flags<-1>(field_count, input.curl_b_offsets, grid.strides, grid.size, periods).data());
        divergence_offsets.upload(input.divergence.offsets);
        divergence_columns.upload(input.divergence.columns);
        divergence_values.upload(input.divergence.values);
        port_field.upload(input.boundary.port_field);

        walls.upload(input.walls.data());
        cylinder_nodes.upload(input.cylinder_nodes);
        for (const ResidentWall& wall : input.walls) wall_mask |= 1u << static_cast<int>(wall.face);
        for (int face = 0; face < static_cast<int>(Face::Count); ++face)
            wall_faces += (wall_mask >> face) & 1u;
        response_offsets.upload(input.response_offsets);

        response_slot_offsets.upload(input.response_slots->offsets.data());
        irregular_response_slots.upload(input.response_slots->slots.data());
        regular_positions.upload(input.regular_response_positions);
        predictor_values.clear();
        packed_response_rows = unknown_count;
        std::vector<int> response_index;
        std::vector<char> packed_mask;
        if (active_response) {
            // Rows of the response follow the occupied cells each step; the stride stays one row each.
            response_row_index.reserve(unknown_count);
            response_row_flags.reserve(unknown_count);
            response_row_positions.reserve(unknown_count);
            if (mask_compact_response)
                packed_mask.assign(std::size_t(unknown_count) * response_stencil_slots, 0);
        } else if (mask_compact_response) {
            response_index.assign(unknown_count, -1);
            packed_response_rows = 0;
            for (int row = 0; row < unknown_count; ++row) {
                const char* begin = input.boundary.response_mask + input.response_offsets[row];
                const char* end = input.boundary.response_mask + input.response_offsets[row + 1];
                if (std::find(begin, end, 1) != end)
                    response_index[row] = packed_response_rows++;
            }
            response_row_index.reserve(response_index.size());
            response_row_index.upload(response_index.data());
            packed_mask.resize(std::size_t(packed_response_rows) * response_stencil_slots, 0);
        }
        if (compact_predictor) {
            const std::size_t count = std::size_t(packed_response_rows) * response_stencil_slots;
            response_fp32.reserve(std::max<std::size_t>(1, count));
            response_fp32.clear();
        }
        // Entry of every CSR position in the device layout of the predictor pattern.
        // Index of every CSR entry in the matrix values; slot-major indices pass the int range.
        constexpr std::size_t unmapped = std::numeric_limits<std::size_t>::max();
        std::vector<std::size_t> entries(compact_predictor ? 0 : nonzeros);
        if (stencil) {
            std::vector<int> layout(unknown_count);
            int explicit_rows = 0;
            int padded_total = 0;
            StencilColumnOffsets active_offsets = input.response_columns->by_component;
            if (padded_stencil) {
                const Vector3I pad_size(grid.size[0] + 2, grid.size[1] + 2, grid.size[2] + 2);
                const Vector3I pad_strides(3 * pad_size[1] * pad_size[2], 3 * pad_size[2], 3);
                padded_total = 3 * pad_size[0] * pad_size[1] * pad_size[2];
                const StencilColumnOffsets padded_delta = ecsim_response::cuda::padded_stencil_offsets(pad_strides);
                std::vector<int> padded_unknown(padded_total, -1);
                for (int pi = 0; pi < pad_size[0]; ++pi) {
                    int oi = pi - 1;
                    bool valid_i = true;
                    if (periods[0] > 0) {
                        int off = (oi - GHOST_CELLS) % periods[0];
                        if (off < 0)
                            off += periods[0];
                        oi = GHOST_CELLS + off;
                    } else if (oi < 0 || oi >= grid.size[0]) {
                        valid_i = false;
                    }
                    if (!valid_i)
                        continue;
                    for (int pj = 0; pj < pad_size[1]; ++pj) {
                        int oj = pj - 1;
                        bool valid_j = true;
                        if (periods[1] > 0) {
                            int off = (oj - GHOST_CELLS) % periods[1];
                            if (off < 0)
                                off += periods[1];
                            oj = GHOST_CELLS + off;
                        } else if (oj < 0 || oj >= grid.size[1]) {
                            valid_j = false;
                        }
                        if (!valid_j)
                            continue;
                        for (int pk = 0; pk < pad_size[2]; ++pk) {
                            int ok = pk - 1;
                            bool valid_k = true;
                            if (periods[2] > 0) {
                                int off = (ok - GHOST_CELLS) % periods[2];
                                if (off < 0)
                                    off += periods[2];
                                ok = GHOST_CELLS + off;
                            } else if (ok < 0 || ok >= grid.size[2]) {
                                valid_k = false;
                            }
                            if (!valid_k)
                                continue;
                            const int p_base = pi * pad_strides[0] + pj * pad_strides[1] + pk * pad_strides[2];
                            const int s_base = oi * grid.strides[0] + oj * grid.strides[1] + ok * grid.strides[2];
                            for (int c = 0; c < 3; ++c)
                                padded_unknown[p_base + c] = input.storage_to_unknown[s_base + c];
                        }
                    }
                }
                std::vector<int> row_padded(unknown_count);
                for (int row = 0; row < unknown_count; ++row) {
                    const int s_row = input.unknown_to_storage[row];
                    const int comp = s_row % 3;
                    const int si = s_row / grid.strides[0];
                    const int sj = (s_row / grid.strides[1]) % grid.size[1];
                    const int sk = (s_row / grid.strides[2]) % grid.size[2];
                    const int p_row =
                        (si + 1) * pad_strides[0] + (sj + 1) * pad_strides[1] + (sk + 1) * pad_strides[2] + comp;
                    row_padded[row] = p_row;
                    bool implicit = si >= 1 && si <= grid.size[0] - 2 && sj >= 1 && sj <= grid.size[1] - 2 &&
                                    sk >= 1 && sk <= grid.size[2] - 2;
                    const int begin = input.response_offsets[row], length = input.response_offsets[row + 1] - begin;
                    const int irregular = input.response_slots->offsets[row];
                    for (int slot = 0; slot < response_stencil_slots && implicit; ++slot) {
                        const int position = irregular < 0 ? (slot < length ? slot : -1)
                                                           : input.response_slots->slots[irregular + slot];
                        if (position >= 0 &&
                            padded_unknown[p_row + padded_delta.delta[comp][slot]] !=
                                input.response_csr_columns[begin + position])
                            implicit = false;
                    }
                    layout[row] = implicit ? -comp - 1 : explicit_rows++;
                }
                active_offsets = padded_delta;
                padded_to_unknown.reserve(padded_total);
                padded_to_unknown.upload(padded_unknown.data(), padded_total);
                row_to_padded.reserve(unknown_count);
                row_to_padded.upload(row_padded.data(), unknown_count);
            } else {
                const std::vector<int>& row_layout = input.response_columns->row_layout;
                for (int row = 0; row < unknown_count; ++row)
                    layout[row] = row_layout[row] < 0 ? row_layout[row] : explicit_rows++;
            }
            std::vector<int> columns(std::size_t(response_stencil_slots) * explicit_rows, -1);
            std::fill(entries.begin(), entries.end(), unmapped);
            int mapped = 0;
            for (int row = 0; row < unknown_count; ++row) {
                const int begin = input.response_offsets[row], length = input.response_offsets[row + 1] - begin;
                const int irregular = input.response_slots->offsets[row];
                for (int slot = 0; slot < response_stencil_slots; ++slot) {
                    const int position =
                        irregular < 0 ? (slot < length ? slot : -1) : input.response_slots->slots[irregular + slot];
                    if (position < 0)
                        continue;
                    ++mapped;
                    if (!compact_predictor) {
                        entries[begin + position] = std::size_t(slot) * unknown_count + row;
                    } else if (active_response && mask_compact_response) {
                        packed_mask[std::size_t(slot) * unknown_count + row] =
                            input.boundary.response_mask[begin + position];
                    } else if (mask_compact_response && response_index[row] >= 0) {
                        const std::size_t entry = std::size_t(slot) * packed_response_rows + response_index[row];
                        packed_mask[entry] = input.boundary.response_mask[begin + position];
                    }
                    if (layout[row] >= 0)
                        columns[std::size_t(slot) * explicit_rows + layout[row]] =
                            input.response_csr_columns[begin + position];
                }
            }
            if (mapped != nonzeros || std::find(entries.begin(), entries.end(), unmapped) != entries.end())
                throw std::logic_error("Resident CUDA predictor pattern has entries outside the regular stencil");
            stencil_layout.upload(layout.data());
            stencil_columns.reserve(columns.size());
            stencil_columns.upload(columns.data(), columns.size());
            stencil_offsets.upload(&active_offsets);
            const DeviceStencilPattern pattern{unknown_count,
                                               stencil_layout.data(),
                                               explicit_rows,
                                               stencil_columns.data(),
                                               stencil_offsets.data(),
                                               response_row_index.data(),
                                               packed_response_rows,
                                               padded_total,
                                               padded_to_unknown.data(),
                                               row_to_padded.data()};
            if (compact_predictor) {
                // L alone: the imposed field term and the quadratic point predictor residual.
                response_operator = std::make_unique<FieldSolver>(pattern, response_fp32.data(), false);
                predictor = std::make_unique<FieldSolver>(pattern, response_fp32.data(), input.mixed_precision,
                                                          &compact_yee);
            } else {
                response_operator = std::make_unique<FieldSolver>(pattern, response.data(), false);
                predictor = std::make_unique<FieldSolver>(pattern, predictor_values.data(), input.mixed_precision);
            }
        } else {
            for (int i = 0; i < nonzeros; ++i) entries[i] = i;
            response_columns.upload(input.response_csr_columns);
            DeviceCsr csr{unknown_count, nonzeros, response_offsets.data(), response_columns.data(), response.data()};
            response_operator = std::make_unique<FieldSolver>(csr, false);
            csr.values = predictor_values.data();
            predictor = std::make_unique<FieldSolver>(csr, input.mixed_precision);
        }
        if (!compact_predictor) {
            std::vector<double> fixed_values(matrix_entries, 0.0);
            for (int i = 0; i < input.fixed_count; ++i)
                fixed_values[entries[input.fixed_positions[i]]] = input.fixed_values[i];
            fixed.upload(fixed_values.data());
        }
        if (!compact_predictor) {
            std::vector<char> mask(matrix_entries, 0);
            for (int i = 0; i < nonzeros; ++i) mask[entries[i]] = input.boundary.response_mask[i];
            response_mask.upload(mask.data());
        } else if (mask_compact_response) {
            response_mask.reserve(packed_mask.size());
            response_mask.upload(packed_mask.data());
        }
        e.upload(input.electric);
        b.upload(input.magnetic);
        external_e.upload(input.imposed_electric);
        external_b.upload(input.imposed_magnetic);
        damping.upload(input.damping);
        species.reserve(initial_species.size());
        for (const ResidentSpeciesInput& input_species : initial_species)
            species.push_back(std::make_unique<DeviceSpecies>(input_species, field_count, key_count));
        std::size_t bytes = 0;
        check(cub::DeviceScan::ExclusiveSum(nullptr, bytes, heads.data(), heads.data(),
                                            std::max({key_count, bins.count, unknown_count}) + 1),
              "size resident CUDA particle sort scan");
        scan_scratch.reserve(bytes);
    }

    static bool fft_enabled(const ResidentInput& input) {
        if (!envOptions::getenvParsed<bool>("BEREN_CUDA_FFT_CORRECTOR", false))
            return false;
#ifdef BEREN_CUDA_CUFFT
        return input.divergence.rows != 0 && input.periods[0] > 0 && input.periods[1] > 0 &&
               input.periods[2] > 0 && fft_corrector::Solver::matches_compact_layout(input);
#else
        (void)input;
        throw std::invalid_argument("BEREN_CUDA_FFT_CORRECTOR requires a CUDA build with cuFFT");
#endif
    }

    WallCurrent wall_current(const DeviceSpecies& sp) const {
        return {sp.wall_currents.data(), wall_mask, field_count, wall_faces};
    }

    DriftArguments drift_arguments(const DeviceSpecies& sp, double drift, bool deposit) const {
        return {grid,
                periods,
                drift,
                dt,
                sp.macro_charge,
                sp.kinetic_scale,
                {walls.data(), cylinder_nodes.data(), wall_count, wall_mask, sp.electron, deposit && sp.charge_to_mass != 0.0, sp.mass},
                has_nonperiodic && wall_count != 0};
    }

    void measure_charge(DeviceBuffer<double>& density) {
        if (divergence_csr.rows <= 0)
            throw std::logic_error("Resident CUDA charge continuity requires the divergence operator");
        density.reserve(divergence_csr.rows);
        density.clear();
        for (const std::unique_ptr<DeviceSpecies>& entry : species) {
            const DeviceSpecies& sp = *entry;
            if (sp.macro_charge != 0.0 && sp.stored != 0)
                deposit_charge<<<blocks(sp.stored), threads>>>(sp.view(), sp.stored, grid, periods, sp.macro_charge,
                                                               density.data());
        }
        check(cudaGetLastError(), "deposit resident CUDA charge density");
    }

    ResidentContinuity measure_continuity() {
        measure_charge(charge_after);
        continuity_result.reserve(1);
        continuity_result.clear();
        reduce_continuity<<<blocks(divergence_csr.rows), threads>>>(
            divergence_csr, storage_owner.data(), density_scale.data(), current_scale.data(), charge_before.data(),
            charge_after.data(), current_total.data(), 1.0 / dt, continuity_result.data());
        check(cudaGetLastError(), "reduce resident CUDA charge continuity residual");
        ContinuityReduction result{};
        continuity_result.download(&result);
        double maximum = 0.0;
        static_assert(sizeof(maximum) == sizeof(result.max_bits));
        std::memcpy(&maximum, &result.max_bits, sizeof(maximum));
        const double norm = std::sqrt(result.square_sum);
        if (!std::isfinite(norm) || !std::isfinite(maximum))
            throw std::runtime_error("Nonfinite resident CUDA charge continuity norm");
        return {norm, maximum};
    }

    // Drift by `drift` and sort by the cell and support octant of the new position. With
    // `bin_paths` the sort also bins the drift paths for the first half-step deposit.
    void drift_and_sort(DeviceSpecies& sp, double drift, bool deposit_walls, bool bin_paths) {
        sp.indexed_response = bin_paths && !has_nonperiodic && steps % reorder_interval != 0;
        sp.direct_current = bin_paths && !sp.indexed_response && sparse_direct_current &&
                            std::size_t(sp.stored) <= 3 * std::size_t(cell_count);
        reset_totals<<<1, total_slots>>>(sp.totals.data(), sp.sums.data());
        sp.counts.clear();
        heads.clear();
        const DriftArguments args = drift_arguments(sp, drift, deposit_walls);
        double* current = deposit_walls && sp.macro_charge != 0.0 ? sp.current.data() : nullptr;
        if (current != nullptr && wall_faces != 0 && sp.wall_currents.capacity() == 0) {
            sp.wall_currents.reserve(std::size_t(wall_faces + 1) * field_count);
            // The work kernel clears entries as it reads them after the solve.
            sp.wall_currents.clear();
        }
        if (sp.indexed_response) {
            sp.response_order.reserve(sp.capacity);
            path_counts.clear();
        }
        if (sp.stored != 0) {
            if (sp.indexed_response) {
                drift_indexed_particles<<<blocks(sp.stored), threads>>>(
                    sp.view(), sp.stored, sp.scaled, sp.pending_scale.data(), args, bins, sp.keys.data(),
                    sp.counts.data(), sp.path_keys.data(), path_counts.data(), sp.current.data(), error.data());
            } else {
                classify_particles<<<blocks(sp.stored), threads>>>(
                    sp.view(), sp.stored, sp.scaled, sp.pending_scale.data(), args, current, sp.keys.data(),
                    sp.counts.data(), sp.totals.data(), error.data(), wall_current(sp));
            }
            check(cudaGetLastError(), "classify resident CUDA particles");
        }
        std::size_t bytes = scan_scratch.capacity();
        check(cub::DeviceScan::ExclusiveSum(scan_scratch.data(), bytes, sp.counts.data(), sp.offsets.data(),
                                            key_count + 1),
              "scan resident CUDA particle keys");
        if (sp.stored != 0) {
            if (sp.indexed_response) {
                order_particles<<<blocks(sp.stored), threads>>>(
                    sp.stored, sp.keys.data(), sp.offsets.data(), heads.data(), sp.response_order.data());
            } else {
                const ParticleView to{sp.spare.data(), sp.capacity};
                const unsigned particle_blocks = blocks(sp.stored);
                PushSums* sums = sp.charge_to_mass == 0.0 ? sp.sums.data() : nullptr;
                if (sp.direct_current) {
                    sort_particles<true><<<particle_blocks, threads>>>(
                        sp.view(), to, sp.stored, sp.scaled, sp.pending_scale.data(), args, sp.keys.data(),
                        sp.offsets.data(), heads.data(), sums, bins, nullptr, nullptr, sp.current.data(), error.data());
                } else {
                    if (bin_paths)
                        path_counts.clear();
                    sort_particles<false><<<particle_blocks, threads>>>(
                        sp.view(), to, sp.stored, sp.scaled, sp.pending_scale.data(), args, sp.keys.data(),
                        sp.offsets.data(), heads.data(), sums, bins, bin_paths ? sp.path_keys.data() : nullptr,
                        path_counts.data(), sp.current.data(), error.data());
                }
                sp.particles.swap(sp.spare);
            }
            check(cudaGetLastError(), "sort resident CUDA particles");
        }
        record_stored<<<1, 1>>>(sp.offsets.data() + key_count, sp.totals.data(), sp.pending_scale.data());
        sp.scaled = 0;
    }

    // Order the binned paths of a species and deposit every bin with one warp.
    void deposit_binned_paths(DeviceSpecies& sp, const DriftArguments& args) {
        deposit_binned_paths(sp, args, sp.view(), sp.current.data(), &sp.totals.data()->stored);
    }

    // The same for the particles in `view`, whose count is at `stored`, into `current`.
    void deposit_binned_paths(DeviceSpecies& sp, const DriftArguments& args, ParticleView view, double* current,
                              const int* stored) {
        path_order.reserve(sp.capacity);
        std::size_t bytes = scan_scratch.capacity();
        check(cub::DeviceScan::ExclusiveSum(scan_scratch.data(), bytes, path_counts.data(), path_offsets.data(),
                                            bins.count + 1),
              "scan resident CUDA path bins");
        heads.clear();
        order_paths<<<blocks(sp.stored), threads>>>(stored, sp.path_keys.data(), path_offsets.data(), heads.data(),
                                                    path_order.data());
        const dim3 tiles((bins.size[2] + tile_cells - 1) / tile_cells, bins.size[1], bins.size[0]);
        path_reject_count.clear();
        // The sort has already consumed its keys. Each ordered path is rejected
        // at most once, so the existing per-particle buffer can hold the queue.
        const PathRejects rejects{path_reject_count.data(), sp.keys.data()};
        deposit_bins<<<tiles, tile_threads, sizeof(PathTile)>>>(view, path_order.data(), path_offsets.data(), args,
                                                               bins, current, rejects);
        check(cudaGetLastError(), "reduce resident CUDA path bins");
        deposit_rejected_paths<<<8, threads>>>(view, args, rejects, current, error.data());
        check(cudaGetLastError(), "deposit resident CUDA path bins");
    }

    void deposit_first_half(DeviceSpecies& sp, double drift) {
        if (sp.stored != 0 && !sp.direct_current)
            deposit_binned_paths(sp, drift_arguments(sp, drift, true));
    }

    template <bool Commit>
    void push_second_half(DeviceSpecies& sp, double drift, ParticleView destination, double* current) {
        if (sp.stored == 0)
            return;
        const DriftArguments args = drift_arguments(sp, drift, true);
        const PushArguments push{combined_e.data(), combined_b.data(), dt * sp.charge_to_mass, sp.sums.data(),
                                 sp.totals.data(), Commit ? wall_current(sp) : WallCurrent{}};
        const int* stored = &sp.totals.data()->stored;
        const unsigned particle_blocks = blocks(sp.stored);
        const bool cell_cached = !sp.indexed_response && envOptions::getenvParsed<bool>("BEREN_CUDA_PUSH_CELL_CACHE", true);
        if (sp.direct_current) {
            if (cell_cached)
                push_particles_cells<Commit, true><<<cell_count, threads>>>(
                    sp.view(), destination, sp.offsets.data(), args, push, bins, nullptr, nullptr, current, error.data());
            else
                push_particles<Commit, true><<<particle_blocks, threads>>>(
                    sp.view(), destination, stored, args, push, bins, nullptr, nullptr, current, error.data());
        } else {
            path_counts.clear();
            if (cell_cached)
                push_particles_cells<Commit, false><<<cell_count, threads>>>(
                    sp.view(), destination, sp.offsets.data(), args, push, bins, sp.path_keys.data(),
                    path_counts.data(), current, error.data());
            else
                push_particles<Commit, false><<<particle_blocks, threads>>>(
                    sp.view(), destination, stored, args, push, bins, sp.path_keys.data(), path_counts.data(), current,
                    error.data());
            deposit_binned_paths(sp, args, destination, current, stored);
        }
        check(cudaGetLastError(), "push resident CUDA particles");
    }

    // One ECSIM-Corr corrector pass (as SimulationEcsimCorr::refine_predicted_field): push a
    // copy of every species through the second half-path in E', deposit its current only,
    // and solve (I-M+L) dE = (I-M) (E^n/2 - E') + b/2 for that current; E' += dE.
    // The particles keep x^{n+1/2}, v^n. Needs dynamic_term = M E^n.
    void corrector_pass(std::size_t* iterations) {
        const unsigned storage_blocks = blocks(field_count), field_blocks = blocks(unknown_count);
        trial_total.reserve(field_count);
        pass_rhs.reserve(unknown_count);
        pass_delta.reserve(unknown_count);
        trial_total.clear();
        for (const std::unique_ptr<DeviceSpecies>& entry : species) {
            DeviceSpecies& sp = *entry;
            if (sp.charge_to_mass == 0.0 || sp.stored == 0)
                continue;
            combine<<<storage_blocks, threads>>>(field_count, 1.0, trial_total.data(), 1.0, sp.current.data(),
                                                 trial_total.data());
            push_second_half<false>(sp, 0.5 * dt, ParticleView{sp.spare.data(), sp.capacity}, trial_total.data());
        }
        build_rhs(trial_total.data(), dynamic_term.data(), true);
        restrict_combination<<<field_blocks, threads>>>(unknown_count, owner.data(), 0.5, e.data(), -1.0, ep.data(),
                                                        guess.data());
        if (corrector)
            corrector->multiply_device(guess.data(), pass_rhs.data());
        else
            apply_periodic_corrector<<<field_blocks, threads>>>(unknown_count, compact_yee, guess.data(),
                                                                pass_rhs.data());
        combine<<<field_blocks, threads>>>(unknown_count, 1.0, pass_rhs.data(), 0.5, rhs.data(), pass_rhs.data());
        predictor->solve_device(pass_rhs.data(), pass_delta.data(), SLE_SOLVER_MAX_ITERATIONS, response_tolerance,
                                iterations, true);
        add_prolonged<<<storage_blocks, threads>>>(field_count, unknown.data(), pass_delta.data(),
                                                   electric_scale.data(), ep.data());
        combine<<<storage_blocks, threads>>>(field_count, 1.0, ep.data(), 1.0, external_e.data(), combined_e.data());
        check(cudaGetLastError(), "resident CUDA corrector pass");
    }

    // SimulationEcsimCorr::quadratic_point_residual: residual of
    // (I-M) E' = E^n + dt/2 (curl B - J_q) on the unknowns, solved with the
    // predictor matrix (zero initial guess) and added to E'.
    void quadratic_point_predictor(std::size_t* iterations) {
        const unsigned storage_blocks = blocks(field_count), field_blocks = blocks(unknown_count);
        trial_total.reserve(field_count);
        pass_rhs.reserve(unknown_count);
        pass_delta.reserve(unknown_count);
        profile.begin(ResidentStage::quadratic_current);
        trial_total.clear();
        for (const std::unique_ptr<DeviceSpecies>& entry : species) {
            DeviceSpecies& sp = *entry;
            if (sp.charge_to_mass == 0.0 || sp.macro_charge == 0.0 || sp.stored == 0)
                continue;
            if (sp.indexed_response)
                deposit_quadratic_point_current<<<blocks(sp.stored), threads>>>(
                    sp.view(), &sp.totals.data()->stored, grid, dt * sp.charge_to_mass, sp.macro_charge,
                    combined_e.data(), combined_b.data(), storage_owner.data(), current_scale.data(),
                    trial_total.data());
            else
                deposit_quadratic_cells<<<cell_count, quadratic_cell_threads>>>(
                    sp.view(), sp.offsets.data(), grid, dt * sp.charge_to_mass, sp.macro_charge, combined_e.data(),
                    combined_b.data(), storage_owner.data(), current_scale.data(), trial_total.data());
        }
        build_rhs(trial_total.data(), nullptr, false);
        restrict_field<<<field_blocks, threads>>>(unknown_count, owner.data(), ep.data(), guess.data());
        if (corrector)
            corrector->multiply_device(guess.data(), pass_rhs.data());
        else
            apply_periodic_corrector<<<field_blocks, threads>>>(unknown_count, compact_yee, guess.data(),
                                                                pass_rhs.data());
        combine<<<field_blocks, threads>>>(unknown_count, 1.0, rhs.data(), -1.0, pass_rhs.data(), pass_rhs.data());
        profile.end();
        profile.begin(ResidentStage::quadratic_solve);
        predictor->solve_device(pass_rhs.data(), pass_delta.data(), SLE_SOLVER_MAX_ITERATIONS, response_tolerance,
                                iterations, true);
        add_prolonged<<<storage_blocks, threads>>>(field_count, unknown.data(), pass_delta.data(),
                                                   electric_scale.data(), ep.data());
        combine<<<storage_blocks, threads>>>(field_count, 1.0, ep.data(), 1.0, external_e.data(), combined_e.data());
        check(cudaGetLastError(), "resident CUDA quadratic point predictor");
        profile.end();
    }

    // Index of the response rows reached by the occupied cells of the sorted charged species.
    void index_active_response_rows() {
        if (species_offsets.capacity() == 0) {
            std::vector<const int*> pointers;
            for (const std::unique_ptr<DeviceSpecies>& entry : species)
                if (entry->macro_charge != 0.0)
                    pointers.push_back(entry->offsets.data());
            species_offsets.reserve(std::max<std::size_t>(1, pointers.size()));
            species_offsets.upload(pointers.data(), pointers.size());
            charged_species_count = static_cast<int>(pointers.size());
        }
        response_row_flags.clear();
        mark_response_rows<<<blocks(cell_count), threads>>>(cell_count, species_offsets.data(), charged_species_count,
                                                            grid, unknown.data(), response_row_flags.data());
        std::size_t bytes = scan_scratch.capacity();
        check(cub::DeviceScan::ExclusiveSum(scan_scratch.data(), bytes, response_row_flags.data(),
                                            response_row_positions.data(), unknown_count),
              "scan resident CUDA response rows");
        index_response_rows<<<blocks(unknown_count), threads>>>(unknown_count, response_row_flags.data(),
                                                               response_row_positions.data(),
                                                               response_row_index.data());
        check(cudaGetLastError(), "index resident CUDA response rows");
    }

    void assemble_response(ResponseOutput output) {
        ResponseSpeciesList list{};
        bool sparse = false;
        for (const std::unique_ptr<DeviceSpecies>& entry : species) {
            const DeviceSpecies& sp = *entry;
            if (sp.macro_charge == 0.0)
                continue;
            if (list.count == max_response_species)
                throw std::invalid_argument("Resident CUDA response supports at most four charged species");
            list.species[list.count++] = {sp.view(), sp.offsets.data(),
                                          sp.indexed_response ? sp.response_order.data() : nullptr,
                                          0.5 * sp.charge_to_mass * dt, sp.macro_charge};
            sparse |= sparse_cutoff > 0 && sp.stored < std::size_t(sparse_cutoff) * std::size_t(cell_count);
        }
        if (list.count == 0)
            return;
        const int cutoff = sparse && sparse_cutoff > 0 ? sparse_cutoff : 0;
        if (cache_magnetic)
            assemble_cells<true><<<cell_count, response_threads,
                                   sizeof(ResponseCell) + magnetic_cell_entries * sizeof(double)>>>(
                list, grid, combined_b.data(), unknown.data(), 0.5 * dt, cutoff, output);
        else
            assemble_cells<false><<<cell_count, response_threads, sizeof(ResponseCell)>>>(
                list, grid, combined_b.data(), unknown.data(), 0.5 * dt, cutoff, output);
        check(cudaGetLastError(), "assemble resident CUDA response cells");
        // Dense species fill every cell beyond the sparse limit; only thinner ones need this pass.
        if (cutoff > 0)
            assemble_sparse_cells<<<(cell_count + response_warps - 1) / response_warps, response_threads,
                                    response_warps * sizeof(SparseCell)>>>(
                list, grid, combined_b.data(), unknown.data(), 0.5 * dt, cell_count, cutoff, output);
        check(cudaGetLastError(), "assemble resident CUDA sparse response cells");
    }

    void solve_electric(FieldSolver& solver, const double* current, const double* extra, bool correction,
                        double* out, std::size_t* iterations) {
        build_rhs(current, extra, correction);
        const unsigned field_blocks = blocks(unknown_count);
        if (correction || predicted)
            restrict_combination<<<field_blocks, threads>>>(unknown_count, owner.data(), 2.0,
                                                            correction ? ep.data() : e.data(), -1.0,
                                                            correction ? e.data() : ep.data(), guess.data());
        else
            restrict_field<<<field_blocks, threads>>>(unknown_count, owner.data(), e.data(), guess.data());
        const double tolerance = correction ? SLE_SOLVER_TOLERANCE : response_tolerance;
        solver.solve_device(rhs.data(), guess.data(), SLE_SOLVER_MAX_ITERATIONS, tolerance, iterations);
        prolong_field<<<blocks(field_count), threads>>>(field_count, unknown.data(), guess.data(), storage_rhs.data(),
                                                        electric_scale.data(), electric_offset.data(), out);
    }

    void solve_correction(std::size_t* iterations) {
        if (corrector) {
            solve_electric(*corrector, current_total.data(), dynamic_term.data(), true, en.data(), iterations);
            return;
        }
        build_rhs(current_total.data(), dynamic_term.data(), true);
        const unsigned field_blocks = blocks(unknown_count);
        const double* current = guess.data();
#ifdef BEREN_CUDA_CUFFT
        if (fft_solver)
            fft_solver->solve(rhs.data(), guess.data());
        else
#endif
            current = iterate_chebyshev(field_blocks);
        corrector_norms.clear();
        periodic_corrector_residual<threads><<<field_blocks, threads>>>(
            unknown_count, compact_yee, rhs.data(), current, corrector_norms.data());
        prolong_field<<<blocks(field_count), threads>>>(field_count, unknown.data(), current, storage_rhs.data(),
                                                        electric_scale.data(), electric_offset.data(), en.data());
        *iterations = chebyshev.degree;
    }

    const double* iterate_chebyshev(unsigned field_blocks) {
        double* current = guess.data();
        double* previous = cheb_work.data();
        start_chebyshev<<<field_blocks, threads>>>(unknown_count, rhs.data(), 1.0 / chebyshev.center, current);
        if (chebyshev.degree > 1)
            cheb_work.clear();
        double rho = chebyshev.radius / chebyshev.center;
        for (int step = 1; step < chebyshev.degree; ++step) {
            const double next = 1.0 / (2.0 * chebyshev.center / chebyshev.radius - rho);
            chebyshev_iteration<<<field_blocks, threads>>>(unknown_count, compact_yee, rhs.data(), current,
                                                           2.0 * next / chebyshev.radius, next * rho, previous);
            std::swap(current, previous);
            rho = next;
        }
        return current;
    }

    // The compact right-hand side in `rhs`, its storage form in `storage_rhs`.
    void build_rhs(const double* current, const double* extra, bool correction) {
        right_hand_side<<<blocks(field_count), threads>>>(field_count, unknown.data(), storage_owner.data(), e.data(),
                                                          curl.data(), current, current_scale.data(), extra, correction,
                                                          correction ? dt : 0.5 * dt, storage_rhs.data());
        if (dirichlet_count != 0)
            set_dirichlet<<<blocks(dirichlet_count), threads>>>(dirichlet_count, dirichlet_rows.data(),
                                                                dirichlet_values.data(), storage_rhs.data());
        compact_rhs<<<blocks(unknown_count), threads>>>(unknown_count, owner.data(), storage_rhs.data(),
                                                        fixed_offsets.data(), fixed_indices.data(),
                                                        fixed_coefficients.data(), rhs.data());
    }

    void validate_step(bool correction) const {
        const int invalid = downloaded_error.value();
        if (invalid == 1)
            throw std::runtime_error("Resident CUDA response entry outside the fixed pattern");
        if (invalid == 2)
            throw std::runtime_error("Resident CUDA Corr trajectory exceeds the four-node deposition envelope");
        if (invalid == 3)
            throw std::runtime_error("Invalid resident CUDA velocity correction factor");
        if (invalid == 4)
            throw std::runtime_error("Cannot reconstruct the first drift of a CUDA particle absorbed at a wall");
        if (correction && (use_fft || chebyshev.degree != 0)) {
            const CorrectorNorms& norms = downloaded_norms.value();
            const double tolerance = SLE_SOLVER_TOLERANCE;
            if (!std::isfinite(norms.rhs_square) || !std::isfinite(norms.error_square) ||
                norms.error_square > tolerance * tolerance * norms.rhs_square)
                throw std::runtime_error("Resident CUDA periodic corrector failed the FP64 residual check");
        }
    }

    const ResidentGrid grid;
    const Vector3I periods;
    const double dt, response_tolerance;
    const int field_count, cell_count, key_count, unknown_count, nonzeros;
    const bool has_nonperiodic, use_fft, matrix_free_open;
    const ChebyshevSchedule chebyshev;
    const bool has_imposed_e;
    bool predicted = false;
    const int wall_count, dirichlet_count, divergence_nonzeros;
    unsigned wall_mask = 0;
    int wall_faces = 0;
    const bool stencil, compact_predictor, mask_compact_response, active_response, padded_stencil, cache_magnetic;
    const int sparse_cutoff;
    const int reorder_interval;
    const bool sparse_direct_current;
    std::size_t steps = 0;
    const std::size_t matrix_entries;
    int packed_response_rows = 0;
    int charged_species_count = 0;
    DeviceBuffer<int> owner, unknown, response_offsets, response_columns, stencil_layout, stencil_columns;
    DeviceBuffer<int> padded_to_unknown, row_to_padded;
    DeviceBuffer<StencilColumnOffsets> stencil_offsets;
    DeviceBuffer<int> response_slot_offsets, irregular_response_slots, response_row_index;
    DeviceBuffer<int> response_row_flags, response_row_positions;
    DeviceBuffer<const int*> species_offsets;
    DeviceBuffer<ecsim_response::cuda::RegularPositions> regular_positions;
    DeviceBuffer<int> storage_owner, fixed_offsets, fixed_indices, dirichlet_rows;
    DeviceBuffer<double> fixed_coefficients, dirichlet_values;
    DeviceBuffer<double> electric_scale, electric_offset, magnetic_scale, current_scale, port_field, port_power;
    DeviceBuffer<char> response_mask;
    DeviceBuffer<ResidentWall> walls;
    DeviceBuffer<unsigned char> cylinder_nodes;
    DeviceBuffer<double> fixed, response, predictor_values;
    DeviceBuffer<float> response_fp32;
    DeviceBuffer<int> error;
    DeviceBuffer<ResidentFieldEnergies> field_energies_device;
    PinnedValue<ResidentFieldEnergies> downloaded_field_energies;
    DeviceBuffer<double> plane_scratch;
    DeviceBuffer<double> e, en, b, bn, ep;
    DeviceBuffer<double> external_e, external_b, damping, damping_energy, combined_e, combined_b;
    DeviceBuffer<double> curl, dynamic_term, fixed_term, storage_rhs, rhs, guess;
    DeviceBuffer<double> cheb_work;
    DeviceBuffer<CorrectorNorms> corrector_norms;
    PinnedValue<CorrectorNorms> downloaded_norms;
    PinnedValue<int> downloaded_error;
    PinnedValue<double> downloaded_port;
    DeviceBuffer<double> raw_predicted, current_predicted, current_total;
    // Scratch of corrector_pass(), allocated on the first pass.
    DeviceBuffer<double> trial_total, pass_rhs, pass_delta;
    DeviceBuffer<int> divergence_offsets, divergence_columns;
    DeviceBuffer<double> divergence_values, density_scale, charge_before, charge_after;
    // Density and second moments of one species for host diagnostics.
    DeviceBuffer<double> diagnostic;
    DeviceBuffer<ContinuityReduction> continuity_result;
    DeviceBuffer<unsigned char> curl_e_flags, curl_b_flags, identity_rows;
    const BinGrid bins;
    DeviceBuffer<int> heads, path_counts, path_offsets, path_order, path_reject_count;
    DeviceBuffer<unsigned char> scan_scratch;
    const YeeCurl curl_e, curl_b;
    const CompactYeeOperator compact_yee;
    std::unique_ptr<FieldSolver> corrector;
#ifdef BEREN_CUDA_CUFFT
    std::unique_ptr<fft_corrector::Solver> fft_solver;
#endif
    DeviceCsr divergence_csr;
    std::unique_ptr<FieldSolver> response_operator, predictor;
    std::vector<std::unique_ptr<DeviceSpecies>> species;
    ResidentStageProfile profile;
    std::unique_ptr<RhsStream> rhs_stream;
};

ResidentState::ResidentState(const ResidentInput& input, const std::vector<ResidentSpeciesInput>& species)
    : state_(std::make_unique<Storage>(input, species)) {
}

ResidentState::~ResidentState() = default;

void ResidentState::append_particles(int species, const std::vector<ResidentParticle>& particles) {
    if (particles.empty())
        return;
    DeviceSpecies& sp = *state_->species.at(species);
    if (particles.size() > static_cast<std::size_t>(max_resident_particles - sp.stored))
        throw std::length_error("Resident CUDA species exceeds the particle index range");
    sp.reserve(sp.stored + particles.size());
    upload_particles(sp.particles, sp.capacity, sp.stored, particles);
    sp.stored += static_cast<int>(particles.size());
    sp.alive += static_cast<int>(particles.size());
}

double ResidentState::apply_damping(double* damped_electric, double* damped_magnetic) {
    Storage& s = *state_;
    s.damping_energy.clear();
    damp_fields<<<blocks(s.field_count), threads>>>(s.field_count, s.damping.data(), s.e.data(), s.b.data(),
                                                    s.damping_energy.data());
    check(cudaGetLastError(), "damp resident CUDA fields");
    double loss = 0.0;
    s.damping_energy.download(&loss);
    if (damped_electric != nullptr)
        s.e.download(damped_electric);
    if (damped_magnetic != nullptr)
        s.b.download(damped_magnetic);
    return loss;
}

double ResidentState::step(bool correction, int corrector_passes, ResidentContinuity* continuity,
                           bool quadratic_predictor) {
    Storage& s = *state_;
    const unsigned storage_blocks = blocks(s.field_count), field_blocks = blocks(s.unknown_count);
    std::size_t predictor_iterations = 0, pass_iterations = 0, corrector_iterations = 0, particles = 0;
    s.profile.start_step();
    s.profile.begin(ResidentStage::setup);
    s.error.clear();
    s.response.clear();
    s.response_fp32.clear();
    s.raw_predicted.clear();
    s.current_predicted.clear();
    s.port_power.clear();
    ResponseOutput response_output{s.stencil ? s.unknown_count : 0,
                                         s.response_offsets.data(),
                                         s.response_slot_offsets.data(),
                                         s.irregular_response_slots.data(),
                                         s.regular_positions.data(),
                                         s.response.data(),
                                         s.response_fp32.data(),
                                         s.response_mask.data(),
                                         s.response_row_index.data(),
                                         s.packed_response_rows,
                                         s.raw_predicted.data(),
                                         s.error.data()};
    if (s.active_response) {
        response_output.row_mask = s.mask_compact_response ? s.response_mask.data() : nullptr;
        response_output.mask_rows = s.unknown_count;
        response_output.response_mask = nullptr;
    }
    if (s.rhs_stream) {
        const cudaStream_t stream = s.rhs_stream->stream;
        apply_curl<<<storage_blocks, threads, 0, stream>>>(s.field_count, s.curl_b, s.b.data(), 1.0, s.curl.data());
        if (correction)
            apply_curl_pair<<<storage_blocks, threads, 0, stream>>>(s.field_count, s.curl_e, s.curl_b, s.e.data(),
                                                                   -0.25 * s.dt * s.dt, s.dynamic_term.data());
        check(cudaGetLastError(), "assemble resident CUDA old-field terms");
        check(cudaEventRecord(s.rhs_stream->ready, stream), "record resident CUDA RHS event");
    }
    if (continuity != nullptr)
        s.measure_charge(s.charge_before);
    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.b.data(), 1.0, s.external_b.data(), s.combined_b.data());
    s.profile.end();
    for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
        s.profile.begin(ResidentStage::sort);
        DeviceSpecies& sp = *entry;
        particles += sp.alive;
        sp.current.clear();
        const double drift = sp.charge_to_mass == 0.0 || !correction ? s.dt : 0.5 * s.dt;
        s.drift_and_sort(sp, drift, correction, correction && sp.macro_charge != 0.0);
        s.profile.end();
        if (correction && sp.macro_charge != 0.0) {
            s.profile.begin(ResidentStage::j1);
            s.deposit_first_half(sp, drift);
            s.profile.end();
        }
    }
    s.profile.begin(ResidentStage::response);
    if (s.active_response)
        s.index_active_response_rows();
    s.assemble_response(response_output);
    s.profile.end();
    s.profile.begin(ResidentStage::predictor_setup);

    // I-M and the response share the coefficient slots of the predictor pattern.
    fold_predicted_current<<<storage_blocks, threads>>>(s.field_count, s.storage_owner.data(),
                                                        s.raw_predicted.data(), s.port_field.data(),
                                                        s.current_predicted.data(), s.port_power.data());
    if (!s.compact_predictor && s.matrix_entries != 0) {
        assemble_predictor<<<blocks(s.matrix_entries), threads>>>(
            s.matrix_entries, s.response_mask.data(), s.fixed.data(), s.response.data(), s.predictor_values.data());
    }
    if (s.has_imposed_e) {
        restrict_field<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.external_e.data(), s.guess.data());
        s.response_operator->multiply_device(s.guess.data(), s.fixed_term.data());
    }
    if (s.rhs_stream)
        check(cudaStreamWaitEvent(nullptr, s.rhs_stream->ready), "join resident CUDA RHS stream");
    else
        apply_curl<<<storage_blocks, threads>>>(s.field_count, s.curl_b, s.b.data(), 1.0, s.curl.data());
    s.predictor->update_device_values();
    // E' at the half step continues the line through the previous E' and E^n.
    s.profile.end();
    s.profile.begin(ResidentStage::predictor);
    s.solve_electric(*s.predictor, s.current_predicted.data(), s.has_imposed_e ? s.fixed_term.data() : nullptr, false,
                     s.ep.data(), &predictor_iterations);
    s.profile.end();
    s.profile.begin(ResidentStage::setup);
    s.predicted = true;
    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.ep.data(), 1.0, s.external_e.data(),
                                         s.combined_e.data());

    if (correction) {
        if (!s.rhs_stream) {
            // The storage RHS uses M E = -(dt^2/4) curlB(curlE(E)).
            apply_curl<<<storage_blocks, threads>>>(s.field_count, s.curl_e, s.e.data(), 1.0, s.storage_rhs.data());
            apply_curl<<<storage_blocks, threads>>>(s.field_count, s.curl_b, s.storage_rhs.data(), -0.25 * s.dt * s.dt,
                                                    s.dynamic_term.data());
        }
        s.profile.end();
        if (quadratic_predictor)
            s.quadratic_point_predictor(&pass_iterations);
        if (corrector_passes != 0) {
            s.profile.begin(ResidentStage::passes);
            for (int pass = 0; pass < corrector_passes; ++pass) {
                std::size_t iterations = 0;
                s.corrector_pass(&iterations);
                pass_iterations += iterations;
            }
            s.profile.end();
        }
        s.profile.begin(ResidentStage::push_j2);
        s.current_total.clear();
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
            DeviceSpecies& sp = *entry;
            if (sp.charge_to_mass == 0.0)
                continue;
            s.push_second_half<true>(sp, 0.5 * s.dt, sp.view(), sp.current.data());
            combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.current_total.data(), 1.0, sp.current.data(),
                                                 s.current_total.data());
        }
        s.profile.end();
        s.profile.begin(ResidentStage::corrector);
        s.solve_correction(&corrector_iterations);
        s.profile.end();
        s.profile.begin(ResidentStage::finish);
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
            DeviceSpecies& sp = *entry;
            const bool rescale = sp.macro_charge != 0.0 && sp.charge_to_mass != 0.0;
            if (rescale)
                work<<<storage_blocks, threads>>>(s.field_count, s.storage_owner.data(), s.e.data(), s.en.data(),
                                                  s.external_e.data(), sp.current.data(), s.current_scale.data(),
                                                  &sp.totals.data()->work);
            const bool account_walls = sp.wall_currents.data() != nullptr;
            if (account_walls)
                measure_wall_work<<<dim3(storage_blocks, s.wall_faces + 1), threads>>>(
                    s.field_count, s.storage_owner.data(), s.e.data(), s.en.data(), s.external_e.data(),
                    s.current_scale.data(), s.wall_current(sp), sp.totals.data());
            finish_totals<<<1, total_slots>>>(sp.totals.data(), sp.sums.data(), rescale, account_walls, s.dt,
                                              sp.pending_scale.data(), s.error.data());
        }
    } else {
        s.profile.end();
        s.profile.begin(ResidentStage::push_j2);
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
            DeviceSpecies& sp = *entry;
            if (sp.charge_to_mass != 0.0 && sp.stored != 0)
                push_point_current<<<blocks(sp.stored), threads>>>(
                    sp.view(), &sp.totals.data()->stored, s.grid, s.dt * sp.charge_to_mass, sp.point_current_charge,
                    sp.kinetic_scale, s.combined_e.data(), s.combined_b.data(), s.storage_owner.data(),
                    sp.point_current_charge != 0.0 ? sp.current.data() : nullptr, sp.sums.data());
            finish_totals<<<1, total_slots>>>(sp.totals.data(), sp.sums.data(), false, false, s.dt, sp.pending_scale.data(),
                                              s.error.data());
        }
        combine<<<storage_blocks, threads>>>(s.field_count, 2.0, s.ep.data(), -1.0, s.e.data(), s.en.data());
        apply_field_mask<<<storage_blocks, threads>>>(s.field_count, s.electric_scale.data(), s.electric_offset.data(),
                                                      s.en.data());
        s.profile.end();
        s.profile.begin(ResidentStage::finish);
    }

    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.e.data(), 1.0, s.en.data(), s.combined_e.data());
    if (!correction) {
        restrict_field<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.combined_e.data(), s.guess.data());
        s.response_operator->multiply_device(s.guess.data(), s.fixed_term.data());
    }
    advance_magnetic<<<storage_blocks, threads>>>(s.field_count, s.curl_e, s.combined_e.data(), s.b.data(), 0.5 * s.dt,
                                                  s.magnetic_scale.data(), s.bn.data());
    {
        const int active_nodes = (s.grid.active_end[0] - s.grid.active_start[0]) *
                                 (s.grid.active_end[1] - s.grid.active_start[1]) *
                                 (s.grid.active_end[2] - s.grid.active_start[2]);
        s.field_energies_device.clear();
        if (active_nodes > 0)
            reduce_field_energies<<<blocks(active_nodes), threads>>>(
                s.grid, s.e.data(), s.en.data(), s.b.data(), s.bn.data(), s.external_b.data(), s.external_e.data(),
                correction ? s.current_total.data() : nullptr, s.storage_owner.data(), s.current_scale.data(),
                s.field_energies_device.data());
    }
    check(cudaGetLastError(), "advance resident CUDA fields");
    s.profile.end();
    s.profile.begin(ResidentStage::download);
    s.downloaded_error.download(s.error.data());
    s.downloaded_port.download(s.port_power.data());
    s.downloaded_field_energies.download(s.field_energies_device.data());
    if (correction && (s.use_fft || s.chebyshev.degree != 0))
        s.downloaded_norms.download(s.corrector_norms.data());
    for (const std::unique_ptr<DeviceSpecies>& entry : s.species)
        entry->downloaded_totals.download(entry->totals.data());
    check(cudaStreamSynchronize(nullptr), "wait for resident CUDA step results");
    s.validate_step(correction);
    for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
        DeviceSpecies& sp = *entry;
        sp.host_totals = sp.downloaded_totals.value();
        sp.stored = sp.host_totals.stored;
        sp.alive = sp.stored - sp.host_totals.late_lost;
        sp.scale = sp.host_totals.scale;
        sp.scaled = sp.scale != 1.0 ? sp.stored : 0;
    }
    if (continuity != nullptr)
        *continuity = s.measure_continuity();
    s.e.swap(s.en);
    s.b.swap(s.bn);
    ++s.steps;
    s.profile.end();
    s.profile.report(predictor_iterations, pass_iterations, corrector_iterations, particles);
    return s.downloaded_port.value();
}

void ResidentState::download_fields(double* electric, double* magnetic, double* predictor, double* predicted_current) {
    Storage& s = *state_;
    s.e.download(electric);
    s.b.download(magnetic);
    if (predictor != nullptr)
        s.ep.download(predictor);
    if (predicted_current == nullptr)
        return;
    expand_current<<<blocks(s.field_count), threads>>>(s.field_count, s.storage_owner.data(), s.current_scale.data(),
                                                       s.current_predicted.data(), s.combined_e.data());
    check(cudaGetLastError(), "snapshot resident CUDA predictor current");
    s.combined_e.download(predicted_current);
}

void ResidentState::download_energy_response(double* field) {
    Storage& s = *state_;
    expand_energy_response<<<blocks(s.field_count), threads>>>(s.field_count, s.unknown.data(), s.fixed_term.data(),
                                                               s.combined_e.data());
    check(cudaGetLastError(), "snapshot resident CUDA energy response");
    s.combined_e.download(field);
}

namespace {
bool canonical_order(const ResidentParticle& a, const ResidentParticle& b) {
    return std::tie(a.position[0], a.position[1], a.position[2], a.velocity[0], a.velocity[1], a.velocity[2]) <
           std::tie(b.position[0], b.position[1], b.position[2], b.velocity[0], b.velocity[1], b.velocity[2]);
}
}   // namespace

void ResidentState::download_particles(int species, ResidentParticle* particles) const {
    const DeviceSpecies& sp = *state_->species.at(species);
    std::vector<double> planes(std::size_t(particle_planes) * sp.stored);
    for (int plane = 0; plane < particle_planes; ++plane)
        check(cudaMemcpy(planes.data() + std::size_t(plane) * sp.stored, sp.particles.data() + plane * sp.capacity,
                         std::size_t(sp.stored) * sizeof(double), cudaMemcpyDeviceToHost),
              "download resident CUDA particles");
    int next = 0;
    for (int i = 0; i < sp.stored; ++i) {
        if (std::isnan(planes[i]))
            continue;
        ResidentParticle& particle = particles[next++];
        const double scale = i < sp.scaled ? sp.scale : 1.0;
        for (int axis = 0; axis < 3; ++axis) {
            particle.position[axis] = planes[std::size_t(axis) * sp.stored + i];
            particle.velocity[axis] = scale * planes[std::size_t(3 + axis) * sp.stored + i];
        }
    }
    // The device sort places particles of one cell in arrival order; snapshots use a
    // canonical order so that host-side observers see the same population every run.
    std::sort(particles, particles + next, canonical_order);
}

void ResidentState::download_current(int species, double* current) {
    Storage& s = *state_;
    const DeviceSpecies& sp = *s.species.at(species);
    expand_current<<<blocks(s.field_count), threads>>>(s.field_count, s.storage_owner.data(), s.current_scale.data(),
                                                       sp.current.data(), s.combined_e.data());
    check(cudaGetLastError(), "snapshot resident CUDA deposited current");
    s.combined_e.download(current);
}

ResidentFieldEnergies ResidentState::field_energies() const {
    return state_->downloaded_field_energies.value();
}

void ResidentState::download_field_planes(const std::vector<int>& axes, const std::vector<int>& positions,
                                          double* electric, double* magnetic,
                                          const std::vector<double*>& species_currents) {
    if (axes.empty())
        return;
    Storage& s = *state_;
    std::vector<std::size_t> plane_counts(axes.size());
    std::size_t total_per_field = 0;
    for (std::size_t p = 0; p < axes.size(); ++p) {
        const int axis = axes[p];
        const int a0 = axis == 0 ? 1 : 0;
        const int a1 = axis == 2 ? 1 : 2;
        plane_counts[p] = std::size_t(s.grid.size[a0]) * s.grid.size[a1] * components;
        total_per_field += plane_counts[p];
    }
    struct TargetField {
        const double* device;
        double* host;
        bool is_current;
    };
    std::vector<TargetField> targets;
    if (electric != nullptr)
        targets.push_back({s.e.data(), electric, false});
    if (magnetic != nullptr)
        targets.push_back({s.b.data(), magnetic, false});
    for (std::size_t sp = 0; sp < species_currents.size(); ++sp)
        if (species_currents[sp] != nullptr)
            targets.push_back({s.species.at(sp)->current.data(), species_currents[sp], true});
    if (targets.empty() || total_per_field == 0)
        return;

    const std::size_t total_values = total_per_field * targets.size();
    s.plane_scratch.reserve(total_values);
    std::size_t offset = 0;
    for (const TargetField& target : targets) {
        for (std::size_t p = 0; p < axes.size(); ++p) {
            const int axis = axes[p];
            const int position = positions[p];
            if (position >= 0 && position < s.grid.size[axis])
                pack_field_plane<<<blocks(plane_counts[p]), threads>>>(
                    s.grid, axis, position, target.device,
                    target.is_current ? s.storage_owner.data() : nullptr,
                    target.is_current ? s.current_scale.data() : nullptr,
                    s.plane_scratch.data() + offset);
            offset += plane_counts[p];
        }
    }
    check(cudaGetLastError(), "pack resident CUDA field planes");
    std::vector<double> host_buffer(total_values);
    s.plane_scratch.download(host_buffer.data(), total_values);

    offset = 0;
    for (const TargetField& target : targets) {
        for (std::size_t p = 0; p < axes.size(); ++p) {
            const int axis = axes[p];
            const int position = positions[p];
            if (position >= 0 && position < s.grid.size[axis]) {
                const int a0 = axis == 0 ? 1 : 0;
                const int a1 = axis == 2 ? 1 : 2;
                const int n0 = s.grid.size[a0], n1 = s.grid.size[a1];
                const double* src = host_buffer.data() + offset;
                for (int i0 = 0; i0 < n0; ++i0) {
                    int coords[3];
                    coords[axis] = position;
                    coords[a0] = i0;
                    for (int i1 = 0; i1 < n1; ++i1) {
                        coords[a1] = i1;
                        const int dst_base = coords[0] * s.grid.strides[0] + coords[1] * s.grid.strides[1] +
                                             coords[2] * s.grid.strides[2];
                        const std::size_t src_base = (std::size_t(i0) * n1 + i1) * components;
                        target.host[dst_base] = src[src_base];
                        target.host[dst_base + 1] = src[src_base + 1];
                        target.host[dst_base + 2] = src[src_base + 2];
                    }
                }
            }
            offset += plane_counts[p];
        }
    }
}

void ResidentState::download_density(int species, double* density) {
    Storage& s = *state_;
    const DeviceSpecies& sp = *s.species.at(species);
    const std::size_t nodes = std::size_t(s.field_count) / components;
    s.diagnostic.reserve(6 * nodes);
    s.diagnostic.clear();
    if (sp.macro_charge != 0.0 && sp.stored != 0)
        deposit_charge<<<blocks(sp.stored), threads>>>(sp.view(), sp.stored, s.grid, s.periods, sp.macro_charge,
                                                       s.diagnostic.data());
    check(cudaGetLastError(), "deposit resident CUDA diagnostic density");
    s.diagnostic.download(density, nodes);
}

void ResidentState::download_second_moments(int species, const std::vector<int>& axes, const std::vector<int>& positions,
                                            const Vector3R& center, double* moments) {
    Storage& s = *state_;
    const DeviceSpecies& sp = *s.species.at(species);
    MomentPlanes planes{};
    if (axes.size() != positions.size() || axes.size() > std::size_t(MomentPlanes::capacity))
        throw std::invalid_argument("Resident CUDA second moments support at most 16 planes");
    planes.count = static_cast<int>(axes.size());
    for (int i = 0; i < planes.count; ++i) {
        planes.axis[i] = axes[i];
        planes.position[i] = positions[i];
    }
    const std::size_t entries = 6 * (std::size_t(s.field_count) / components);
    s.diagnostic.reserve(entries);
    s.diagnostic.clear();
    if (sp.charge_to_mass != 0.0 && sp.stored != 0)
        deposit_second_moments<<<blocks(sp.stored), threads>>>(sp.view(), sp.stored, sp.scaled, sp.scale, s.grid,
                                                               sp.macro_charge / sp.charge_to_mass, center, planes,
                                                               s.diagnostic.data());
    check(cudaGetLastError(), "deposit resident CUDA second moments");
    s.diagnostic.download(moments, entries);
}

void ResidentState::download_spectrum(int species, std::vector<int>& counts, double& minimum, double& maximum) {
    Storage& s = *state_;
    const DeviceSpecies& sp = *s.species.at(species);
    counts.assign(spectrum_bins, 0);
    minimum = std::numeric_limits<double>::max();
    maximum = std::numeric_limits<double>::lowest();
    if (sp.stored == 0)
        return;
    DeviceBuffer<unsigned long long> range(2);
    const unsigned long long initial[2] = {~0ull, 0ull};
    range.upload(initial);
    energy_range<<<blocks(sp.stored), threads>>>(sp.view(), sp.stored, sp.scaled, sp.scale, sp.kinetic_scale,
                                                 range.data());
    unsigned long long bits[2];
    range.download(bits);
    if (bits[0] == ~0ull)
        return;
    minimum = __builtin_bit_cast(double, bits[0]);
    maximum = __builtin_bit_cast(double, bits[1]);
    if (minimum == maximum) {
        minimum -= 0.1;
        maximum += 0.1;
    }
    DeviceBuffer<int> device_counts(spectrum_bins);
    device_counts.clear();
    energy_histogram<<<blocks(sp.stored), threads>>>(sp.view(), sp.stored, sp.scaled, sp.scale, sp.kinetic_scale,
                                                     minimum, (maximum - minimum) / spectrum_bins, device_counts.data());
    check(cudaGetLastError(), "resident CUDA energy spectrum");
    device_counts.download(counts.data());
}

Vector3R ResidentState::kinetic_components(int species) const {
    const DeviceSpecies& sp = *state_->species.at(species);
    const double factor = sp.scale * sp.scale;
    return factor * Vector3R(sp.host_totals.kinetic_components[0], sp.host_totals.kinetic_components[1],
                             sp.host_totals.kinetic_components[2]);
}

int ResidentState::particle_count(int species) const {
    return state_->species.at(species)->alive;
}

double ResidentState::wall_work() const {
    double result = 0.0;
    for (const std::unique_ptr<DeviceSpecies>& species : state_->species)
        result += species->host_totals.wall_work;
    return result;
}

ResidentWallEvents ResidentState::wall_events(int species) const {
    const DeviceSpecies& sp = *state_->species.at(species);
    ResidentWallEvents events{};
    for (int face = 0; face < static_cast<int>(Face::Count); ++face) {
        events.lost[face] = sp.host_totals.lost[face];
        events.reflected[face] = sp.host_totals.reflected[face];
        events.lost_energy[face] = sp.host_totals.lost_energy[face] + sp.host_totals.late_lost_energy[face];
    }
    return events;
}
}   // namespace ecsim_cuda
