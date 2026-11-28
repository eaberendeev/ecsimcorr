#include <algorithm>
#include <cmath>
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
#include "cuda_resident.h"
#include "cuda_yee_stencil.h"
#include "include/config.h"
#include "particles/boris_velocity.h"
#include "response/cuda_response.h"
#include "runtime/env_options.h"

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

__device__ PointStencil linear_stencil(const Vector3R& position, const ResidentGrid& grid) {
    const Vector3R coord = normalized(position, grid);
    PointStencil stencil{};
    Vector3I storage;
    for (int axis = 0; axis < 3; ++axis) {
        const int origin = static_cast<int>(floor(coord[axis]));
        const double shifted = coord[axis] - 0.5;
        const int offset = shifted < origin ? -1 : 0;
        const double fraction = coord[axis] - origin;
        const double shifted_fraction = shifted - (origin + offset);
        stencil.weights[0][axis][0] = 1.0 - fraction;
        stencil.weights[0][axis][1] = fraction;
        stencil.weights[1][axis][0] = 1.0 - shifted_fraction;
        stencil.weights[1][axis][1] = shifted_fraction;
        stencil.shifted_origin_offset[axis] = offset;
        storage[axis] = origin + GHOST_CELLS;
    }
    stencil.base = storage.dot(grid.strides);
    return stencil;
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
    double lost_energy[6];
    double late_lost_energy[6];
    int lost[6];
    int reflected[6];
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
    double* current;
    int* error;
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

__device__ bool outside_plane(Face face, const Vector3R& point, const ResidentGrid& grid, double eps = 0.0) {
    const int direction = static_cast<int>(face);
    const int axis = direction / 2;
    return direction % 2 == 0 ? point[axis] < grid.lower[axis] + eps : point[axis] >= grid.upper[axis] - eps;
}

__device__ bool inside_box(const Vector3R& point, const ResidentGrid& grid) {
    bool inside = true;
    for (int direction = 0; direction < 6; ++direction)
        inside &= !outside_plane(static_cast<Face>(direction), point, grid);
    return inside;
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
    if (face != Face::UNAVAILABLE) {
        hit = start + first * (end - start);
        const int direction = static_cast<int>(face);
        const int axis = direction / 2;
        hit[axis] = direction % 2 == 0 ? grid.lower[axis] : grid.upper[axis];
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
        if (!outside_plane(wall.face, end, grid, eps))
            continue;
        bool other_face = false;
        if (wall.reflects_electrons)
            for (int direction = 0; direction < 6; ++direction) {
                const Face other = static_cast<Face>(direction);
                other_face |= other != wall.face && outside_plane(other, end, grid, eps);
            }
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

struct WallTransport {
    const ResidentWall* walls;
    int count;
    unsigned mask;
    bool electron;
    bool follow_path;
    double mass;
};

enum class WallOutcome { reflected, absorbed, removed };

// A path that ends outside the box: deposit its legs, mirror or drop the particle.
// The velocity flip of a reflected particle is left to the caller.
__device__ WallOutcome finish_wall_path(Vector3R& position, const Vector3R& velocity, const Vector3R& start,
                                        const Vector3R& trial, const ResidentGrid& grid, const Vector3I& periods,
                                        const WallTransport& transport, double macro_charge, double dt, double* current,
                                        int* error, int& face) {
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
        reflected = inside_box(position, grid);
    }
    if (current != nullptr) {
        if (hit != Face::UNAVAILABLE && reflected) {
            deposit_path(start, point, grid, periods, macro_charge, dt, current, error);
            deposit_path(point, reflected_end, grid, periods, macro_charge, dt, current, error);
        } else {
            if (hit != Face::UNAVAILABLE) {
                const int direction = static_cast<int>(hit);
                const int axis = direction / 2;
                point[axis] += (direction % 2 == 0 ? -0.5 : 0.5) * grid.cell_size[axis];
            }
            deposit_path(start, point, grid, periods, macro_charge, dt, current, error);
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
                           const BinGrid& bins, int* error) {
    const Vector3R start = end - args.drift * velocity;
    Vector3I origin;
    if (!path_origin(normalized(start, args.grid), normalized(end, args.grid), origin)) {
        atomicExch(error, 2);
        return -1;
    }
    return path_bin(origin, bins);
}

// Drift every stored particle, settle its walls, and count its sort key.
// The sort recomputes the same drift, so only wall-resolved particles store a state here.
__global__ void classify_particles(ParticleView particles, int count, int scaled, const double* scale,
                                   const BEREN_CUDA_GRID_PARAMETER DriftArguments args, double* current, int* keys,
                                   int* counts, SpeciesTotals* totals, int* error) {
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
    if (!args.has_walls || inside_box(position, args.grid)) {
        key = particle_key(linear_stencil(position, args.grid));
    } else {
        int face = -1;
        const WallOutcome outcome = finish_wall_path(position, velocity, start, trial, args.grid, args.periods,
                                                     args.transport, args.macro_charge, args.dt, current, error, face);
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
__global__ void sort_particles(ParticleView from, ParticleView to, int count, int scaled, const double* scale,
                               const BEREN_CUDA_GRID_PARAMETER DriftArguments args, const int* keys, const int* offsets,
                               int* heads, unsigned char* settled, PushSums* sums, BinGrid bins, int* path_keys,
                               int* path_counts, int* error) {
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
        settled[slot] = final;
        if (sums != nullptr)
            for (int axis = 0; axis < 3; ++axis)
                contribution.components[axis] = args.kinetic_scale * velocity[axis] * velocity[axis];
        if (path_keys != nullptr) {
            path_key = final ? -1 : path_bin_of(position, velocity, args, bins, error);
            path_keys[slot] = path_key;
        }
    }
    if (path_key >= 0)
        warp_reserve(path_counts, path_key);
    if (sums != nullptr)
        add_push_sums<threads>(contribution, sums);
}

struct PushArguments {
    const double* electric;
    const double* magnetic;
    double dt_qm;
    PushSums* sums;
    SpeciesTotals* totals;
};

// Second half-step: advance the velocity at the sorted position, drift, and bin the path.
// Paths that reach a wall are deposited here; the rest wait for their bin.
__global__ void push_particles(ParticleView particles, const int* stored,
                               const BEREN_CUDA_GRID_PARAMETER DriftArguments args, PushArguments push, BinGrid bins,
                               int* keys, int* counts, double* current, int* error) {
    const int i = thread_index();
    PushSums sums{};
    int key = -1;
    if (i < *stored) {
        const ResidentGrid& grid = args.grid;
        Vector3R position = particles.position(i);
        const Vector3R velocity = particles.velocity(i);
        const PointStencil stencil = linear_stencil(position, grid);
        // The ECSIM-Corr force: the weights of the short-path Esirkepov current.
        const Vector3R coord = normalized(position, grid);
        const Vector3I origin(static_cast<int>(floor(coord[0])), static_cast<int>(floor(coord[1])),
                              static_cast<int>(floor(coord[2])));
        const Vector3R e =
            gather_compatible_electric(push.electric, stencil, quadratic_across(coord, origin), grid.strides);
        const Vector3R b = gather<true>(push.magnetic, stencil, grid.strides);
        Vector3R next = borisPusher::updated_velocity(velocity, push.dt_qm, e, b);
        sums.power = 0.5 * args.macro_charge * (velocity + next).dot(e);
        sums.kinetic = args.kinetic_scale * next.squaredNorm();
        const Vector3R start = position;
        const Vector3R end = position + args.drift * next;
        position = wrap(end, grid, args.periods);
        bool survives = true;
        if (args.has_walls && !inside_box(position, grid)) {
            int face = -1;
            const WallOutcome outcome = finish_wall_path(position, next, start, end, grid, args.periods, args.transport,
                                                         args.macro_charge, args.dt, current, error, face);
            survives = outcome == WallOutcome::reflected;
            if (survives) {
                next[2] = -next[2];
                atomicAdd(&push.totals->reflected[face], 1);
            } else {
                // The energy of a lost particle is counted after the velocity correction.
                if (outcome == WallOutcome::absorbed) {
                    atomicAdd(&push.totals->lost[face], 1);
                    atomicAdd(&push.totals->late_lost_energy[face], args.kinetic_scale * next.squaredNorm());
                }
                atomicAdd(&push.totals->late_lost, 1);
            }
            if (survives)
                particles.store(i, position, next);
            else
                particles.remove(i);
        } else {
            particles.store(i, position, next);
            key = path_bin_of(position, next, args, bins, error);
        }
        if (survives)
            for (int axis = 0; axis < 3; ++axis) sums.components[axis] = args.kinetic_scale * next[axis] * next[axis];
        keys[i] = key;
    }
    if (key >= 0)
        warp_reserve(counts, key);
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

// Shape2 with both branches evaluated, so a warp of mixed distances stays converged.
__device__ double path_weight(double distance) {
    const double d = fabs(distance);
    const double inner = 0.75 - d * d;
    const double outer = (d - 1.5) * (d - 1.5) * 0.5;
    return d <= 0.5 ? inner : (d < 1.5 ? outer : 0.0);
}

__device__ int brick_index(int component, int x, int y, int z) {
    return ((component * brick_side + x) * brick_side + y) * brick_depth + z;
}

__device__ void stage_path(PathStage& stage, int q, const Vector3I& origin, const Vector3R& a, const Vector3R& b,
                           const Vector3R& scale) {
#pragma unroll
    for (int axis = 0; axis < 3; ++axis) {
        double prefix = 0.0;
#pragma unroll
        for (int n = 0; n < path_nodes; ++n) {
            const double node = origin[axis] + n;
            const double wa = path_weight(node - a[axis]);
            const double wb = path_weight(node - b[axis]);
            stage.before[axis][n][q] = wa;
            stage.after[axis][n][q] = wb;
            if (n < path_planes) {
                prefix -= scale[axis] * (wb - wa);
                stage.longitudinal[axis][n][q] = prefix;
            }
        }
    }
}

// The bins of a tile run along z; each block owns a brick of their envelopes and every warp
// reduces whole bins. The two diagonal 4x4 blocks of every 8x8 product hold the two
// transverse terms of the Esirkepov current.
__global__ void __launch_bounds__(tile_threads, 4)
    deposit_bins(ParticleView particles, const int* order, const int* offsets,
                 const BEREN_CUDA_GRID_PARAMETER DriftArguments args, BinGrid bins, double* current, int* error) {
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
                Vector3I actual;
                own = path_origin(a, b, actual) && actual[0] == origin[0] && actual[1] == origin[1] &&
                      actual[2] == origin[2];
                if (own)
                    stage_path(stage, lane, origin, a, b, scale);
                else
                    deposit_path(start, end, grid, args.periods, args.macro_charge, args.dt, current, error);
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

constexpr int max_response_species = 4;

struct ResponseSpecies {
    ParticleView particles;
    const int* offsets;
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

__device__ void stage_response(ResponseLane& stage, int q, const ResponseSpecies& species, int p,
                               const ResidentGrid& grid, const double* magnetic, double half_dt) {
    const Vector3R position = species.particles.position(p);
    const PointStencil stencil = linear_stencil(position, grid);
    const Vector3R field = species.half_qmdt * gather<true>(magnetic, stencil, grid.strides);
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
                stage_response(stage, lane, species, chunk + lane, grid, magnetic, half_dt);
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
    __syncthreads();
    const int warp = threadIdx.x / warp_size;
    ResponseLane& stage = cell_data.lanes[warp];
    OctantResponse lower{}, upper{};
    accumulate_octant(lower, stage, list, cell * support_groups + warp, grid, magnetic, half_dt);
    accumulate_octant(upper, stage, list, cell * support_groups + warp + response_warps, grid, magnetic, half_dt);
    for (int turn = 0; turn < response_warps; ++turn) {
        if (turn == warp) {
            merge_octant(lower, cell_data, warp);
            merge_octant(upper, cell_data, warp + response_warps);
        }
        __syncthreads();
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
            atomicAdd(output.coefficients + std::size_t(canonical) * output.stencil_rows + cell_data.owners[r], value);
        else
            atomicAdd(output.coefficients + cell_data.row_base[r] + slot, value);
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
                          double half_dt, int cell_count, ResponseOutput output) {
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
    if (population == 0 || population > sparse_cell_population)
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
        accumulate_octant(result, cell_data.stage, list, cell * support_groups + group, grid, magnetic, half_dt);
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
                        atomicAdd(output.coefficients + std::size_t(canonical) * output.stencil_rows + r, value);
                    else
                        atomicAdd(output.coefficients + output.row_offsets[r] + slot, value);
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

__global__ void filtered_power(int count, const int* storage_owner, const double* port_field, const double* current,
                               double* result) {
    const int i = thread_index();
    if (i < count && storage_owner[i] == i && port_field[i] != 0.0)
        atomicAdd(result, port_field[i] * current[i]);
}

__global__ void fold_current(int count, const int* storage_owner, const double* raw, double* current) {
    const int i = thread_index();
    if (i < count && raw[i] != 0.0)
        atomicAdd(current + storage_owner[i], raw[i]);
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
__global__ void finish_totals(SpeciesTotals* totals, const PushSums* sums, bool rescale, double dt,
                              double* pending_scale, int* error) {
    using Reduction = cub::BlockReduce<PushSums, total_slots>;
    __shared__ Reduction::TempStorage temp;
    const PushSums total = Reduction(temp).Reduce(sums[threadIdx.x], SumPush{});
    if (threadIdx.x != 0)
        return;
    totals->power = total.power;
    totals->kinetic = total.kinetic;
    for (int axis = 0; axis < 3; ++axis) totals->kinetic_components[axis] = total.components[axis];
    if (!rescale || total.kinetic <= 0.0)
        return;
    const double lambda = sqrt(1.0 + dt * (totals->work - total.power) / total.kinetic);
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
        const std::size_t next = std::min<std::size_t>(max_resident_particles, std::max(count, 2 * capacity));
        DeviceBuffer<double> grown(particle_planes * next);
        for (int plane = 0; plane < particle_planes && capacity != 0; ++plane)
            check(cudaMemcpy(grown.data() + plane * next, particles.data() + plane * capacity,
                             std::size_t(stored) * sizeof(double), cudaMemcpyDeviceToDevice),
                  "grow resident CUDA population");
        particles.swap(grown);
        spare.reserve(particle_planes * next);
        keys.reserve(next);
        path_keys.reserve(next);
        settled.reserve(next);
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
    DeviceBuffer<int> keys, path_keys;
    DeviceBuffer<unsigned char> settled;
    DeviceBuffer<double> current;
    DeviceBuffer<int> counts, offsets;
    DeviceBuffer<SpeciesTotals> totals;
    DeviceBuffer<PushSums> sums;
    DeviceBuffer<double> pending_scale;
    SpeciesTotals host_totals{};
};

}   // namespace

struct ResidentState::Storage {
    Storage(const ResidentInput& input, const std::vector<ResidentSpeciesInput>& initial_species)
        : grid(input.grid),
          periods(input.periods),
          dt(input.dt),
          field_count(grid.field_count),
          cell_count(field_count / components),
          key_count(cell_count * support_groups),
          unknown_count(input.correction.rows),
          nonzeros(input.response_offsets[unknown_count]),
          has_nonperiodic(periods[0] == 0 || periods[1] == 0 || periods[2] == 0),
          has_imposed_e(std::count(input.imposed_electric, input.imposed_electric + field_count, 0.0) != field_count),
          wall_count(static_cast<int>(input.walls.size())),
          dirichlet_count(input.boundary.dirichlet_count),
          divergence_nonzeros(input.divergence.rows == 0 ? 0 : input.divergence.offsets[input.divergence.rows]),
          stencil(!input.response_columns->row_layout.empty()),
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
          response_mask(matrix_entries),
          walls(wall_count),
          fixed(matrix_entries),
          response(matrix_entries),
          predictor_values(matrix_entries),
          error(1),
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
          raw_predicted(field_count),
          current_predicted(field_count),
          current_total(field_count),
          divergence_offsets(input.divergence.rows == 0 ? 0 : input.divergence.rows + 1),
          divergence_columns(divergence_nonzeros),
          divergence_values(divergence_nonzeros),
          density_scale(input.divergence.rows),
          curl_e_flags(field_count),
          curl_b_flags(field_count),
          bins{{grid.size[0] + 4, grid.size[1] + 4, grid.size[2] + 4},
               (grid.size[0] + 4) * (grid.size[1] + 4) * (grid.size[2] + 4)},
          heads(std::max(key_count, bins.count)),
          path_counts(bins.count + 1),
          path_offsets(bins.count + 1),
          curl_e(yee_curl<1>(grid.strides, periods, grid.cell_size, curl_e_flags.data())),
          curl_b(yee_curl<-1>(grid.strides, periods, grid.cell_size, curl_b_flags.data())),
          corrector(std::make_unique<FieldSolver>(input.correction.rows, input.correction.offsets,
                                                  input.correction.columns, input.correction.values,
                                                  input.mixed_precision)),
          divergence_csr{input.divergence.rows, divergence_nonzeros, divergence_offsets.data(),
                         divergence_columns.data(), divergence_values.data()} {
        if (grid.size[0] > 65535 || grid.size[1] > 65535)
            throw std::invalid_argument("Resident CUDA tiles need fewer than 65536 storage cells along x and y");
        if (key_count >= final_key)
            throw std::invalid_argument("Resident CUDA sort keys exceed the key range");
        check(cudaFuncSetAttribute(deposit_bins, cudaFuncAttributeMaxDynamicSharedMemorySize, sizeof(PathTile)),
              "configure resident CUDA path bins");
        check(cudaFuncSetAttribute(assemble_cells, cudaFuncAttributeMaxDynamicSharedMemorySize, sizeof(ResponseCell)),
              "configure resident CUDA response cells");
        owner.upload(input.unknown_to_storage);
        unknown.upload(input.storage_to_unknown);
        storage_owner.upload(input.boundary.storage_owner);
        fixed_offsets.upload(input.boundary.fixed_columns.offsets);
        fixed_indices.upload(input.boundary.fixed_columns.columns);
        fixed_coefficients.upload(input.boundary.fixed_columns.values);
        dirichlet_rows.upload(input.boundary.dirichlet_rows);
        dirichlet_values.upload(input.boundary.dirichlet_values);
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
        for (const ResidentWall& wall : input.walls) wall_mask |= 1u << static_cast<int>(wall.face);
        response_offsets.upload(input.response_offsets);

        response_slot_offsets.upload(input.response_slots->offsets.data());
        irregular_response_slots.upload(input.response_slots->slots.data());
        regular_positions.upload(input.regular_response_positions);
        predictor_values.clear();
        // Entry of every CSR position in the device layout of the predictor pattern.
        std::vector<int> entries(nonzeros);
        if (stencil) {
            const std::vector<int>& row_layout = input.response_columns->row_layout;
            std::vector<int> layout(unknown_count);
            int explicit_rows = 0;
            for (int row = 0; row < unknown_count; ++row)
                layout[row] = row_layout[row] < 0 ? row_layout[row] : explicit_rows++;
            std::vector<int> columns(std::size_t(response_stencil_slots) * explicit_rows, -1);
            std::fill(entries.begin(), entries.end(), -1);
            for (int row = 0; row < unknown_count; ++row) {
                const int begin = input.response_offsets[row], length = input.response_offsets[row + 1] - begin;
                const int irregular = input.response_slots->offsets[row];
                for (int slot = 0; slot < response_stencil_slots; ++slot) {
                    const int position =
                        irregular < 0 ? (slot < length ? slot : -1) : input.response_slots->slots[irregular + slot];
                    if (position < 0)
                        continue;
                    entries[begin + position] = slot * unknown_count + row;
                    if (layout[row] >= 0)
                        columns[std::size_t(slot) * explicit_rows + layout[row]] =
                            input.response_csr_columns[begin + position];
                }
            }
            if (std::count(entries.begin(), entries.end(), -1) != 0)
                throw std::logic_error("Resident CUDA predictor pattern has entries outside the regular stencil");
            stencil_layout.upload(layout.data());
            stencil_columns.reserve(columns.size());
            stencil_columns.upload(columns.data(), columns.size());
            stencil_offsets.upload(&input.response_columns->by_component);
            const DeviceStencilPattern pattern{unknown_count, stencil_layout.data(), explicit_rows,
                                               stencil_columns.data(), stencil_offsets.data()};
            response_operator = std::make_unique<FieldSolver>(pattern, response.data(), false);
            predictor = std::make_unique<FieldSolver>(pattern, predictor_values.data(), input.mixed_precision);
        } else {
            for (int i = 0; i < nonzeros; ++i) entries[i] = i;
            response_columns.upload(input.response_csr_columns);
            DeviceCsr csr{unknown_count, nonzeros, response_offsets.data(), response_columns.data(), response.data()};
            response_operator = std::make_unique<FieldSolver>(csr, false);
            csr.values = predictor_values.data();
            predictor = std::make_unique<FieldSolver>(csr, input.mixed_precision);
        }
        std::vector<double> fixed_values(matrix_entries, 0.0);
        for (int i = 0; i < input.fixed_count; ++i)
            fixed_values[entries[input.fixed_positions[i]]] = input.fixed_values[i];
        fixed.upload(fixed_values.data());
        std::vector<char> mask(matrix_entries, 0);
        for (int i = 0; i < nonzeros; ++i) mask[entries[i]] = input.boundary.response_mask[i];
        response_mask.upload(mask.data());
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
                                            std::max(key_count, bins.count) + 1),
              "size resident CUDA particle sort scan");
        scan_scratch.reserve(bytes);
    }

    DriftArguments drift_arguments(const DeviceSpecies& sp, double drift, bool deposit) const {
        return {grid,
                periods,
                drift,
                dt,
                sp.macro_charge,
                sp.kinetic_scale,
                {walls.data(), wall_count, wall_mask, sp.electron, deposit && sp.charge_to_mass != 0.0, sp.mass},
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
        reset_totals<<<1, total_slots>>>(sp.totals.data(), sp.sums.data());
        sp.counts.clear();
        heads.clear();
        const DriftArguments args = drift_arguments(sp, drift, deposit_walls);
        double* wall_current = deposit_walls && sp.macro_charge != 0.0 ? sp.current.data() : nullptr;
        if (sp.stored != 0) {
            classify_particles<<<blocks(sp.stored), threads>>>(sp.view(), sp.stored, sp.scaled, sp.pending_scale.data(),
                                                               args, wall_current, sp.keys.data(), sp.counts.data(),
                                                               sp.totals.data(), error.data());
            check(cudaGetLastError(), "classify resident CUDA particles");
        }
        std::size_t bytes = scan_scratch.capacity();
        check(cub::DeviceScan::ExclusiveSum(scan_scratch.data(), bytes, sp.counts.data(), sp.offsets.data(),
                                            key_count + 1),
              "scan resident CUDA particle keys");
        if (sp.stored != 0) {
            const ParticleView to{sp.spare.data(), sp.capacity};
            if (bin_paths)
                path_counts.clear();
            sort_particles<<<blocks(sp.stored), threads>>>(
                sp.view(), to, sp.stored, sp.scaled, sp.pending_scale.data(), args, sp.keys.data(), sp.offsets.data(),
                heads.data(), sp.settled.data(), sp.charge_to_mass == 0.0 ? sp.sums.data() : nullptr, bins,
                bin_paths ? sp.path_keys.data() : nullptr, path_counts.data(), error.data());
            check(cudaGetLastError(), "sort resident CUDA particles");
            sp.particles.swap(sp.spare);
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
        deposit_bins<<<tiles, tile_threads, sizeof(PathTile)>>>(view, path_order.data(), path_offsets.data(), args,
                                                                bins, current, error.data());
        check(cudaGetLastError(), "deposit resident CUDA path bins");
    }

    void deposit_first_half(DeviceSpecies& sp, double drift) {
        if (sp.stored != 0)
            deposit_binned_paths(sp, drift_arguments(sp, drift, true));
    }

    void push_second_half(DeviceSpecies& sp, double drift) {
        push_second_half(sp, drift, sp.view(), sp.current.data(), sp.totals.data(), sp.sums.data());
    }

    // Push the particles in `view` with the species' arguments, accumulating into the given
    // current, totals and sums. The totals must hold the stored count of `view`.
    void push_second_half(DeviceSpecies& sp, double drift, ParticleView view, double* current, SpeciesTotals* totals,
                          PushSums* sums) {
        if (sp.stored == 0)
            return;
        const DriftArguments args = drift_arguments(sp, drift, true);
        const PushArguments push{combined_e.data(), combined_b.data(), dt * sp.charge_to_mass, sums, totals};
        path_counts.clear();
        push_particles<<<blocks(sp.stored), threads>>>(view, &totals->stored, args, push, bins, sp.path_keys.data(),
                                                       path_counts.data(), current, error.data());
        check(cudaGetLastError(), "push resident CUDA particles");
        deposit_binned_paths(sp, args, view, current, &totals->stored);
    }

    // One ECSIM-Corr corrector pass (as SimulationEcsimCorr::refine_predicted_field): push a
    // copy of every species through the second half-path in E', deposit its current only,
    // and solve (I-M+L) dE = (I-M) (E^n/2 - E') + b/2 for that current; E' += dE.
    // The particles keep x^{n+1/2}, v^n. Needs dynamic_term = M E^n.
    void corrector_pass() {
        const unsigned storage_blocks = blocks(field_count), field_blocks = blocks(unknown_count);
        trial_current.reserve(field_count);
        trial_total.reserve(field_count);
        pass_storage.reserve(field_count);
        pass_rhs.reserve(unknown_count);
        pass_delta.reserve(unknown_count);
        trial_totals.reserve(1);
        trial_sums.reserve(total_slots);
        trial_total.clear();
        for (const std::unique_ptr<DeviceSpecies>& entry : species) {
            DeviceSpecies& sp = *entry;
            if (sp.charge_to_mass == 0.0 || sp.stored == 0)
                continue;
            for (int plane = 0; plane < particle_planes; ++plane)
                check(cudaMemcpy(sp.spare.data() + plane * sp.capacity, sp.particles.data() + plane * sp.capacity,
                                 std::size_t(sp.stored) * sizeof(double), cudaMemcpyDeviceToDevice),
                      "copy resident CUDA particles for a corrector pass");
            check(cudaMemcpy(trial_current.data(), sp.current.data(), std::size_t(field_count) * sizeof(double),
                             cudaMemcpyDeviceToDevice),
                  "copy resident CUDA first half-path current");
            check(cudaMemcpy(trial_totals.data(), sp.totals.data(), sizeof(SpeciesTotals), cudaMemcpyDeviceToDevice),
                  "copy resident CUDA species totals");
            trial_sums.clear();
            push_second_half(sp, 0.5 * dt, ParticleView{sp.spare.data(), sp.capacity}, trial_current.data(),
                             trial_totals.data(), trial_sums.data());
            combine<<<storage_blocks, threads>>>(field_count, 1.0, trial_total.data(), 1.0, trial_current.data(),
                                                 trial_total.data());
        }
        build_rhs(trial_total.data(), dynamic_term.data(), true);
        combine<<<storage_blocks, threads>>>(field_count, 0.5, e.data(), -1.0, ep.data(), pass_storage.data());
        restrict_field<<<field_blocks, threads>>>(unknown_count, owner.data(), pass_storage.data(), guess.data());
        corrector->multiply_device(guess.data(), pass_rhs.data());
        combine<<<field_blocks, threads>>>(unknown_count, 1.0, pass_rhs.data(), 0.5, rhs.data(), pass_rhs.data());
        pass_delta.clear();
        predictor->solve_device(pass_rhs.data(), pass_delta.data(), SLE_SOLVER_MAX_ITERATIONS, SLE_SOLVER_TOLERANCE);
        add_prolonged<<<storage_blocks, threads>>>(field_count, unknown.data(), pass_delta.data(),
                                                   electric_scale.data(), ep.data());
        combine<<<storage_blocks, threads>>>(field_count, 1.0, ep.data(), 1.0, external_e.data(), combined_e.data());
        check(cudaGetLastError(), "resident CUDA corrector pass");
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
            list.species[list.count++] = {sp.view(), sp.offsets.data(), 0.5 * sp.charge_to_mass * dt, sp.macro_charge};
            sparse |= sp.stored < 2 * sparse_cell_population * std::size_t(cell_count);
        }
        if (list.count == 0)
            return;
        assemble_cells<<<cell_count, response_threads, sizeof(ResponseCell)>>>(
            list, grid, combined_b.data(), unknown.data(), 0.5 * dt, sparse ? sparse_cell_population : 0, output);
        check(cudaGetLastError(), "assemble resident CUDA response cells");
        // Dense species fill every cell beyond the sparse limit; only thinner ones need this pass.
        if (sparse)
            assemble_sparse_cells<<<(cell_count + response_warps - 1) / response_warps, response_threads,
                                    response_warps * sizeof(SparseCell)>>>(
                list, grid, combined_b.data(), unknown.data(), 0.5 * dt, cell_count, output);
        check(cudaGetLastError(), "assemble resident CUDA sparse response cells");
    }

    // `start` is the initial guess in storage layout.
    void solve_electric(FieldSolver& solver, const double* current, const double* extra, bool correction,
                        const double* start, double* out) {
        build_rhs(current, extra, correction);
        restrict_field<<<blocks(unknown_count), threads>>>(unknown_count, owner.data(), start, guess.data());
        solver.solve_device(rhs.data(), guess.data(), SLE_SOLVER_MAX_ITERATIONS, SLE_SOLVER_TOLERANCE);
        prolong_field<<<blocks(field_count), threads>>>(field_count, unknown.data(), guess.data(), storage_rhs.data(),
                                                        electric_scale.data(), electric_offset.data(), out);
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

    void validate_step() const {
        int invalid = 0;
        error.download(&invalid);
        if (invalid == 1)
            throw std::runtime_error("Resident CUDA response entry outside the fixed pattern");
        if (invalid == 2)
            throw std::runtime_error("Resident CUDA Corr trajectory exceeds the four-node deposition envelope");
        if (invalid == 3)
            throw std::runtime_error("Invalid resident CUDA velocity correction factor");
    }

    const ResidentGrid grid;
    const Vector3I periods;
    const double dt;
    const int field_count, cell_count, key_count, unknown_count, nonzeros;
    const bool has_nonperiodic, has_imposed_e;
    bool predicted = false;
    const int wall_count, dirichlet_count, divergence_nonzeros;
    unsigned wall_mask = 0;
    const bool stencil;
    const std::size_t matrix_entries;
    DeviceBuffer<int> owner, unknown, response_offsets, response_columns, stencil_layout, stencil_columns;
    DeviceBuffer<StencilColumnOffsets> stencil_offsets;
    DeviceBuffer<int> response_slot_offsets, irregular_response_slots;
    DeviceBuffer<ecsim_response::cuda::RegularPositions> regular_positions;
    DeviceBuffer<int> storage_owner, fixed_offsets, fixed_indices, dirichlet_rows;
    DeviceBuffer<double> fixed_coefficients, dirichlet_values;
    DeviceBuffer<double> electric_scale, electric_offset, magnetic_scale, current_scale, port_field, port_power;
    DeviceBuffer<char> response_mask;
    DeviceBuffer<ResidentWall> walls;
    DeviceBuffer<double> fixed, response, predictor_values;
    DeviceBuffer<int> error;
    DeviceBuffer<double> e, en, b, bn, ep;
    DeviceBuffer<double> external_e, external_b, damping, damping_energy, combined_e, combined_b;
    DeviceBuffer<double> curl, dynamic_term, fixed_term, storage_rhs, rhs, guess;
    DeviceBuffer<double> raw_predicted, current_predicted, current_total;
    // Scratch of corrector_pass(), allocated on the first pass.
    DeviceBuffer<double> trial_current, trial_total, pass_storage, pass_rhs, pass_delta;
    DeviceBuffer<SpeciesTotals> trial_totals;
    DeviceBuffer<PushSums> trial_sums;
    DeviceBuffer<int> divergence_offsets, divergence_columns;
    DeviceBuffer<double> divergence_values, density_scale, charge_before, charge_after;
    DeviceBuffer<ContinuityReduction> continuity_result;
    DeviceBuffer<unsigned char> curl_e_flags, curl_b_flags;
    const BinGrid bins;
    DeviceBuffer<int> heads, path_counts, path_offsets, path_order;
    DeviceBuffer<unsigned char> scan_scratch;
    const YeeCurl curl_e, curl_b;
    std::unique_ptr<FieldSolver> corrector;
    DeviceCsr divergence_csr;
    std::unique_ptr<FieldSolver> response_operator, predictor;
    std::vector<std::unique_ptr<DeviceSpecies>> species;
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
    s.e.download(damped_electric);
    s.b.download(damped_magnetic);
    return loss;
}

double ResidentState::step(bool correction, int corrector_passes, ResidentContinuity* continuity) {
    Storage& s = *state_;
    const unsigned storage_blocks = blocks(s.field_count), field_blocks = blocks(s.unknown_count);
    s.error.clear();
    s.response.clear();
    s.raw_predicted.clear();
    s.current_predicted.clear();
    s.port_power.clear();
    const ResponseOutput response_output{s.stencil ? s.unknown_count : 0, s.response_offsets.data(),
                                         s.response_slot_offsets.data(),  s.irregular_response_slots.data(),
                                         s.regular_positions.data(),      s.response.data(),
                                         s.raw_predicted.data(),          s.error.data()};
    if (continuity != nullptr)
        s.measure_charge(s.charge_before);
    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.b.data(), 1.0, s.external_b.data(), s.combined_b.data());
    for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
        DeviceSpecies& sp = *entry;
        sp.current.clear();
        const double drift = sp.charge_to_mass == 0.0 || !correction ? s.dt : 0.5 * s.dt;
        s.drift_and_sort(sp, drift, correction, correction && sp.macro_charge != 0.0);
        if (correction && sp.macro_charge != 0.0)
            s.deposit_first_half(sp, drift);
    }
    s.assemble_response(response_output);

    // I-M and the response share the coefficient slots of the predictor pattern.
    filtered_power<<<storage_blocks, threads>>>(s.field_count, s.storage_owner.data(), s.port_field.data(),
                                                s.raw_predicted.data(), s.port_power.data());
    fold_current<<<storage_blocks, threads>>>(s.field_count, s.storage_owner.data(), s.raw_predicted.data(),
                                              s.current_predicted.data());
    if (s.matrix_entries != 0) {
        assemble_predictor<<<blocks(s.matrix_entries), threads>>>(
            s.matrix_entries, s.response_mask.data(), s.fixed.data(), s.response.data(), s.predictor_values.data());
    }
    if (s.has_imposed_e) {
        restrict_field<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.external_e.data(), s.guess.data());
        s.response_operator->multiply_device(s.guess.data(), s.fixed_term.data());
    }
    apply_curl<<<storage_blocks, threads>>>(s.field_count, s.curl_b, s.b.data(), 1.0, s.curl.data());
    s.predictor->update_device_values();
    // E' at the half step continues the line through the previous E' and E^n.
    if (s.predicted)
        combine<<<storage_blocks, threads>>>(s.field_count, 2.0, s.e.data(), -1.0, s.ep.data(), s.combined_e.data());
    s.solve_electric(*s.predictor, s.current_predicted.data(), s.has_imposed_e ? s.fixed_term.data() : nullptr, false,
                     s.predicted ? s.combined_e.data() : s.e.data(), s.ep.data());
    s.predicted = true;
    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.ep.data(), 1.0, s.external_e.data(),
                                         s.combined_e.data());

    if (correction) {
        // The storage RHS uses M E = -(dt^2/4) curlB(curlE(E)).
        // storage_rhs is free until the next right-hand side.
        apply_curl<<<storage_blocks, threads>>>(s.field_count, s.curl_e, s.e.data(), 1.0, s.storage_rhs.data());
        apply_curl<<<storage_blocks, threads>>>(s.field_count, s.curl_b, s.storage_rhs.data(), -0.25 * s.dt * s.dt,
                                                s.dynamic_term.data());
        for (int pass = 0; pass < corrector_passes; ++pass) s.corrector_pass();
        s.current_total.clear();
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
            DeviceSpecies& sp = *entry;
            if (sp.charge_to_mass == 0.0)
                continue;
            s.push_second_half(sp, 0.5 * s.dt);
            combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.current_total.data(), 1.0, sp.current.data(),
                                                 s.current_total.data());
        }
        // E' approximates (E^n + E^{n+1}) / 2.
        combine<<<storage_blocks, threads>>>(s.field_count, 2.0, s.ep.data(), -1.0, s.e.data(), s.en.data());
        s.solve_electric(*s.corrector, s.current_total.data(), s.dynamic_term.data(), true, s.en.data(), s.en.data());
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
            DeviceSpecies& sp = *entry;
            const bool rescale = sp.macro_charge != 0.0 && sp.charge_to_mass != 0.0;
            if (rescale)
                work<<<storage_blocks, threads>>>(s.field_count, s.storage_owner.data(), s.e.data(), s.en.data(),
                                                  s.external_e.data(), sp.current.data(), s.current_scale.data(),
                                                  &sp.totals.data()->work);
            finish_totals<<<1, total_slots>>>(sp.totals.data(), sp.sums.data(), rescale, s.dt, sp.pending_scale.data(),
                                              s.error.data());
        }
    } else {
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
            DeviceSpecies& sp = *entry;
            if (sp.charge_to_mass != 0.0 && sp.stored != 0)
                push_point_current<<<blocks(sp.stored), threads>>>(
                    sp.view(), &sp.totals.data()->stored, s.grid, s.dt * sp.charge_to_mass, sp.point_current_charge,
                    sp.kinetic_scale, s.combined_e.data(), s.combined_b.data(), s.storage_owner.data(),
                    sp.point_current_charge != 0.0 ? sp.current.data() : nullptr, sp.sums.data());
            finish_totals<<<1, total_slots>>>(sp.totals.data(), sp.sums.data(), false, s.dt, sp.pending_scale.data(),
                                              s.error.data());
        }
        combine<<<storage_blocks, threads>>>(s.field_count, 2.0, s.ep.data(), -1.0, s.e.data(), s.en.data());
        apply_field_mask<<<storage_blocks, threads>>>(s.field_count, s.electric_scale.data(), s.electric_offset.data(),
                                                      s.en.data());
    }

    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.e.data(), 1.0, s.en.data(), s.combined_e.data());
    if (!correction) {
        restrict_field<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.combined_e.data(), s.guess.data());
        s.response_operator->multiply_device(s.guess.data(), s.fixed_term.data());
    }
    advance_magnetic<<<storage_blocks, threads>>>(s.field_count, s.curl_e, s.combined_e.data(), s.b.data(), 0.5 * s.dt,
                                                  s.magnetic_scale.data(), s.bn.data());
    check(cudaGetLastError(), "advance resident CUDA fields");
    s.validate_step();
    for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
        DeviceSpecies& sp = *entry;
        sp.totals.download(&sp.host_totals);
        sp.stored = sp.host_totals.stored;
        sp.alive = sp.stored - sp.host_totals.late_lost;
        sp.scale = sp.host_totals.scale;
        sp.scaled = sp.scale != 1.0 ? sp.stored : 0;
    }
    if (continuity != nullptr)
        *continuity = s.measure_continuity();
    s.e.swap(s.en);
    s.b.swap(s.bn);
    double filtered = 0;
    s.port_power.download(&filtered);
    return filtered;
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

Vector3R ResidentState::kinetic_components(int species) const {
    const DeviceSpecies& sp = *state_->species.at(species);
    const double factor = sp.scale * sp.scale;
    return factor * Vector3R(sp.host_totals.kinetic_components[0], sp.host_totals.kinetic_components[1],
                             sp.host_totals.kinetic_components[2]);
}

int ResidentState::particle_count(int species) const {
    return state_->species.at(species)->alive;
}

ResidentWallEvents ResidentState::wall_events(int species) const {
    const DeviceSpecies& sp = *state_->species.at(species);
    ResidentWallEvents events{};
    for (int face = 0; face < 6; ++face) {
        events.lost[face] = sp.host_totals.lost[face];
        events.reflected[face] = sp.host_totals.reflected[face];
        events.lost_energy[face] =
            sp.host_totals.lost_energy[face] + sp.scale * sp.scale * sp.host_totals.late_lost_energy[face];
    }
    return events;
}
}   // namespace ecsim_cuda
