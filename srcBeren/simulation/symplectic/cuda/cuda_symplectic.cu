#include <algorithm>
#include <cub/block/block_reduce.cuh>
#include <cub/device/device_scan.cuh>
#include <cub/device/device_select.cuh>
#include <stdexcept>
#include <thrust/iterator/counting_iterator.h>
#include <utility>

#include "coupling/shape.h"
#include "cuda_symplectic.h"
#include "include/config.h"
#include "particles/cylinder_path.h"
#include "simulation/ecsim/cuda/cuda_memory.cuh"
#include "simulation/ecsim/cuda/cuda_yee_stencil.h"

namespace symplectic_cuda {
namespace {
using ecsim_cuda::check;
using ecsim_cuda::DeviceBuffer;
using ecsim_cuda::YeeCurl;

constexpr int threads = 128;
// One block per bucket; a bucket holds tens of particles.
constexpr int bucket_threads = 64;
constexpr int face_count = static_cast<int>(Face::Count);
constexpr int max_flows = 5;
// The flows of one pass keep a particle within one cell of its bucket: four nodes per
// axis, starting one below, as in whitney_pic.cpp.
constexpr int patch_size = 4;
constexpr int patch_entries = 3 * patch_size * patch_size * patch_size;

// Distance between neighboring patch nodes along `axis` in the flat patch.
__host__ __device__ constexpr int patch_stride(int axis) {
    return axis == 0 ? 3 * patch_size * patch_size : (axis == 1 ? 3 * patch_size : 3);
}

// Patch node (1, 1, 1): the bucket cell.
constexpr int bucket_node = patch_stride(0) + patch_stride(1) + patch_stride(2);

unsigned blocks(std::size_t count) {
    return (count + threads - 1) / threads;
}

__device__ int thread_index() {
    return blockIdx.x * blockDim.x + threadIdx.x;
}

__device__ int warp_reserve(int* counter, int key) {
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 700
    const unsigned active = __activemask();
    const unsigned peers = __match_any_sync(active, key);
    const int leader = __ffs(peers) - 1;
    const int lane = threadIdx.x & 31;
    int base = 0;
    if (lane == leader)
        base = atomicAdd(counter + key, __popc(peers));
    base = __shfl_sync(peers, base, leader);
    const unsigned lower = (1u << lane) - 1u;
    return base + __popc(peers & lower);
#else
    return atomicAdd(counter + key, 1);
#endif
}

// Positions and velocities of one species, one plane per coordinate.
struct ParticleView {
    double* data;
    std::size_t pitch;

    __device__ double& at(int plane, int i) const {
        return data[plane * pitch + i];
    }
};

struct DeviceLosses {
    double energy[face_count];
    int count[face_count];
};

// The flows of one pass and what the particles of a species share.
struct PassArguments {
    Mesh mesh;
    const double* magnetic;
    const double* external_magnetic;
    const double* kick_field;
    double impulse;
    double qm, qw;
    double kinetic_scale;
    Flow flows[max_flows];
    int flow_count;
    const unsigned char* wall_buckets;
    const unsigned char* cylinder_nodes;
    unsigned clip_faces;
};

__device__ bool clips(const PassArguments& args, Face face) {
    return (args.clip_faces >> static_cast<int>(face) & 1u) != 0;
}

__device__ bool in_cylinder(const Mesh& mesh, const Vector3R& p) {
    const double dx = p[0] - mesh.cylinder_center[0];
    const double dy = p[1] - mesh.cylinder_center[1];
    return dx * dx + dy * dy <= mesh.cylinder_radius * mesh.cylinder_radius;
}

// Geometry::contains.
__device__ bool contains(const Mesh& mesh, const Vector3R& p) {
    for (int axis = 0; axis < 3; ++axis)
        if (p[axis] < mesh.box_min[axis] || p[axis] >= mesh.box_max[axis])
            return false;
    return !mesh.use_cylinder || in_cylinder(mesh, p);
}

// FieldBoundaryConditions::wrap_periodic.
__device__ Vector3R wrap_periodic(const Mesh& mesh, Vector3R p) {
    for (int axis = 0; axis < 3; ++axis) {
        if (!mesh.periodic[axis])
            continue;
        const double lo = mesh.box_min[axis], hi = mesh.box_max[axis];
        const double length = hi - lo;
        p[axis] = lo + fmod(p[axis] - lo, length);
        if (p[axis] < lo)
            p[axis] += length;
        if (p[axis] >= hi)
            p[axis] = lo;
    }
    return p;
}

// Storage cell of a position (Grid::storage_cell_index), -1 outside storage.
__device__ int storage_cell(const Mesh& mesh, const Vector3R& p) {
    int cell = 0;
    for (int axis = 0; axis < 3; ++axis) {
        const int index = static_cast<int>(floor(p[axis] / mesh.cell_size[axis])) + GHOST_CELLS;
        if (index < 0 || index >= mesh.size[axis])
            return -1;
        cell = cell * mesh.size[axis] + index;
    }
    return cell;
}

// shape_particle_path: the first open wall that [start, trial] leaves through.
__device__ Face clip_path(const PassArguments& args, const Vector3R& start, const Vector3R& trial, Vector3R& end) {
    const Mesh& mesh = args.mesh;
    end = trial;
    double best_t = 1.0;
    Face best_face = Face::UNAVAILABLE;
    for (int axis = 0; axis < 3; ++axis) {
        const Face min_face = static_cast<Face>(2 * axis), max_face = static_cast<Face>(2 * axis + 1);
        const double s = start[axis], e = trial[axis];
        const double lo = mesh.box_min[axis], hi = mesh.box_max[axis];
        if (clips(args, min_face) && s >= lo && e < lo) {
            const double t = (lo - s) / (e - s);
            if (t < best_t || best_face == Face::UNAVAILABLE) {
                best_t = t;
                best_face = min_face;
            }
        }
        if (clips(args, max_face) && s <= hi && e >= hi && e > s) {
            const double t = (hi - s) / (e - s);
            if (t < best_t || best_face == Face::UNAVAILABLE) {
                best_t = t;
                best_face = max_face;
            }
        }
    }
    if (clips(args, Face::CYLINDER) && mesh.use_cylinder && in_cylinder(mesh, start) && !in_cylinder(mesh, trial)) {
        const double ox = start[0] - mesh.cylinder_center[0], oy = start[1] - mesh.cylinder_center[1];
        const double dx = trial[0] - start[0], dy = trial[1] - start[1];
        const double a = dx * dx + dy * dy;
        const double b = ox * dx + oy * dy;
        const double c = ox * ox + oy * oy - mesh.cylinder_radius * mesh.cylinder_radius;
        const double root = sqrt(fmax(0.0, b * b - a * c));
        const double t = c == 0 && b >= 0 ? 0.0 : (b >= 0 ? -c / (b + root) : (root - b) / a);
        const double hit = fmin(fmax(t, 0.0), 1.0);
        if (hit < best_t || best_face == Face::UNAVAILABLE) {
            best_t = hit;
            best_face = Face::CYLINDER;
        }
    }
    if (best_face == Face::UNAVAILABLE)
        return best_face;
    end = start + best_t * (trial - start);
    const int direction = static_cast<int>(best_face);
    if (best_face != Face::CYLINDER)
        end[direction / 2] = direction % 2 == 0 ? mesh.box_min[direction / 2] : mesh.box_max[direction / 2];
    return best_face;
}

struct CylinderFieldNodes {
    const unsigned char* inside;
    Vector3I size;

    __device__ bool operator()(int i, int j) const {
        i += GHOST_CELLS;
        j += GHOST_CELLS;
        return i >= 0 && i < size[0] && j >= 0 && j < size[1] && inside[i * size[1] + j] != 0;
    }
};

// Esirkepov current of the linear shape over one segment of at most one cell per axis,
// on its own four-node stencil (deposit_segment_with_local_stencil<Shape, 4>).
__device__ void deposit_linear_segment(const Mesh& mesh, const Vector3R& from, const Vector3R& to,
                                       const Vector3R& scale, double* current) {
    int origin[3];
    double first[3][patch_size], last[3][patch_size];
    for (int axis = 0; axis < 3; ++axis) {
        origin[axis] = static_cast<int>(floor(fmin(from[axis], to[axis]))) - 1;
        for (int n = 0; n < patch_size; ++n) {
            first[axis][n] = Shape(double(origin[axis] + n) - from[axis]);
            last[axis][n] = Shape(double(origin[axis] + n) - to[axis]);
        }
    }
    for (int axis = 0; axis < 3; ++axis) {
        const int a = (axis + 1) % 3, b = (axis + 2) % 3;
        for (int m = 0; m < patch_size; ++m)
            for (int k = 0; k < patch_size; ++k) {
                const double weight =
                    last[a][m] * (2 * last[b][k] + first[b][k]) + first[a][m] * (2 * first[b][k] + last[b][k]);
                double sum = 0.0;
                for (int n = 0; n < patch_size - 1; ++n) {
                    sum -= scale[axis] * (last[axis][n] - first[axis][n]) * weight;
                    int node[3];
                    node[axis] = origin[axis] + n + GHOST_CELLS;
                    node[a] = origin[a] + m + GHOST_CELLS;
                    node[b] = origin[b] + k + GHOST_CELLS;
                    bool stored = true;
                    for (int d = 0; d < 3; ++d) stored &= node[d] >= 0 && node[d] < mesh.size[d];
                    if (stored && sum != 0.0)
                        atomicAdd(&current[node[0] * mesh.strides[0] + node[1] * mesh.strides[1] +
                                           node[2] * mesh.strides[2] + axis],
                                  sum);
                }
            }
    }
}

// deposit_split_segment<Shape, 4>: the absorption tail beyond the wall, in pieces of
// at most one cell per axis.
__device__ void deposit_wall_tail(const Mesh& mesh, const Vector3R& hit, const Vector3R& end, double charge,
                                  double* current) {
    if (charge == 0.0 || (hit[0] == end[0] && hit[1] == end[1] && hit[2] == end[2]))
        return;
    Vector3R scale, span;
    for (int axis = 0; axis < 3; ++axis) {
        scale[axis] = charge / 6 * mesh.cell_size[axis];
        span[axis] = (end[axis] - hit[axis]) / mesh.cell_size[axis];
    }
    const int pieces = max(1, static_cast<int>(ceil(span.abs_max())));
    Vector3R piece_start = hit;
    for (int piece = 1; piece <= pieces; ++piece) {
        const Vector3R piece_end = piece == pieces ? end : hit + (end - hit) * (double(piece) / pieces);
        Vector3R from, to;
        for (int axis = 0; axis < 3; ++axis) {
            from[axis] = piece_start[axis] / mesh.cell_size[axis];
            to[axis] = piece_end[axis] / mesh.cell_size[axis];
        }
        deposit_linear_segment(mesh, from, to, scale, current);
        piece_start = piece_end;
    }
}

// One particle of a bucket, as one lane of ParticleBatch in whitney_pic.cpp.
struct Lane {
    Vector3R coord;
    Vector3R velocity;
    Vector3R fraction;   // position inside the cell, in cell units
    int node[3];         // patch node of the cell
};

// What the particles of one bucket share while B is fixed.
struct Bucket {
    const double* magnetic;   // shared patches
    const double* electric;
    double* current;
    double (*local_j)[4];
    int origin[3];   // logical node of patch node (0, 0, 0)
};

// Rotation of the transverse velocity and current of one path segment starting at patch node `node`.
__device__ void add_segment(const Bucket& bucket, Lane& lane, int axis, int node, double rotation, double charge) {
    const int a = (axis + 1) % 3, b = (axis + 2) % 3;
    const double fa = lane.fraction[a], fb = lane.fraction[b];
    const double* magnetic = bucket.magnetic;
    const double ba = (1 - fa) * magnetic[node + a] + fa * magnetic[node + patch_stride(a) + a];
    const double bb = (1 - fb) * magnetic[node + b] + fb * magnetic[node + patch_stride(b) + b];
    lane.velocity[a] -= rotation * bb;
    lane.velocity[b] += rotation * ba;
    if (charge == 0.0)
        return;
    const double w00 = charge * (1 - fa) * (1 - fb);
    const double w01 = charge * (1 - fa) * fb;
    const double w10 = charge * fa * (1 - fb);
    const double w11 = charge * fa * fb;
    if (node == bucket_node) {
        bucket.local_j[axis][0] += w00;
        bucket.local_j[axis][1] += w01;
        bucket.local_j[axis][2] += w10;
        bucket.local_j[axis][3] += w11;
        return;
    }
    const int edge = node + axis;
    atomicAdd(&bucket.current[edge], w00);
    atomicAdd(&bucket.current[edge + patch_stride(b)], w01);
    atomicAdd(&bucket.current[edge + patch_stride(a)], w10);
    atomicAdd(&bucket.current[edge + patch_stride(a) + patch_stride(b)], w11);
}

// Exact flow of H_axis to `coordinate`, as advance_axis in whitney_pic.cpp.
__device__ bool advance_axis(const Bucket& bucket, const PassArguments& args, Lane& lane, int axis, double coordinate) {
    const double h = args.mesh.cell_size[axis];
    const double end = coordinate / h;
    const int cell = bucket.origin[axis] + lane.node[axis];
    if (!(end >= cell - 1 && end < cell + 2))
        return false;
    const double end_cell = floor(end);
    const int step = static_cast<int>(end_cell) - cell;
    const double end_fraction = end - end_cell;
    const int end_node = lane.node[axis] + step;
    if (end_node < 0 || end_node > patch_size - 2)
        return false;

    const double inside = step == 0 ? end_fraction : (step > 0 ? 1.0 : 0.0);
    const double beyond = step == 0 ? 0.0 : (step > 0 ? end_fraction : end_fraction - 1);
    const double first = (inside - lane.fraction[axis]) * h;
    const double second = beyond * h;
    lane.coord[axis] = coordinate;
    lane.fraction[axis] = end_fraction;
    const int start = patch_stride(0) * lane.node[0] + patch_stride(1) * lane.node[1] + patch_stride(2) * lane.node[2];
    lane.node[axis] += step;
    add_segment(bucket, lane, axis, start, args.qm * first, args.qw * first);
    if (step != 0)
        add_segment(bucket, lane, axis, start + step * patch_stride(axis), args.qm * second, args.qw * second);
    return true;
}

// v += impulse * E(x); every lane is in the bucket cell. E_d is constant along d and bilinear across it.
__device__ void kick(const Bucket& bucket, Lane& lane, double impulse) {
    const double* electric = bucket.electric;
    for (int d = 0; d < 3; ++d) {
        const int a = (d + 1) % 3, b = (d + 2) % 3;
        const double fa = lane.fraction[a], fb = lane.fraction[b];
        const int edge = bucket_node + d;
        lane.velocity[d] += impulse * ((1 - fa) * ((1 - fb) * electric[edge] + fb * electric[edge + patch_stride(b)]) +
                                       fa * ((1 - fb) * electric[edge + patch_stride(a)] +
                                             fb * electric[edge + patch_stride(a) + patch_stride(b)]));
    }
}

// One flow of a particle near open walls, as advance_open_axis in whitney_pic.cpp.
__device__ bool advance_open_axis(const Bucket& bucket, const PassArguments& args, Lane& lane, int axis, double dt,
                                  double* current, Face& absorbed) {
    const Mesh& mesh = args.mesh;
    const Vector3R start = lane.coord;
    Vector3R trial = start;
    trial[axis] += dt * lane.velocity[axis];
    if (!isfinite(trial[axis]))
        return false;
    Vector3R hit;
    const Face face = clip_path(args, start, trial, hit);
    if (!advance_axis(bucket, args, lane, axis, hit[axis]))
        return false;
    if (face != Face::UNAVAILABLE)
        absorbed = face;
    else if (axis < 2 && clips(args, Face::CYLINDER) && hit[axis] == mesh.box_max[axis])
        // The cylinder can be tangent to the excluded upper storage face.
        absorbed = Face::CYLINDER;

    if (absorbed != Face::UNAVAILABLE && args.qw != 0) {
        Vector3R end = hit;
        if (absorbed == Face::CYLINDER) {
            Vector3R coordinates;
            for (int d = 0; d < 3; ++d) coordinates[d] = hit[d] / mesh.cell_size[d];
            end = cylinder_absorption_end(hit, mesh.cylinder_center, coordinates, mesh.cell_size, 1.0,
                                          CylinderFieldNodes{args.cylinder_nodes, mesh.size});
        } else {
            const int direction = static_cast<int>(absorbed);
            end[direction / 2] += (direction % 2 == 0 ? -0.5 : 0.5) * mesh.cell_size[direction / 2];
        }
        deposit_wall_tail(mesh, hit, end, args.qw, current);
    }
    return true;
}

// One block per occupied storage cell: the kick, the flows and the deposits of its particles,
// with the field patch of the bucket in shared memory. Each particle gets the key of its new
// storage cell, or -1 when a wall removed it.
__global__ void __launch_bounds__(bucket_threads)
    advance_buckets(ParticleView particles, const int* occupied, const int* cell_begin, const PassArguments args,
                    double* current, int* keys, int* next_counts, DeviceLosses* losses, int* error) {
    const int cell = occupied[blockIdx.x];
    const int begin = cell_begin[cell], end = cell_begin[cell + 1];
    const Mesh& mesh = args.mesh;
    const int storage[3] = {cell / (mesh.size[1] * mesh.size[2]), cell / mesh.size[2] % mesh.size[1],
                            cell % mesh.size[2]};

    __shared__ double magnetic[patch_entries], electric[patch_entries], patch_current[patch_entries];
    for (int entry = threadIdx.x; entry < patch_entries; entry += blockDim.x) {
        const int x = entry / patch_stride(0), y = entry / patch_stride(1) % patch_size,
                  z = entry / patch_stride(2) % patch_size, d = entry % 3;
        const int node[3] = {storage[0] - 1 + x, storage[1] - 1 + y, storage[2] - 1 + z};
        double b = 0.0, e = 0.0;
        if (node[0] >= 0 && node[0] < mesh.size[0] && node[1] >= 0 && node[1] < mesh.size[1] && node[2] >= 0 &&
            node[2] < mesh.size[2]) {
            const int index = node[0] * mesh.strides[0] + node[1] * mesh.strides[1] + node[2] * mesh.strides[2] + d;
            b = args.magnetic[index] + (args.external_magnetic != nullptr ? args.external_magnetic[index] : 0.0);
            if (args.kick_field != nullptr)
                e = args.kick_field[index];
        }
        magnetic[entry] = b;
        electric[entry] = e;
        patch_current[entry] = 0.0;
    }
    __syncthreads();

    double local_j[3][4] = {};
    const Bucket bucket{magnetic,
                        electric,
                        patch_current,
                        local_j,
                        {storage[0] - GHOST_CELLS - 1, storage[1] - GHOST_CELLS - 1, storage[2] - GHOST_CELLS - 1}};
    const bool near_wall = args.wall_buckets != nullptr && args.wall_buckets[cell] != 0;
    for (int i = begin + threadIdx.x; i < end; i += blockDim.x) {
        Lane lane;
        for (int d = 0; d < 3; ++d) {
            lane.coord[d] = particles.at(d, i);
            lane.velocity[d] = particles.at(3 + d, i);
            lane.fraction[d] = lane.coord[d] / mesh.cell_size[d] - (storage[d] - GHOST_CELLS);
            lane.node[d] = 1;
        }
        if (args.impulse != 0)
            kick(bucket, lane, args.impulse);
        bool valid = true;
        Face absorbed = Face::UNAVAILABLE;
        for (int f = 0; f < args.flow_count && valid && absorbed == Face::UNAVAILABLE; ++f) {
            const int axis = args.flows[f].axis;
            const double dt = args.flows[f].dt;
            valid = near_wall ? advance_open_axis(bucket, args, lane, axis, dt, current, absorbed)
                              : advance_axis(bucket, args, lane, axis, lane.coord[axis] + dt * lane.velocity[axis]);
        }
        if (!valid)
            atomicExch(error, 1);
        int key = -1;
        if (absorbed != Face::UNAVAILABLE) {
            const int face = static_cast<int>(absorbed);
            atomicAdd(&losses->energy[face], args.kinetic_scale * lane.velocity.dot(lane.velocity));
            atomicAdd(&losses->count[face], 1);
        } else {
            // Particles that left the box through a periodic seam.
            if (!contains(mesh, lane.coord))
                lane.coord = wrap_periodic(mesh, lane.coord);
            key = storage_cell(mesh, lane.coord);
            if (key < 0)
                atomicExch(error, 2);
        }
        keys[i] = key;
        if (next_counts != nullptr && key >= 0)
            warp_reserve(next_counts, key);
        for (int d = 0; d < 3; ++d) {
            particles.at(d, i) = lane.coord[d];
            particles.at(3 + d, i) = lane.velocity[d];
        }
    }
    const int lane_id = threadIdx.x & 31;
#pragma unroll
    for (int axis = 0; axis < 3; ++axis) {
        const int a = (axis + 1) % 3, b = (axis + 2) % 3;
        const int edge = bucket_node + axis;
        const int offsets[4] = {0, patch_stride(b), patch_stride(a), patch_stride(a) + patch_stride(b)};
#pragma unroll
        for (int c = 0; c < 4; ++c) {
            double v = local_j[axis][c];
            for (int d = 16; d > 0; d /= 2) v += __shfl_down_sync(0xffffffffu, v, d);
            if (lane_id == 0 && v != 0.0)
                atomicAdd(&patch_current[edge + offsets[c]], v);
        }
    }
    __syncthreads();

    // Patches of neighboring buckets overlap.
    for (int entry = threadIdx.x; entry < patch_entries; entry += blockDim.x) {
        const double value = patch_current[entry];
        if (value == 0.0)
            continue;
        const int x = entry / patch_stride(0), y = entry / patch_stride(1) % patch_size,
                  z = entry / patch_stride(2) % patch_size, d = entry % 3;
        const int node[3] = {storage[0] - 1 + x, storage[1] - 1 + y, storage[2] - 1 + z};
        if (node[0] >= 0 && node[0] < mesh.size[0] && node[1] >= 0 && node[1] < mesh.size[1] && node[2] >= 0 &&
            node[2] < mesh.size[2])
            atomicAdd(&current[node[0] * mesh.strides[0] + node[1] * mesh.strides[1] + node[2] * mesh.strides[2] + d],
                      value);
    }
}

__global__ void particle_keys(ParticleView particles, int count, Mesh mesh, int* keys, int* error) {
    const int i = thread_index();
    if (i >= count)
        return;
    const Vector3R position(particles.at(0, i), particles.at(1, i), particles.at(2, i));
    keys[i] = storage_cell(mesh, position);
    if (keys[i] < 0)
        atomicExch(error, 2);
}

__global__ void count_keys(int count, const int* keys, int* counts) {
    const int i = thread_index();
    if (i < count && keys[i] >= 0)
        warp_reserve(counts, keys[i]);
}

__global__ void scatter_particles(ParticleView from, ParticleView to, int count, const int* keys, const int* cell_begin,
                                  int* heads) {
    const int i = thread_index();
    if (i >= count || keys[i] < 0)
        return;
    const int key = keys[i];
    const int slot = cell_begin[key] + warp_reserve(heads, key);
    for (int plane = 0; plane < 6; ++plane) to.at(plane, slot) = from.at(plane, i);
}

__global__ void kinetic_sums(ParticleView particles, int count, double scale, double* sums) {
    __shared__ double block[3];
    if (threadIdx.x < 3)
        block[threadIdx.x] = 0.0;
    __syncthreads();
    const int i = thread_index();
    if (i < count)
        for (int d = 0; d < 3; ++d) {
            const double v = particles.at(3 + d, i);
            atomicAdd(&block[d], scale * v * v);
        }
    __syncthreads();
    if (threadIdx.x < 3)
        atomicAdd(&sums[threadIdx.x], block[threadIdx.x]);
}

// Linear nodal charge, as coupling::deposit_density<ShapeType::Linear>.
__global__ void deposit_linear_charge(ParticleView particles, int count, Mesh mesh, double weight, double* density) {
    const int i = thread_index();
    if (i >= count)
        return;
    int origin[3];
    double w[3][2];
    for (int d = 0; d < 3; ++d) {
        const double u = particles.at(d, i) / mesh.cell_size[d];
        origin[d] = static_cast<int>(floor(u)) + GHOST_CELLS;
        w[d][1] = u - floor(u);
        w[d][0] = 1.0 - w[d][1];
    }
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            for (int c = 0; c < 2; ++c) {
                const int x = origin[0] + a, y = origin[1] + b, z = origin[2] + c;
                if (x < mesh.size[0] && y < mesh.size[1] && z < mesh.size[2])
                    atomicAdd(&density[(x * mesh.size[1] + y) * mesh.size[2] + z],
                              weight * w[0][a] * w[1][b] * w[2][c]);
            }
}

// Gauss diagnostic: the divergence of E on every storage node.
__global__ void divergence_rows(int rows, const int* offsets, const int* columns, const double* values,
                                const double* field, double* divergence) {
    const int row = thread_index();
    if (row >= rows)
        return;
    double sum = 0.0;
    for (int p = offsets[row]; p < offsets[row + 1]; ++p) sum += values[p] * field[columns[p]];
    divergence[row] = sum;
}

// Sums of E^2 and B^2 and the bits of max abs(div B); the bits of non-negative doubles
// order as the doubles.
struct FieldReduction {
    double electric, magnetic;
    unsigned long long divergence_bits;
};

struct CombineFields {
    __device__ FieldReduction operator()(FieldReduction left, FieldReduction right) const {
        return {left.electric + right.electric, left.magnetic + right.magnetic,
                left.divergence_bits > right.divergence_bits ? left.divergence_bits : right.divergence_bits};
    }
};

// symplectic::max_magnetic_divergence and the field energies of the active range.
__global__ void reduce_fields(Mesh mesh, const double* electric, const double* magnetic,
                              const unsigned char* energy_nodes, const unsigned char* divergence_cells,
                              FieldReduction* result) {
    using Reduction = cub::BlockReduce<FieldReduction, threads>;
    __shared__ Reduction::TempStorage temp;
    const int node = thread_index();
    FieldReduction contribution{};
    if (node < mesh.size[0] * mesh.size[1] * mesh.size[2]) {
        const int base = node / (mesh.size[1] * mesh.size[2]) * mesh.strides[0] +
                         node / mesh.size[2] % mesh.size[1] * mesh.strides[1] + node % mesh.size[2] * mesh.strides[2];
        if (energy_nodes[node] != 0)
            for (int d = 0; d < 3; ++d) {
                contribution.electric += electric[base + d] * electric[base + d];
                contribution.magnetic += magnetic[base + d] * magnetic[base + d];
            }
        if (divergence_cells[node] != 0) {
            double divergence = 0.0;
            for (int d = 0; d < 3; ++d)
                divergence += (magnetic[base + mesh.strides[d] + d] - magnetic[base + d]) / mesh.cell_size[d];
            contribution.divergence_bits = static_cast<unsigned long long>(__double_as_longlong(fabs(divergence)));
        }
    }
    const FieldReduction total = Reduction(temp).Reduce(contribution, CombineFields{});
    if (threadIdx.x == 0) {
        atomicAdd(&result->electric, total.electric);
        atomicAdd(&result->magnetic, total.magnetic);
        atomicMax(&result->divergence_bits, total.divergence_bits);
    }
}

// The periodic fold of the current: every image adds its deposit to the owner.
__global__ void fold_images(int count, const int* owner, double* current) {
    const int i = thread_index();
    if (i < count && owner[i] != i && current[i] != 0.0)
        atomicAdd(&current[owner[i]], current[i]);
}

// E -= J dt and the species current += J, with the folded deposit J dt of the pass.
__global__ void apply_current(int count, const int* owner, const unsigned char* mask, const double* deposit,
                              double inverse_dt, double* electric, double* current) {
    const int i = thread_index();
    if (i >= count)
        return;
    const double value = mask[i] != 0 ? deposit[owner[i]] : 0.0;
    electric[i] -= value;
    current[i] = inverse_dt * value + current[i];
}

// field += scale * curl(source), with the wall conditions of the result.
__global__ void add_curl(int count, const YeeCurl curl, const unsigned char* mask, const double* source, double scale,
                         double* field) {
    const int i = thread_index();
    if (i < count)
        field[i] = scale * (mask[i] != 0 ? curl.apply(i, source) : 0.0) + field[i];
}

ParticleView view(const DeviceBuffer<double>& buffer, std::size_t capacity) {
    return {buffer.data(), capacity};
}
}   // namespace

struct DeviceSpecies {
    double charge, mass, mpw;
    int count = 0;
    std::size_t capacity = 0;
    bool sorted = false;
    DeviceBuffer<double> particles, spare;
    // Particles of storage cell c: [cell_begin[c], cell_begin[c + 1]) after a sort; the
    // first occupied_count entries of occupied are the cells that hold any.
    DeviceBuffer<int> keys, cell_begin, occupied;
    int occupied_count = 0;
    DeviceBuffer<double> current;
    DeviceBuffer<DeviceLosses> losses;
    Losses host_losses;

    // Keeps the first `count` particles.
    void reserve(std::size_t required) {
        if (required <= capacity)
            return;
        const std::size_t grown = std::max<std::size_t>(required + required / 4, 1024);
        DeviceBuffer<double> larger(6 * grown);
        for (int plane = 0; plane < 6 && count > 0; ++plane)
            check(cudaMemcpy(larger.data() + plane * grown, particles.data() + plane * capacity, count * sizeof(double),
                             cudaMemcpyDeviceToDevice),
                  "grow CUDA particles");
        particles.swap(larger);
        spare.reserve(6 * grown);
        keys.reserve(grown);
        capacity = grown;
    }
};

struct State::Storage {
    Mesh mesh;
    int field_count;
    int cell_count;
    unsigned clip_faces;
    // deposit: the current of one pass, and the scratch node field of a diagnostic.
    DeviceBuffer<double> electric, magnetic, kick_field, external_magnetic, deposit, kinetic;
    DeviceBuffer<FieldReduction> field_sums;
    DeviceBuffer<int> owner;
    DeviceBuffer<unsigned char> electric_mask, magnetic_mask, curl_e_flags, curl_b_flags, wall_buckets, cylinder_nodes;
    DeviceBuffer<unsigned char> energy_nodes, divergence_cells;
    DeviceBuffer<int> div_e_offsets, div_e_columns;
    DeviceBuffer<double> div_e_values;
    YeeCurl curl_e, curl_b;
    DeviceBuffer<int> heads, next_counts, error, selected;
    DeviceBuffer<unsigned char> scan_temp;
    std::size_t select_bytes = 0, scan_bytes = 0;
    ecsim_cuda::PinnedValue<int> host_error, host_count, host_occupied;
    ecsim_cuda::PinnedValue<DeviceLosses> host_losses_sp, host_losses_born;
    // newborn[i]: the particles of species i injected since its last pass.
    std::vector<DeviceSpecies> species, newborn;

    template <typename T>
    static void upload(DeviceBuffer<T>& buffer, const T* host, std::size_t count) {
        buffer.reserve(count);
        buffer.upload(host, count);
    }

    void check_error(const char* operation) {
        int value = 0;
        error.download(&value, 1);
        if (value == 2)
            throw std::runtime_error(std::string(operation) + ": particle outside the field storage");
    }

    void enqueue_sort_from_counts(DeviceSpecies& sp, const int* counts) {
        const int count = sp.count;
        const thrust::counting_iterator<int> cells(0);
        std::size_t sb = select_bytes;
        std::size_t scb = scan_bytes;
        check(cub::DeviceSelect::Flagged(scan_temp.data(), sb, cells, counts, sp.occupied.data(), selected.data(),
                                         cell_count),
              "select CUDA cells");
        check(cub::DeviceScan::ExclusiveSum(scan_temp.data(), scb, counts, sp.cell_begin.data(), cell_count + 1),
              "scan CUDA cells");
        heads.clear();
        if (count > 0)
            scatter_particles<<<blocks(count), threads>>>(view(sp.particles, sp.capacity), view(sp.spare, sp.capacity),
                                                          count, sp.keys.data(), sp.cell_begin.data(), heads.data());
        sp.particles.swap(sp.spare);
        sp.sorted = true;
    }

    // Counting sort of a species by storage cell; drops the particles with key -1.
    void sort(DeviceSpecies& sp) {
        const int count = sp.count;
        check(cudaMemsetAsync(sp.cell_begin.data(), 0, (cell_count + 1) * sizeof(int)), "clear CUDA cell counts");
        if (count > 0)
            count_keys<<<blocks(count), threads>>>(count, sp.keys.data(), sp.cell_begin.data());
        enqueue_sort_from_counts(sp, sp.cell_begin.data());
        host_count.download(sp.cell_begin.data() + cell_count);
        host_occupied.download(selected.data());
        check(cudaStreamSynchronize(nullptr), "sync CUDA particle sort");
        sp.count = host_count.value();
        sp.occupied_count = host_occupied.value();
    }

    void sort_by_position(DeviceSpecies& sp) {
        if (sp.count > 0)
            particle_keys<<<blocks(sp.count), threads>>>(view(sp.particles, sp.capacity), sp.count, mesh,
                                                         sp.keys.data(), error.data());
        check_error("sort CUDA particles");
        sort(sp);
    }

    // Moves the sorted particles of sp by `args`; they keep their slots and get their new keys.
    void advance(DeviceSpecies& sp, const PassArguments& args, int* counts_out) {
        if (sp.occupied_count > 0)
            advance_buckets<<<sp.occupied_count, bucket_threads>>>(
                view(sp.particles, sp.capacity), sp.occupied.data(), sp.cell_begin.data(), args, deposit.data(),
                sp.keys.data(), counts_out, sp.losses.data(), error.data());
    }

    // Appends the particles of `from` and their keys to `to`, which has the room.
    static void append(DeviceSpecies& to, DeviceSpecies& from) {
        for (int plane = 0; plane < 6 && from.count > 0; ++plane)
            check(cudaMemcpy(to.particles.data() + plane * to.capacity + to.count,
                             from.particles.data() + plane * from.capacity, from.count * sizeof(double),
                             cudaMemcpyDeviceToDevice),
                  "append CUDA particles");
        if (from.count > 0)
            check(cudaMemcpy(to.keys.data() + to.count, from.keys.data(), from.count * sizeof(int),
                             cudaMemcpyDeviceToDevice),
                  "append CUDA particle keys");
        to.count += from.count;
        from.count = 0;
        from.sorted = false;
    }
};

State::State(const Input& input, const std::vector<SpeciesInput>& species) : storage_(std::make_unique<Storage>()) {
    Storage& s = *storage_;
    s.mesh = input.mesh;
    const Vector3I size = input.mesh.size;
    s.cell_count = size[0] * size[1] * size[2];
    s.field_count = 3 * s.cell_count;
    s.clip_faces = input.clip_faces;
    const std::size_t n = s.field_count;
    Storage::upload(s.electric, input.electric, n);
    Storage::upload(s.magnetic, input.magnetic, n);
    Storage::upload(s.kick_field, input.kick_field, n);
    if (input.external_magnetic != nullptr)
        Storage::upload(s.external_magnetic, input.external_magnetic, n);
    s.deposit.reserve(n);
    Storage::upload(s.owner, input.storage_owner, n);
    Storage::upload(s.electric_mask, input.electric_mask, n);
    Storage::upload(s.magnetic_mask, input.magnetic_mask, n);
    if (input.wall_buckets != nullptr)
        Storage::upload(s.wall_buckets, input.wall_buckets, s.cell_count);
    if (input.cylinder_nodes != nullptr)
        Storage::upload(s.cylinder_nodes, input.cylinder_nodes, std::size_t(size[0]) * size[1]);
    Storage::upload(s.energy_nodes, input.energy_nodes, s.cell_count);
    Storage::upload(s.divergence_cells, input.divergence_cells, s.cell_count);
    Storage::upload(s.div_e_offsets, input.div_e_offsets, s.cell_count + 1);
    const int div_e_entries = input.div_e_offsets[s.cell_count];
    Storage::upload(s.div_e_columns, input.div_e_columns, div_e_entries);
    Storage::upload(s.div_e_values, input.div_e_values, div_e_entries);

    Vector3I periods;
    for (int axis = 0; axis < 3; ++axis)
        periods[axis] = input.mesh.periodic[axis] ? size[axis] - 2 * GHOST_CELLS - 1 : 0;
    const std::vector<unsigned char> e_flags =
        ecsim_cuda::yee_curl_flags<1>(s.field_count, input.curl_e_offsets, input.mesh.strides, size, periods);
    const std::vector<unsigned char> b_flags =
        ecsim_cuda::yee_curl_flags<-1>(s.field_count, input.curl_b_offsets, input.mesh.strides, size, periods);
    Storage::upload(s.curl_e_flags, e_flags.data(), n);
    Storage::upload(s.curl_b_flags, b_flags.data(), n);
    s.curl_e = ecsim_cuda::yee_curl<1>(input.mesh.strides, periods, input.mesh.cell_size, s.curl_e_flags.data());
    s.curl_b = ecsim_cuda::yee_curl<-1>(input.mesh.strides, periods, input.mesh.cell_size, s.curl_b_flags.data());

    s.heads.reserve(s.cell_count);
    s.next_counts.reserve(s.cell_count + 1);
    s.selected.reserve(1);
    {
        const thrust::counting_iterator<int> cells(0);
        check(cub::DeviceSelect::Flagged(nullptr, s.select_bytes, cells, s.next_counts.data(), s.heads.data(),
                                         s.selected.data(), s.cell_count),
              "size CUDA cell selection");
        check(cub::DeviceScan::ExclusiveSum(nullptr, s.scan_bytes, s.next_counts.data(), s.next_counts.data(),
                                            s.cell_count + 1),
              "size CUDA cell scan");
        s.scan_temp.reserve(std::max(s.select_bytes, s.scan_bytes));
    }
    s.kinetic.reserve(3);
    s.field_sums.reserve(1);
    s.error.reserve(1);
    s.error.clear();
    s.species = std::vector<DeviceSpecies>(species.size());
    s.newborn = std::vector<DeviceSpecies>(species.size());
    for (std::size_t i = 0; i < species.size(); ++i) {
        DeviceSpecies& sp = s.species[i];
        sp.charge = species[i].charge;
        sp.mass = species[i].mass;
        sp.mpw = species[i].mpw;
        sp.current.reserve(n);
        sp.current.clear();
        for (DeviceSpecies* part : {&sp, &s.newborn[i]}) {
            part->losses.reserve(1);
            part->cell_begin.reserve(s.cell_count + 1);
            part->occupied.reserve(s.cell_count);
        }
        // The first pass sorts sp and sets the keys.
        inject_particles(static_cast<int>(i), species[i].particles);
        sp.reserve(s.newborn[i].count);
        Storage::append(sp, s.newborn[i]);
    }
}

State::~State() = default;

void State::inject_particles(int species, const std::vector<Particle>& particles) {
    Storage& s = *storage_;
    DeviceSpecies& sp = s.newborn[species];
    const int added = static_cast<int>(particles.size());
    sp.reserve(std::size_t(sp.count) + added);
    if (added == 0)
        return;
    std::vector<double> planes(6 * std::size_t(added));
    for (int i = 0; i < added; ++i)
        for (int d = 0; d < 3; ++d) {
            planes[d * std::size_t(added) + i] = particles[i].position[d];
            planes[(3 + d) * std::size_t(added) + i] = particles[i].velocity[d];
        }
    for (int plane = 0; plane < 6; ++plane)
        check(cudaMemcpy(sp.particles.data() + plane * sp.capacity + sp.count, planes.data() + plane * added,
                         added * sizeof(double), cudaMemcpyHostToDevice),
              "upload CUDA particles");
    sp.count += added;
    sp.sorted = false;
}

void State::zero_currents() {
    for (DeviceSpecies& sp : storage_->species) sp.current.clear();
}

bool State::particle_pass(double kick_dt, const std::vector<Flow>& flows, double dt,
                          const std::vector<Flow>& newborn_flows) {
    Storage& s = *storage_;
    if (flows.size() > max_flows || newborn_flows.size() > max_flows)
        throw std::invalid_argument("too many symplectic flows in one CUDA pass");
    PassArguments args{};
    args.mesh = s.mesh;
    args.magnetic = s.magnetic.data();
    args.external_magnetic = s.external_magnetic.capacity() > 0 ? s.external_magnetic.data() : nullptr;
    args.kick_field = kick_dt != 0 ? s.kick_field.data() : nullptr;
    for (std::size_t f = 0; f < flows.size(); ++f) args.flows[f] = flows[f];
    args.flow_count = static_cast<int>(flows.size());
    args.wall_buckets = s.wall_buckets.capacity() > 0 ? s.wall_buckets.data() : nullptr;
    args.cylinder_nodes = s.cylinder_nodes.capacity() > 0 ? s.cylinder_nodes.data() : nullptr;
    args.clip_faces = s.clip_faces;

    PassArguments first = args;
    first.kick_field = nullptr;
    for (std::size_t f = 0; f < newborn_flows.size(); ++f) first.flows[f] = newborn_flows[f];
    first.flow_count = static_cast<int>(newborn_flows.size());

    int valid = 0;
    for (std::size_t i = 0; i < s.species.size(); ++i) {
        DeviceSpecies& sp = s.species[i];
        DeviceSpecies& born = s.newborn[i];
        sp.losses.clear();
        born.losses.clear();
        if (sp.charge == 0.0)
            continue;
        // Room for the newborn before the pass: growing keeps the particles, not the keys.
        sp.reserve(std::size_t(sp.count) + born.count);
        if (!sp.sorted)
            s.sort_by_position(sp);
        args.qm = first.qm = sp.charge / sp.mass;
        args.qw = first.qw = sp.charge * sp.mpw;
        args.impulse = kick_dt * args.qm;
        args.kinetic_scale = first.kinetic_scale = 0.5 * sp.mpw * sp.mass;
        s.deposit.clear();
        s.next_counts.clear();
        s.advance(sp, args, s.next_counts.data());
        const bool has_born = born.count > 0;
        if (has_born) {
            s.sort_by_position(born);
            s.advance(born, first, s.next_counts.data());
            Storage::append(sp, born);
        }
        fold_images<<<blocks(s.field_count), threads>>>(s.field_count, s.owner.data(), s.deposit.data());
        apply_current<<<blocks(s.field_count), threads>>>(s.field_count, s.owner.data(), s.electric_mask.data(),
                                                          s.deposit.data(), 1.0 / dt, s.electric.data(),
                                                          sp.current.data());
        s.enqueue_sort_from_counts(sp, s.next_counts.data());
        s.host_error.download(s.error.data());
        s.host_count.download(sp.cell_begin.data() + s.cell_count);
        s.host_occupied.download(s.selected.data());
        s.host_losses_sp.download(sp.losses.data());
        if (has_born)
            s.host_losses_born.download(born.losses.data());
        check(cudaStreamSynchronize(nullptr), "sync symplectic CUDA particle pass");
        const int error = s.host_error.value();
        if (error != 0) {
            valid = error;
            break;
        }
        sp.count = s.host_count.value();
        sp.occupied_count = s.host_occupied.value();
        const DeviceLosses& losses = s.host_losses_sp.value();
        const DeviceLosses empty_losses{};
        const DeviceLosses& born_losses = has_born ? s.host_losses_born.value() : empty_losses;
        for (int face = 0; face < face_count; ++face) {
            sp.host_losses.energy[face] = losses.energy[face] + born_losses.energy[face];
            sp.host_losses.count[face] = losses.count[face] + born_losses.count[face];
        }
    }
    if (valid == 2)
        throw std::runtime_error("symplectic CUDA pass left a particle outside the field storage");
    check(cudaGetLastError(), "symplectic CUDA particle pass");
    return valid == 0;
}

void State::field_flow(double dt) {
    Storage& s = *storage_;
    const int n = s.field_count;
    const double half = 0.5 * dt;
    add_curl<<<blocks(n), threads>>>(n, s.curl_b, s.electric_mask.data(), s.magnetic.data(), half, s.electric.data());
    check(cudaMemcpyAsync(s.kick_field.data(), s.electric.data(), n * sizeof(double), cudaMemcpyDeviceToDevice),
          "copy CUDA kick field");
    add_curl<<<blocks(n), threads>>>(n, s.curl_e, s.magnetic_mask.data(), s.kick_field.data(), -dt, s.magnetic.data());
    add_curl<<<blocks(n), threads>>>(n, s.curl_b, s.electric_mask.data(), s.magnetic.data(), half, s.electric.data());
    check(cudaGetLastError(), "symplectic CUDA field flow");
}

Losses State::losses(int species) const {
    return storage_->species[species].host_losses;
}

int State::particle_count(int species) const {
    return storage_->species[species].count;
}

void State::download_fields(double* electric, double* magnetic) const {
    storage_->electric.download(electric, storage_->field_count);
    if (magnetic != nullptr)
        storage_->magnetic.download(magnetic, storage_->field_count);
}

void State::download_current(int species, double* current) const {
    storage_->species[species].current.download(current, storage_->field_count);
}

Vector3R State::kinetic_components(int species) const {
    Storage& s = *storage_;
    const DeviceSpecies& sp = s.species[species];
    s.kinetic.clear();
    if (sp.count > 0)
        kinetic_sums<<<blocks(sp.count), threads>>>(view(sp.particles, sp.capacity), sp.count, 0.5 * sp.mass * sp.mpw,
                                                    s.kinetic.data());
    double host[3];
    s.kinetic.download(host, 3);
    return {host[0], host[1], host[2]};
}

void State::download_charge_density(double* density) const {
    Storage& s = *storage_;
    s.deposit.clear();
    for (const DeviceSpecies& sp : s.species)
        if (sp.count > 0 && sp.charge != 0.0)
            deposit_linear_charge<<<blocks(sp.count), threads>>>(view(sp.particles, sp.capacity), sp.count, s.mesh,
                                                                 sp.mpw * sp.charge, s.deposit.data());
    s.deposit.download(density, s.cell_count);
}

void State::download_electric_divergence(double* divergence) const {
    Storage& s = *storage_;
    divergence_rows<<<blocks(s.cell_count), threads>>>(s.cell_count, s.div_e_offsets.data(), s.div_e_columns.data(),
                                                       s.div_e_values.data(), s.electric.data(), s.deposit.data());
    s.deposit.download(divergence, s.cell_count);
}

FieldValues State::field_values() const {
    Storage& s = *storage_;
    s.field_sums.clear();
    reduce_fields<<<blocks(s.cell_count), threads>>>(s.mesh, s.electric.data(), s.magnetic.data(),
                                                     s.energy_nodes.data(), s.divergence_cells.data(),
                                                     s.field_sums.data());
    FieldReduction sums;
    s.field_sums.download(&sums, 1);
    return {0.5 * sums.electric, 0.5 * sums.magnetic, __builtin_bit_cast(double, sums.divergence_bits)};
}

void State::download_particles(int species, std::vector<Particle>& particles) const {
    const DeviceSpecies& sp = storage_->species[species];
    std::vector<double> planes(6 * std::size_t(sp.count));
    for (int plane = 0; plane < 6; ++plane)
        check(cudaMemcpy(planes.data() + plane * std::size_t(sp.count), sp.particles.data() + plane * sp.capacity,
                         sp.count * sizeof(double), cudaMemcpyDeviceToHost),
              "download CUDA particles");
    particles.resize(sp.count);
    for (int i = 0; i < sp.count; ++i)
        for (int d = 0; d < 3; ++d) {
            particles[i].position[d] = planes[d * std::size_t(sp.count) + i];
            particles[i].velocity[d] = planes[(3 + d) * std::size_t(sp.count) + i];
        }
}
}   // namespace symplectic_cuda
