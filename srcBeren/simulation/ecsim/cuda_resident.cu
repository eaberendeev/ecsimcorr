#include <cub/block/block_reduce.cuh>
#include <thrust/device_ptr.h>
#include <thrust/remove.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>

#include "coupling/shape.h"
#include "cuda_field_solver.h"
#include "cuda_gather.cuh"
#include "cuda_memory.cuh"
#include "cuda_resident.h"
#include "include/config.h"
#include "particles/boris_velocity.h"

namespace ecsim_cuda {
namespace {
constexpr int threads = 128;

unsigned blocks(int count) {
    return (std::size_t(count) + threads - 1) / threads;
}

__device__ int thread_index() {
    return blockIdx.x * blockDim.x + threadIdx.x;
}

__device__ Vector3R normalized(const Vector3R& point, const ResidentGrid& grid) {
    return {point[0] / grid.cell_size[0], point[1] / grid.cell_size[1], point[2] / grid.cell_size[2]};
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

__device__ Vector3R wrap(Vector3R coord, const ResidentGrid& grid, const Vector3I& periods) {
    for (int axis = 0; axis < 3; ++axis) {
        const double lo = grid.lower[axis], hi = grid.upper[axis];
        if (periods[axis] == 0 || (coord[axis] >= lo && coord[axis] < hi))
            continue;
        const double length = hi - lo;
        coord[axis] = lo + fmod(coord[axis] - lo, length);
        if (coord[axis] < lo)
            coord[axis] += length;
        if (coord[axis] >= hi)
            coord[axis] = lo;
    }
    return coord;
}

__device__ int csr_position(int row, int column, const DeviceCsr& csr) {
    int first = csr.offsets[row];
    int last = csr.offsets[row + 1];
    const int end = last;
    while (first < last) {
        const int middle = first + (last - first) / 2;
        if (csr.columns[middle] < column)
            first = middle + 1;
        else
            last = middle;
    }
    return first < end && csr.columns[first] == column ? first : -1;
}

__global__ void assemble(const ResidentParticle* particles, int count, ResidentGrid grid, const double* magnetic,
                         const int* unknown, double half_qmdt, double half_dt, double macro_charge, DeviceCsr csr,
                         double* response, double* current, int* error) {
    const int index = thread_index();
    if (index >= count)
        return;
    const ResidentParticle& particle = particles[index];
    const PointStencil stencil = linear_stencil(particle.position, grid);
    const Vector3R b = half_qmdt * gather<true>(magnetic, stencil, grid.strides);
    const double beta = macro_charge / (1.0 + b.squaredNorm());
    const double factor = half_dt * half_qmdt * beta;
    const Vector3R& velocity = particle.velocity;
    const Vector3R j = beta * (velocity + velocity.cross(b) + b * velocity.dot(b));
    const double rotation[3][3] = {{1.0 + b[0] * b[0], b[2] + b[0] * b[1], -b[1] + b[0] * b[2]},
                                   {-b[2] + b[1] * b[0], 1.0 + b[1] * b[1], b[0] + b[1] * b[2]},
                                   {b[1] + b[2] * b[0], -b[0] + b[2] * b[1], 1.0 + b[2] * b[2]}};

    int owners[3][8];
    double weights[3][8];
    for (int component = 0; component < 3; ++component) {
        for (int node = 0; node < 8; ++node) {
            double weight;
            const int storage = point_node<false>(stencil, grid.strides, component, node, weight);
            owners[component][node] = unknown[storage];
            weights[component][node] = weight;
            if (weight != 0.0)
                atomicAdd(current + storage, weight * j[component]);
        }
    }
    for (int a = 0; a < 3; ++a)
        for (int b_component = 0; b_component < 3; ++b_component)
            for (int row = 0; row < 8; ++row)
                for (int column = 0; column < 8; ++column) {
                    const double value =
                        factor * rotation[a][b_component] * weights[a][row] * weights[b_component][column];
                    if (value == 0.0 || owners[a][row] < 0 || owners[b_component][column] < 0)
                        continue;
                    const int p = csr_position(owners[a][row], owners[b_component][column], csr);
                    if (p >= 0)
                        atomicAdd(response + p, value);
                    else
                        atomicExch(error, 1);
                }
}

__global__ void measure_particles(const ResidentParticle* particles, int count, ResidentGrid grid,
                                  double kinetic_scale, double macro_charge, const int* storage_owner, double* current,
                                  Vector3R* kinetic) {
    using Reduction = cub::BlockReduce<Vector3R, threads>;
    __shared__ Reduction::TempStorage temp;
    const int i = thread_index();
    Vector3R energy;
    if (i < count) {
        const ResidentParticle& particle = particles[i];
        const Vector3R& v = particle.velocity;
        for (int d = 0; d < 3; ++d) energy[d] = kinetic_scale * v[d] * v[d];
        if (current != nullptr) {
            const PointStencil stencil = linear_stencil(particle.position, grid);
            const Vector3R moment = macro_charge * v;
            for (int component = 0; component < 3; ++component)
                for (int node = 0; node < 8; ++node) {
                    double weight;
                    const int index = point_node<false>(stencil, grid.strides, component, node, weight);
                    if (weight != 0.0)
                        atomicAdd(current + storage_owner[index], weight * moment[component]);
                }
        }
    }
    const Vector3R total = Reduction(temp).Sum(energy);
    if (threadIdx.x == 0)
        for (int d = 0; d < 3; ++d) atomicAdd(&(*kinetic)[d], total[d]);
}

__device__ int period_index(int logical, int period) {
    if (period == 0)
        return logical + GHOST_CELLS;
    const int value = logical % period;
    return (value < 0 ? value + period : value) + GHOST_CELLS;
}

__global__ void deposit_charge(const ResidentParticle* particles, int count, ResidentGrid grid, Vector3I periods,
                               double macro_charge, double* density) {
    const int i = thread_index();
    if (i >= count)
        return;
    const Vector3R coord = normalized(particles[i].position, grid);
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

__device__ void deposit_path(const Vector3R& start, const Vector3R& end, const ResidentGrid& grid,
                             const Vector3I& periods, double macro_charge, double dt, double* current, int* error) {
    const Vector3R a = normalized(start, grid), b = normalized(end, grid);
    Vector3I origin;
    double wa[3][4], wb[3][4];
    for (int axis = 0; axis < 3; ++axis) {
        origin[axis] = static_cast<int>(floor(fmin(a[axis], b[axis]) + 0.5)) - 1;
        if (fmax(a[axis], b[axis]) > origin[axis] + 2.5) {
            atomicExch(error, 2);
            return;
        }
        for (int i = 0; i < 4; ++i) {
            wa[axis][i] = Shape2(double(origin[axis] + i) - a[axis]);
            wb[axis][i] = Shape2(double(origin[axis] + i) - b[axis]);
        }
    }
    for (int component = 0; component < 3; ++component) {
        const int t0 = (component + 1) % 3, t1 = (component + 2) % 3;
        const double scale = macro_charge * grid.cell_size[component] / (6.0 * dt);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                const double transverse =
                    wb[t0][i] * (2.0 * wb[t1][j] + wa[t1][j]) + wa[t0][i] * (2.0 * wa[t1][j] + wb[t1][j]);
                Vector3I node;
                node[t0] = period_index(origin[t0] + i, periods[t0]);
                node[t1] = period_index(origin[t1] + j, periods[t1]);
                if (node[t0] < 0 || node[t0] >= grid.size[t0] || node[t1] < 0 || node[t1] >= grid.size[t1])
                    continue;
                double value = 0.0;
                for (int k = 0; k < 3; ++k) {
                    value -= scale * (wb[component][k] - wa[component][k]) * transverse;
                    node[component] = period_index(origin[component] + k, periods[component]);
                    if (value != 0.0 && node[component] >= 0 && node[component] < grid.size[component])
                        atomicAdd(current + node.dot(grid.strides) + component, value);
                }
            }
    }
}

__device__ bool outside_plane(Face face, const Vector3R& point, const ResidentGrid& grid, double eps = 0.0) {
    const int direction = static_cast<int>(face);
    const int axis = direction / 2;
    return direction % 2 == 0 ? point[axis] < grid.lower[axis] + eps : point[axis] >= grid.upper[axis] - eps;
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

__device__ void finish_path(ResidentParticle& particle, const Vector3R& start, const Vector3R& trial,
                            const ResidentGrid& grid, const Vector3I& periods, const WallTransport& transport,
                            double macro_charge, double dt, double* current, int* error) {
    const Vector3R wrapped = wrap(trial, grid, periods);
    bool inside = true;
    for (int direction = 0; direction < 6; ++direction)
        inside &= !outside_plane(static_cast<Face>(direction), wrapped, grid);
    if (inside) {
        if (current != nullptr)
            deposit_path(start, trial, grid, periods, macro_charge, dt, current, error);
        particle.position = wrapped;
        return;
    }

    Vector3R point = trial;
    const Face hit = transport.follow_path ? first_wall(start, trial, grid, transport.mask, point) : Face::UNAVAILABLE;
    const ResidentWall* wall = select_wall(transport.walls, transport.count, hit, trial, grid);
    particle.wall_event = wall != nullptr ? static_cast<int>(wall->face) : -2;
    particle.reflected =
        wall != nullptr && reflects(*wall, transport.electron, transport.mass, point, particle.velocity, grid);
    particle.position = trial;
    if (particle.reflected) {
        const double plane = wall->face == Face::ZMIN ? grid.lower[2] : grid.upper[2];
        particle.position[2] = 2.0 * plane - trial[2];
    }
    if (current == nullptr)
        return;
    if (hit != Face::UNAVAILABLE && particle.reflected) {
        deposit_path(start, point, grid, periods, macro_charge, dt, current, error);
        deposit_path(point, particle.position, grid, periods, macro_charge, dt, current, error);
        return;
    }
    if (hit != Face::UNAVAILABLE) {
        const int direction = static_cast<int>(hit);
        const int axis = direction / 2;
        point[axis] += (direction % 2 == 0 ? -0.5 : 0.5) * grid.cell_size[axis];
    }
    deposit_path(start, point, grid, periods, macro_charge, dt, current, error);
}

__global__ void move_particles(ResidentParticle* particles, int count, ResidentGrid grid, Vector3I periods, double dt,
                               double drift, double qm, double macro_charge, double kinetic_scale,
                               const double* electric, const double* magnetic, WallTransport transport, double* current,
                               double* power_energy, int* error) {
    const int index = thread_index();
    if (index >= count)
        return;
    ResidentParticle& particle = particles[index];
    if (electric != nullptr) {
        const PointStencil stencil = linear_stencil(particle.position, grid);
        const Vector3R e = gather<false>(electric, stencil, grid.strides);
        const Vector3R b = gather<true>(magnetic, stencil, grid.strides);
        const Vector3R velocity = borisPusher::updated_velocity(particle.velocity, dt * qm, e, b);
        if (power_energy != nullptr) {
            atomicAdd(power_energy, 0.5 * macro_charge * (particle.velocity + velocity).dot(e));
            atomicAdd(power_energy + 1, kinetic_scale * velocity.squaredNorm());
        }
        particle.velocity = velocity;
    }
    if (drift != 0.0) {
        const Vector3R start = particle.position;
        const Vector3R end = start + drift * particle.velocity;
        finish_path(particle, start, end, grid, periods, transport, macro_charge, dt, current, error);
    }
}

__global__ void finish_wall_events(ResidentParticle* particles, int count, double kinetic_scale,
                                   ResidentWallEvents* events) {
    const int i = thread_index();
    if (i >= count || particles[i].wall_event < 0)
        return;
    ResidentParticle& particle = particles[i];
    const int face = particle.wall_event;
    if (particle.reflected) {
        particle.velocity[2] = -particle.velocity[2];
        particle.wall_event = -1;
        particle.reflected = false;
        atomicAdd(&events->reflected[face], 1);
    } else {
        atomicAdd(&events->lost[face], 1);
        atomicAdd(&events->lost_energy[face], kinetic_scale * particle.velocity.squaredNorm());
    }
}

struct RemovedAtWall {
    BEREN_HOST_DEVICE bool operator()(const ResidentParticle& particle) const {
        return particle.wall_event != -1;
    }
};

__global__ void combine(int count, double a, const double* x, double b, const double* y, double* out) {
    const int i = thread_index();
    if (i < count)
        out[i] = a * x[i] + b * y[i];
}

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

__global__ void right_hand_side(int count, const int* unknown, const int* storage_owner, const double* electric,
                                const double* curl_magnetic, const double* current, const double* current_scale,
                                const double* extra, bool correction, double dt, double* rhs) {
    const int i = thread_index();
    if (i < count) {
        const double term = correction ? extra[i] : (unknown[i] >= 0 ? -extra[unknown[i]] : 0.0);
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

__global__ void mask_response(int count, const char* mask, double* response) {
    const int i = thread_index();
    if (i < count && mask[i] == 0)
        response[i] = 0.0;
}

__global__ void assemble_predictor(int count, const double* fixed, const double* response, double* predictor) {
    const int i = thread_index();
    if (i < count)
        predictor[i] = fixed[i] != 0.0 || fabs(response[i]) > LMAT_VALUE_TOLERANCE ? fixed[i] + response[i] : 0.0;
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
    const int i = thread_index();
    if (i < count && storage_owner[i] == i)
        atomicAdd(result, (0.5 * (e[i] + en[i]) + external[i]) * scale[i] * current[i]);
}

__global__ void rescale(ResidentParticle* particles, int count, double dt, const double* reduced, int* error) {
    const int i = thread_index();
    if (i >= count || reduced[1] <= 0.0)
        return;
    const double lambda = sqrt(1.0 + dt * (reduced[2] - reduced[0]) / reduced[1]);
    if (!isfinite(lambda) || lambda <= 0.0) {
        if (i == 0)
            atomicExch(error, 3);
        return;
    }
    particles[i].velocity = lambda * particles[i].velocity;
}

std::unique_ptr<FieldSolver> static_matrix(const HostCsr& csr) {
    return std::make_unique<FieldSolver>(csr.rows, csr.offsets, csr.columns, csr.values, false);
}
}   // namespace

namespace {
constexpr int max_resident_particles = std::numeric_limits<int>::max() / threads * threads;

int checked_particle_count(std::size_t count) {
    if (count > max_resident_particles)
        throw std::length_error("Resident CUDA species exceeds the particle index range");
    return static_cast<int>(count);
}

struct DeviceSpecies {
    DeviceSpecies(const ResidentSpeciesInput& input, int field_count)
        : count(checked_particle_count(input.particles.size())),
          mass(input.mass),
          electron(input.reflects_as_electron),
          charge_to_mass(input.charge / input.mass),
          macro_charge(input.charge * input.weight),
          kinetic_scale(0.5 * input.mass * input.weight),
          particles(count),
          current(field_count),
          kinetic(1),
          reductions(3),
          events(1) {
        particles.upload(input.particles.data());
    }

    int count;
    double mass;
    bool electron;
    double charge_to_mass;
    double macro_charge;
    double kinetic_scale;
    DeviceBuffer<ResidentParticle> particles;
    DeviceBuffer<double> current;
    DeviceBuffer<Vector3R> kinetic;
    DeviceBuffer<double> reductions;
    DeviceBuffer<ResidentWallEvents> events;
};
}   // namespace

struct ResidentState::Storage {
    Storage(const ResidentInput& input, const std::vector<ResidentSpeciesInput>& initial_species)
        : grid(input.grid),
          periods(input.periods),
          dt(input.dt),
          field_count(grid.field_count),
          unknown_count(input.correction.rows),
          nonzeros(input.response_pattern.offsets[unknown_count]),
          has_nonperiodic(periods[0] == 0 || periods[1] == 0 || periods[2] == 0),
          wall_count(static_cast<int>(input.walls.size())),
          dirichlet_count(input.boundary.dirichlet_count),
          owner(unknown_count),
          unknown(field_count),
          csr_offsets(unknown_count + 1),
          csr_columns(nonzeros),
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
          response_mask(nonzeros),
          walls(wall_count),
          fixed(nonzeros),
          response(nonzeros),
          predictor_values(nonzeros),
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
          divergence_columns(input.divergence.rows == 0 ? 0 : input.divergence.offsets[input.divergence.rows]),
          divergence_values(divergence_columns.capacity()),
          density_scale(input.divergence.rows),
          curl_e(static_matrix(input.curl_e)),
          curl_b(static_matrix(input.curl_b)),
          maxwell(static_matrix(input.maxwell_term)),
          corrector(std::make_unique<FieldSolver>(input.correction.rows, input.correction.offsets,
                                                  input.correction.columns, input.correction.values,
                                                  input.mixed_precision)),
          response_csr{unknown_count, nonzeros, csr_offsets.data(), csr_columns.data(), response.data()},
          divergence_csr{input.divergence.rows, static_cast<int>(divergence_columns.capacity()),
                         divergence_offsets.data(), divergence_columns.data(), divergence_values.data()} {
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
        divergence_offsets.upload(input.divergence.offsets);
        divergence_columns.upload(input.divergence.columns);
        divergence_values.upload(input.divergence.values);
        port_field.upload(input.boundary.port_field);
        response_mask.upload(input.boundary.response_mask);
        walls.upload(input.walls.data());
        for (const ResidentWall& wall : input.walls) wall_mask |= 1u << static_cast<int>(wall.face);
        csr_offsets.upload(input.response_pattern.offsets);
        csr_columns.upload(input.response_pattern.columns);
        predictor_values.clear();
        response_operator = std::make_unique<FieldSolver>(response_csr, false);
        predictor = std::make_unique<FieldSolver>(
            DeviceCsr{unknown_count, nonzeros, csr_offsets.data(), csr_columns.data(), predictor_values.data()},
            input.mixed_precision);
        std::vector<double> fixed_values(nonzeros, 0.0);
        for (int i = 0; i < input.fixed_count; ++i) fixed_values[input.fixed_positions[i]] = input.fixed_values[i];
        fixed.upload(fixed_values.data());
        e.upload(input.electric);
        b.upload(input.magnetic);
        external_e.upload(input.imposed_electric);
        external_b.upload(input.imposed_magnetic);
        damping.upload(input.damping);
        species.reserve(initial_species.size());
        for (const ResidentSpeciesInput& input_species : initial_species)
            species.push_back(std::make_unique<DeviceSpecies>(input_species, field_count));
    }

    void measure_charge(DeviceBuffer<double>& density) {
        density.reserve(divergence_csr.rows);
        density.clear();
        for (const std::unique_ptr<DeviceSpecies>& entry : species) {
            const DeviceSpecies& sp = *entry;
            if (sp.macro_charge != 0.0 && sp.count != 0)
                deposit_charge<<<blocks(sp.count), threads>>>(sp.particles.data(), sp.count, grid, periods,
                                                              sp.macro_charge, density.data());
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

    void move(DeviceSpecies& sp, double drift, bool push, bool deposit) {
        if (sp.count == 0)
            return;
        const WallTransport transport{
            walls.data(), wall_count, wall_mask, sp.electron, deposit && sp.charge_to_mass != 0.0, sp.mass};
        move_particles<<<blocks(sp.count), threads>>>(
            sp.particles.data(), sp.count, grid, periods, dt, drift, sp.charge_to_mass, sp.macro_charge,
            sp.kinetic_scale, push && sp.charge_to_mass != 0.0 ? combined_e.data() : nullptr, combined_b.data(),
            transport, deposit && sp.macro_charge != 0.0 ? sp.current.data() : nullptr,
            push && deposit ? sp.reductions.data() : nullptr, error.data());
        check(cudaGetLastError(), "advance resident CUDA particles");
    }

    void apply_wall_events(DeviceSpecies& sp) {
        if (!has_nonperiodic || sp.count == 0)
            return;
        finish_wall_events<<<blocks(sp.count), threads>>>(sp.particles.data(), sp.count, sp.kinetic_scale,
                                                          sp.events.data());
        check(cudaGetLastError(), "account for resident CUDA wall events");
        const thrust::device_ptr<ResidentParticle> first(sp.particles.data());
        sp.count = static_cast<int>(thrust::remove_if(first, first + sp.count, RemovedAtWall{}) - first);
    }

    void solve_electric(FieldSolver& solver, const double* current, const double* extra, bool correction, double* out) {
        right_hand_side<<<blocks(field_count), threads>>>(field_count, unknown.data(), storage_owner.data(), e.data(),
                                                          curl.data(), current, current_scale.data(), extra, correction,
                                                          correction ? dt : 0.5 * dt, storage_rhs.data());
        if (dirichlet_count != 0)
            set_dirichlet<<<blocks(dirichlet_count), threads>>>(dirichlet_count, dirichlet_rows.data(),
                                                                dirichlet_values.data(), storage_rhs.data());
        compact_rhs<<<blocks(unknown_count), threads>>>(unknown_count, owner.data(), storage_rhs.data(),
                                                        fixed_offsets.data(), fixed_indices.data(),
                                                        fixed_coefficients.data(), rhs.data());
        restrict_field<<<blocks(unknown_count), threads>>>(unknown_count, owner.data(), e.data(), guess.data());
        solver.solve_device(rhs.data(), guess.data(), SLE_SOLVER_MAX_ITERATIONS, SLE_SOLVER_TOLERANCE);
        prolong_field<<<blocks(field_count), threads>>>(field_count, unknown.data(), guess.data(), storage_rhs.data(),
                                                        electric_scale.data(), electric_offset.data(), out);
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
    const int field_count, unknown_count, nonzeros;
    const bool has_nonperiodic;
    const int wall_count, dirichlet_count;
    unsigned wall_mask = 0;
    DeviceBuffer<int> owner, unknown, csr_offsets, csr_columns;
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
    DeviceBuffer<int> divergence_offsets, divergence_columns;
    DeviceBuffer<double> divergence_values, density_scale, charge_before, charge_after;
    DeviceBuffer<ContinuityReduction> continuity_result;
    std::unique_ptr<FieldSolver> curl_e, curl_b, maxwell, corrector;
    DeviceCsr response_csr, divergence_csr;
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
    if (particles.size() > static_cast<std::size_t>(max_resident_particles - sp.count))
        throw std::length_error("Resident CUDA species exceeds the particle index range");
    const int new_count = sp.count + static_cast<int>(particles.size());
    if (static_cast<std::size_t>(new_count) > sp.particles.capacity()) {
        const std::size_t capacity = std::min<std::size_t>(
            max_resident_particles, std::max<std::size_t>(new_count, sp.particles.capacity() * 2));
        DeviceBuffer<ResidentParticle> next(capacity);
        if (sp.count != 0)
            check(cudaMemcpy(next.data(), sp.particles.data(), std::size_t(sp.count) * sizeof(ResidentParticle),
                             cudaMemcpyDeviceToDevice),
                  "grow resident CUDA population");
        sp.particles.swap(next);
    }
    check(cudaMemcpy(sp.particles.data() + sp.count, particles.data(), particles.size() * sizeof(ResidentParticle),
                     cudaMemcpyHostToDevice),
          "upload newly injected resident CUDA particles");
    sp.count = new_count;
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

double ResidentState::step(bool correction, ResidentContinuity* continuity) {
    Storage& s = *state_;
    const unsigned storage_blocks = blocks(s.field_count), field_blocks = blocks(s.unknown_count);
    s.error.clear();
    s.response.clear();
    s.raw_predicted.clear();
    s.current_predicted.clear();
    s.port_power.clear();
    if (continuity != nullptr)
        s.measure_charge(s.charge_before);
    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.b.data(), 1.0, s.external_b.data(), s.combined_b.data());
    for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
        DeviceSpecies& sp = *entry;
        sp.events.clear();
        sp.current.clear();
        if (correction)
            sp.reductions.clear();
        s.move(sp, sp.charge_to_mass == 0.0 || !correction ? s.dt : 0.5 * s.dt, false, correction);
        s.apply_wall_events(sp);
        if (sp.macro_charge == 0.0 || sp.count == 0)
            continue;
        assemble<<<blocks(sp.count), threads>>>(sp.particles.data(), sp.count, s.grid, s.combined_b.data(),
                                                s.unknown.data(), 0.5 * sp.charge_to_mass * s.dt, 0.5 * s.dt,
                                                sp.macro_charge, s.response_csr, s.response.data(),
                                                s.raw_predicted.data(), s.error.data());
        check(cudaGetLastError(), "assemble resident CUDA response");
    }

    // I-M and the response share one immutable CSR pattern. The numeric values
    // of both the predictor matrix and the right-hand side stay on the device.
    filtered_power<<<storage_blocks, threads>>>(s.field_count, s.storage_owner.data(), s.port_field.data(),
                                                s.raw_predicted.data(), s.port_power.data());
    fold_current<<<storage_blocks, threads>>>(s.field_count, s.storage_owner.data(), s.raw_predicted.data(),
                                              s.current_predicted.data());
    mask_response<<<blocks(s.nonzeros), threads>>>(s.nonzeros, s.response_mask.data(), s.response.data());
    assemble_predictor<<<blocks(s.nonzeros), threads>>>(s.nonzeros, s.fixed.data(), s.response.data(),
                                                        s.predictor_values.data());
    restrict_field<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.external_e.data(), s.guess.data());
    s.response_operator->multiply_device(s.guess.data(), s.fixed_term.data());
    s.curl_b->multiply_device(s.b.data(), s.curl.data());
    s.predictor->update_device_values();
    s.solve_electric(*s.predictor, s.current_predicted.data(), s.fixed_term.data(), false, s.ep.data());
    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.ep.data(), 1.0, s.external_e.data(),
                                         s.combined_e.data());

    if (correction) {
        s.current_total.clear();
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
            DeviceSpecies& sp = *entry;
            if (sp.charge_to_mass == 0.0)
                continue;
            s.move(sp, 0.5 * s.dt, true, true);
            combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.current_total.data(), 1.0, sp.current.data(),
                                                 s.current_total.data());
        }
        s.maxwell->multiply_device(s.e.data(), s.dynamic_term.data());
        s.solve_electric(*s.corrector, s.current_total.data(), s.dynamic_term.data(), true, s.en.data());
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
            DeviceSpecies& sp = *entry;
            if (sp.macro_charge != 0.0 && sp.count != 0) {
                work<<<storage_blocks, threads>>>(s.field_count, s.storage_owner.data(), s.e.data(), s.en.data(),
                                                  s.external_e.data(), sp.current.data(), s.current_scale.data(),
                                                  sp.reductions.data() + 2);
                rescale<<<blocks(sp.count), threads>>>(sp.particles.data(), sp.count, s.dt, sp.reductions.data(),
                                                       s.error.data());
            }
            if (sp.charge_to_mass != 0.0)
                s.apply_wall_events(sp);
        }
    } else {
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) s.move(*entry, 0.0, true, false);
        combine<<<storage_blocks, threads>>>(s.field_count, 2.0, s.ep.data(), -1.0, s.e.data(), s.en.data());
        apply_field_mask<<<storage_blocks, threads>>>(s.field_count, s.electric_scale.data(), s.electric_offset.data(),
                                                      s.en.data());
    }

    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.e.data(), 1.0, s.en.data(), s.combined_e.data());
    if (!correction) {
        restrict_field<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.combined_e.data(), s.guess.data());
        s.response_operator->multiply_device(s.guess.data(), s.fixed_term.data());
    }
    s.curl_e->multiply_device(s.combined_e.data(), s.curl.data());
    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.b.data(), -0.5 * s.dt, s.curl.data(), s.bn.data());
    apply_field_mask<<<storage_blocks, threads>>>(s.field_count, s.magnetic_scale.data(), nullptr, s.bn.data());
    for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
        DeviceSpecies& sp = *entry;
        sp.kinetic.clear();
        if (sp.count != 0)
            measure_particles<<<blocks(sp.count), threads>>>(
                sp.particles.data(), sp.count, s.grid, sp.kinetic_scale, sp.macro_charge, s.storage_owner.data(),
                !correction && sp.macro_charge != 0.0 ? sp.current.data() : nullptr, sp.kinetic.data());
    }
    check(cudaGetLastError(), "advance resident CUDA fields");
    s.validate_step();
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
    s.ep.download(predictor);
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

void ResidentState::download_particles(int species, ResidentParticle* particles) const {
    const DeviceSpecies& sp = *state_->species.at(species);
    sp.particles.download(particles, sp.count);
}

void ResidentState::download_current(int species, double* current) {
    Storage& s = *state_;
    const DeviceSpecies& sp = *s.species.at(species);
    expand_current<<<blocks(s.field_count), threads>>>(
        s.field_count, s.storage_owner.data(), s.current_scale.data(), sp.current.data(), s.combined_e.data());
    check(cudaGetLastError(), "snapshot resident CUDA deposited current");
    s.combined_e.download(current);
}

Vector3R ResidentState::kinetic_components(int species) const {
    Vector3R kinetic;
    state_->species.at(species)->kinetic.download(&kinetic);
    return kinetic;
}

int ResidentState::particle_count(int species) const {
    return state_->species.at(species)->count;
}

ResidentWallEvents ResidentState::wall_events(int species) const {
    ResidentWallEvents events{};
    if (state_->has_nonperiodic)
        state_->species.at(species)->events.download(&events);
    return events;
}
}   // namespace ecsim_cuda
