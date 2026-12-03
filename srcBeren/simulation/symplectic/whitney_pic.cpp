#include "whitney_pic.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iterator>
#include <source_location>

#include "coupling/esirkepov.h"
#include "coupling/gather.h"
#include "runtime/profiler.h"
#include "utils/memory.h"

namespace symplectic {
namespace {
// The flows of one pass keep a particle within one cell of its bucket: four nodes per
// axis, starting one below.
constexpr int PATCH_SIZE = 4;
using Patch = CurrentBuffer<PATCH_SIZE>;

constexpr int BATCH_WIDTH = 4;
// Use batches only when a bucket contains several full groups.
constexpr int BATCH_THRESHOLD = 16;

// What the particles of one bucket share while B is fixed.
struct BucketFlow {
    Patch magnetic;
    Patch electric;   // loaded only for a kick
    Patch current;
    Vector3I origin;   // logical node of patch node (0, 0, 0)
    const Grid* grid;
    Vector3R cell_size;
    double qm, qw;
};

// Distances between neighboring patch nodes in the flat patch storage.
constexpr int PATCH_STRIDE[3] = {Patch::idx(1, 0, 0, 0), Patch::idx(0, 1, 0, 0), Patch::idx(0, 0, 1, 0)};

// The part of a patch that lies in storage. Only a particle lying exactly on the
// last stored plane addresses the nodes beyond it, and then with zero weight.
struct PatchRange {
    Vector3I begin, end;

    PatchRange(const Field3d& field, const Vector3I& storage_origin) {
        for (int d = 0; d < 3; ++d) {
            begin[d] = std::max(0, -storage_origin[d]);
            end[d] = std::min(PATCH_SIZE, field.sizes()[d] - storage_origin[d]);
        }
    }
};

void load_patch(const Field3d& field, const Vector3I& storage_origin, Patch& patch, const Field3d* imposed = nullptr) {
    const PatchRange range(field, storage_origin);
    patch.zero();
    for (int x = range.begin.x(); x < range.end.x(); ++x)
        for (int y = range.begin.y(); y < range.end.y(); ++y)
            for (int z = range.begin.z(); z < range.end.z(); ++z)
                for (int d = 0; d < 3; ++d) {
                    const int i = storage_origin.x() + x, j = storage_origin.y() + y, k = storage_origin.z() + z;
                    patch(x, y, z, d) = field(i, j, k, d) + (imposed ? (*imposed)(i, j, k, d) : 0.0);
                }
}

// Patches of neighboring buckets overlap. Slow particles leave most of a patch
// untouched, so the atomic update is paid only for the edges that received current.
void flush_patch(const Patch& patch, const Vector3I& storage_origin, Field3d& field) {
    const PatchRange range(field, storage_origin);
    for (int x = range.begin.x(); x < range.end.x(); ++x)
        for (int y = range.begin.y(); y < range.end.y(); ++y)
            for (int z = range.begin.z(); z < range.end.z(); ++z)
                for (int d = 0; d < 3; ++d) {
                    const double value = patch(x, y, z, d);
                    if (value == 0)
                        continue;
#pragma omp atomic update
                    field(storage_origin.x() + x, storage_origin.y() + y, storage_origin.z() + z, d) += value;
                }
}

// Particles of one bucket advanced together, one lane per particle. Every lane runs
// the same code with the same index arithmetic. A padding lane stands still, so its
// paths, and with them all its contributions, are exactly zero.
template <int width>
struct ParticleBatch {
    double coord[3][width];
    double velocity[3][width];
    double fraction[3][width];   // position inside the cell, in cell units
    int node[3][width];          // patch node of the cell
};

// Rotation of the transverse velocity and current of one path segment starting at patch node `node`.
template <int axis, int width>
void add_segment(BucketFlow& flow, ParticleBatch<width>& batch, int lane, int node, double rotation, double charge) {
    constexpr int a = (axis + 1) % 3, b = (axis + 2) % 3;
    const double fa = batch.fraction[a][lane], fb = batch.fraction[b][lane];
    const VectorView<const double> magnetic(flow.magnetic.data_.data(), 3 * PATCH_SIZE * PATCH_SIZE * PATCH_SIZE);
    VectorView<double> current(flow.current.data_.data(), 3 * PATCH_SIZE * PATCH_SIZE * PATCH_SIZE);

    // B_a is linear along a and constant across it; likewise B_b.
    const double ba = (1 - fa) * magnetic[node + a] + fa * magnetic[node + PATCH_STRIDE[a] + a];
    const double bb = (1 - fb) * magnetic[node + b] + fb * magnetic[node + PATCH_STRIDE[b] + b];
    batch.velocity[a][lane] -= rotation * bb;
    batch.velocity[b][lane] += rotation * ba;

    const int edge = node + axis;
    current[edge] += charge * (1 - fa) * (1 - fb);
    current[edge + PATCH_STRIDE[b]] += charge * (1 - fa) * fb;
    current[edge + PATCH_STRIDE[a]] += charge * fa * (1 - fb);
    current[edge + PATCH_STRIDE[a] + PATCH_STRIDE[b]] += charge * fa * fb;
}

// Exact flow of H_axis for every lane, from its coordinate to `coordinate`: dt*v_axis
// away, or less when a wall stops the particle. The transverse position is fixed, so a
// path is cut only at the plane it crosses: one segment in the starting cell and, for
// the lanes that cross, one in the neighbor.
template <int axis, int width>
bool advance_axis(BucketFlow& flow, ParticleBatch<width>& batch, const double (&coordinate)[width]) {
    // Locals: the batch stores must not look as if they could change the flow.
    const double h = flow.cell_size[axis];
    const int origin = flow.origin[axis];
    double end[width], end_fraction[width];
    int step[width];
    bool valid = true;

    // End of the path in the cell coordinates of the bucket sorting: it must lie in
    // the starting cell or in a neighbor, as the segments require. The planes are
    // tested before the starting cell is subtracted, so rounding cannot cross one.
    // The comparisons also reject NaN.
    for (int lane = 0; lane < width; ++lane) {
        end[lane] = flow.grid->to_cell_coordinate(coordinate[lane], axis);
        const int cell = origin + batch.node[axis][lane];
        valid &= (end[lane] >= cell - 1) & (end[lane] < cell + 2);
    }
    if (!valid)
        return false;
    // The end cell must also lie within one cell of the bucket, inside the patch.
    for (int lane = 0; lane < width; ++lane) {
        const double end_cell = std::floor(end[lane]);
        step[lane] = static_cast<int>(end_cell) - (origin + batch.node[axis][lane]);
        end_fraction[lane] = end[lane] - end_cell;
        const int end_node = batch.node[axis][lane] + step[lane];
        valid &= (end_node >= 0) & (end_node <= PATCH_SIZE - 2);
    }
    if (!valid)
        return false;

    int start[width];
    double path[2][width];
    int crossing[width];
    int crossings = 0;
    for (int lane = 0; lane < width; ++lane) {
        const double end = end_fraction[lane];
        const double inside = step[lane] == 0 ? end : (step[lane] > 0 ? 1.0 : 0.0);
        const double beyond = step[lane] == 0 ? 0.0 : (step[lane] > 0 ? end : end - 1);
        path[0][lane] = (inside - batch.fraction[axis][lane]) * h;
        path[1][lane] = beyond * h;
        batch.coord[axis][lane] = coordinate[lane];
        batch.fraction[axis][lane] = end;

        start[lane] = PATCH_STRIDE[0] * batch.node[0][lane] + PATCH_STRIDE[1] * batch.node[1][lane] +
                      PATCH_STRIDE[2] * batch.node[2][lane];
        batch.node[axis][lane] += step[lane];
        crossing[crossings] = lane;
        crossings += step[lane] != 0;
    }
    const double qm = flow.qm, qw = flow.qw;

    // The segment in the starting cell, for every lane.
    for (int lane = 0; lane < width; ++lane)
        add_segment<axis>(flow, batch, lane, start[lane], qm * path[0][lane], qw * path[0][lane]);
    // The segment in the neighbor, only for the lanes that crossed a plane.
    for (int k = 0; k < crossings; ++k) {
        const int lane = crossing[k];
        add_segment<axis>(flow, batch, lane, start[lane] + step[lane] * PATCH_STRIDE[axis], qm * path[1][lane],
                          qw * path[1][lane]);
    }
    return true;
}

template <int axis, int width>
bool advance_axis(BucketFlow& flow, ParticleBatch<width>& batch, double dt) {
    double coordinate[width];
    for (int lane = 0; lane < width; ++lane) coordinate[lane] = batch.coord[axis][lane] + dt * batch.velocity[axis][lane];
    return advance_axis<axis>(flow, batch, coordinate);
}

// v += impulse * E(x) for every lane, before any flow: every lane is in the bucket cell.
// E_d is constant along d and bilinear across it.
template <int width>
void kick(const BucketFlow& flow, ParticleBatch<width>& batch, double impulse) {
    const VectorView<const double> electric(flow.electric.data_.data(), 3 * PATCH_SIZE * PATCH_SIZE * PATCH_SIZE);
    constexpr int node = Patch::idx(1, 1, 1, 0);
    for (int lane = 0; lane < width; ++lane)
        for (int d = 0; d < 3; ++d) {
            const int a = (d + 1) % 3, b = (d + 2) % 3;
            const double fa = batch.fraction[a][lane], fb = batch.fraction[b][lane];
            const int edge = node + d;
            batch.velocity[d][lane] +=
                impulse * ((1 - fa) * ((1 - fb) * electric[edge] + fb * electric[edge + PATCH_STRIDE[b]]) +
                           fa * ((1 - fb) * electric[edge + PATCH_STRIDE[a]] +
                                 fb * electric[edge + PATCH_STRIDE[a] + PATCH_STRIDE[b]]));
        }
}

template <int width>
void load_batch(const Domain& domain, const std::vector<Particle>& bucket, int first, const Vector3I& bucket_cell,
                ParticleBatch<width>& batch) {
    for (int lane = 0; lane < width; ++lane) {
        const Particle& p = bucket[first + lane];
        for (int d = 0; d < 3; ++d) {
            const double u_d = domain.grid.to_cell_coordinate(p.coord[d], d);
            batch.coord[d][lane] = p.coord[d];
            batch.velocity[d][lane] = p.velocity[d];
            batch.fraction[d][lane] = u_d - bucket_cell[d];
            batch.node[d][lane] = 1;
        }
    }
}

template <int width>
void store_batch(const ParticleBatch<width>& batch, int first, std::vector<Particle>& bucket) {
    for (int lane = 0; lane < width; ++lane)
        for (int d = 0; d < 3; ++d) {
            bucket[first + lane].coord[d] = batch.coord[d][lane];
            bucket[first + lane].velocity[d] = batch.velocity[d][lane];
        }
}

// One group of particles of a bucket: the kick, then the flows in order. A rejected
// flow leaves the lanes between flows.
template <int width>
bool advance_batch(BucketFlow& flow, const Domain& domain, std::vector<Particle>& bucket, int first,
                   const Vector3I& bucket_cell, double impulse, const std::vector<AxisFlow>& flows) {
    ParticleBatch<width> batch;
    load_batch(domain, bucket, first, bucket_cell, batch);
    if (impulse != 0)
        kick(flow, batch, impulse);
    bool valid = true;
    // The flows of one particle do not commute: B rotates the velocity in between.
    for (size_t f = 0; f < flows.size() && valid; ++f) {
        const int axis = flows[f].axis;
        const double dt = flows[f].dt;
        valid = axis == 0 ? advance_axis<0>(flow, batch, dt)
                          : (axis == 1 ? advance_axis<1>(flow, batch, dt) : advance_axis<2>(flow, batch, dt));
    }
    store_batch(batch, first, bucket);
    return valid;
}

}   // namespace

bool reaches_wall(const Domain& domain, const FieldBoundaryConditions& boundaries, const PathPolicy& walls,
                  const Vector3I& bucket_cell) {
    if (!walls.active())
        return false;
    Vector3R low, high;
    for (int d = 0; d < 3; ++d) {
        low[d] = (bucket_cell[d] - 1) * domain.cell_size(d);
        high[d] = (bucket_cell[d] + 2) * domain.cell_size(d);
        if (!boundaries.is_periodic(d) && (low[d] < domain.geom.box_min[d] || high[d] > domain.geom.box_max[d]))
            return true;
    }
    if (!domain.geom.use_cylinder)
        return false;
    // The cylinder is convex: the corners of the cell block decide.
    for (const double x : {low.x(), high.x()})
        for (const double y : {low.y(), high.y()})
            if (!domain.geom.in_cylinder(Vector3R(x, y, low.z())))
                return true;
    return false;
}

namespace {
// The wall removes the particle at the hit. Continue only its current to a
// point with no charge support on solved nodes. This leg does not rotate v.
void deposit_wall_tail(const Domain& domain, const Vector3R& hit, const Vector3R& end, double charge,
                       Field3d& current) {
    if (charge == 0.0 || hit == end)
        return;
    const Vector3R scale = (charge / 6) * domain.cell_size();
    const std::function<void(const Stencil3D<PATCH_SIZE>&, const Stencil3D<PATCH_SIZE>&, bool)> deposit =
        [&current, &scale](const Stencil3D<PATCH_SIZE>& start, const Stencil3D<PATCH_SIZE>& finish, bool) {
            Patch tail;
            tail.zero();
            decompose_esirkepov_current(start, finish, scale.x(), scale.y(), scale.z(), tail);
            flush_patch(tail, to_storage_index(start.origin), current);
        };
    deposit_split_segment<Shape, PATCH_SIZE>(hit, end, domain, deposit);
}

// One flow of a particle near open walls: the path ends at the first wall hit, and
// the wall that removes the particle is returned in `absorbed`.
template <int axis>
bool advance_open_axis(BucketFlow& flow, ParticleBatch<1>& batch, double dt, const Domain& domain,
                       const PathPolicy& walls, Field3d& current, Face& absorbed) {
    const Vector3R start(batch.coord[0][0], batch.coord[1][0], batch.coord[2][0]);
    Vector3R trial = start;
    trial[axis] += dt * batch.velocity[axis][0];
    if (!std::isfinite(trial[axis]))
        return false;

    // Periodic coordinates can still be outside the box during a later flow.
    // Geometry of the open walls depends only on nonperiodic coordinates.
    Vector3R hit;
    const BoundaryCrossing crossing = shape_particle_path(start, trial, domain, walls, hit);
    const double coordinate[1] = {hit[axis]};
    if (!advance_axis<axis>(flow, batch, coordinate))
        return false;
    if (crossing.clipped)
        absorbed = crossing.face;
    else if (axis < 2 && walls.clips(Face::CYLINDER) && hit[axis] == domain.geom.box_max[axis])
        // The cylinder can be tangent to the excluded upper storage face.
        absorbed = Face::CYLINDER;

    if (absorbed != Face::UNAVAILABLE && flow.qw != 0) {
        Vector3R end = hit;
        if (absorbed == Face::CYLINDER)
            end = cylinder_absorbed_path_end(domain, hit, 1.0);
        else
            extend_absorbed_path_end(absorbed, domain, end);
        deposit_wall_tail(domain, hit, end, flow.qw, current);
    }
    return true;
}

// A particle of a bucket near open walls, alone: the kick, then the flows in order
// until a wall absorbs it.
bool advance_open_particle(BucketFlow& flow, const Domain& domain, const PathPolicy& walls,
                           std::vector<Particle>& bucket, int index, const Vector3I& bucket_cell, double impulse,
                           const std::vector<AxisFlow>& flows, Field3d& current, Face& absorbed) {
    ParticleBatch<1> batch;
    load_batch(domain, bucket, index, bucket_cell, batch);
    if (impulse != 0)
        kick(flow, batch, impulse);
    bool valid = true;
    for (size_t f = 0; f < flows.size() && valid && absorbed == Face::UNAVAILABLE; ++f) {
        const int axis = flows[f].axis;
        const double dt = flows[f].dt;
        valid = axis == 0 ? advance_open_axis<0>(flow, batch, dt, domain, walls, current, absorbed)
                          : (axis == 1 ? advance_open_axis<1>(flow, batch, dt, domain, walls, current, absorbed)
                                       : advance_open_axis<2>(flow, batch, dt, domain, walls, current, absorbed));
    }
    store_batch(batch, index, bucket);
    return valid;
}
}   // namespace

bool advance_particles(ParticlesArray& particles, const Field3d& B, const Field3d* external_B, const Field3d* E,
                       double kick_dt, const std::vector<AxisFlow>& flows, const FieldBoundaryConditions& boundaries,
                       const PathPolicy& walls, Field3d& current) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);
    const Domain& domain = particles.get_domain();
    const Vector3I size = domain.size();
    const double qm = particles.charge() / particles.mass();
    const double qw = particles.charge() * particles.mpw();
    const double impulse = E ? kick_dt * qm : 0;
    std::vector<std::vector<ParticlesArray::Move>> moves(omp_get_max_threads());
    std::vector<SpeciesStepState> losses(walls.active() ? omp_get_max_threads() : 0);
    int64_t count = 0;
    bool valid = true;

#pragma omp parallel for collapse(3) schedule(dynamic, particles.omp_granularity()) reduction(+ : count) \
    reduction(&& : valid)
    for (int i = 0; i < size.x(); ++i)
        for (int j = 0; j < size.y(); ++j)
            for (int k = 0; k < size.z(); ++k) {
                std::vector<Particle>& bucket = particles(i, j, k);
                if (bucket.empty())
                    continue;
                count += std::ssize(bucket);

                const Vector3I bucket_cell = to_node_index(Vector3I(i, j, k));
                const Vector3I storage_origin(i - 1, j - 1, k - 1);
                BucketFlow flow;
                flow.origin = to_node_index(storage_origin);
                flow.grid = &domain.grid;
                flow.cell_size = domain.cell_size();
                flow.qm = qm;
                flow.qw = qw;
                load_patch(B, storage_origin, flow.magnetic, external_B);
                if (E)
                    load_patch(*E, storage_origin, flow.electric);
                flow.current.zero();

                if (reaches_wall(domain, boundaries, walls, bucket_cell)) {
                    SpeciesStepState& loss = losses[omp_get_thread_num()];
                    for (int n = std::ssize(bucket) - 1; n >= 0 && valid; --n) {
                        Face absorbed = Face::UNAVAILABLE;
                        valid = advance_open_particle(flow, domain, walls, bucket, n, bucket_cell, impulse, flows,
                                                      current, absorbed);
                        if (absorbed == Face::UNAVAILABLE)
                            continue;
                        loss.add_loss(absorbed,
                                      get_energy_particle(bucket[n].velocity, particles.mass(), particles.mpw()));
                        std::swap(bucket[n], bucket.back());
                        bucket.pop_back();
                    }
                } else {
                    int first = 0;
                    if (std::ssize(bucket) >= BATCH_THRESHOLD)
                        for (; first + BATCH_WIDTH <= std::ssize(bucket) && valid; first += BATCH_WIDTH)
                            valid = advance_batch<BATCH_WIDTH>(flow, domain, bucket, first, bucket_cell, impulse,
                                                               flows);
                    for (; first < std::ssize(bucket) && valid; ++first)
                        valid = advance_batch<1>(flow, domain, bucket, first, bucket_cell, impulse, flows);
                }
                flush_patch(flow.current, storage_origin, current);

                // Particles that left the bucket cell, possibly through a periodic seam.
                const int cell = domain.sind(i, j, k);
                std::vector<ParticlesArray::Move>& outbox = moves[omp_get_thread_num()];
                for (int n = std::ssize(bucket) - 1; n >= 0; --n) {
                    Particle& p = bucket[n];
                    if (!domain.contains(p.coord))
                        p.coord = boundaries.wrap_periodic(p.coord, domain);
                    const Vector3I target = domain.storage_cell_index(p.coord);
                    const int target_cell = domain.sind(target.x(), target.y(), target.z());
                    if (target_cell != cell) {
                        outbox.push_back({p, target_cell});
                        std::swap(p, bucket.back());
                        bucket.pop_back();
                    }
                }
            }
    particles.insert_moves(moves);
    for (const SpeciesStepState& loss : losses) particles.step_state.merge_from(loss);
    timer.flat.m = sizeof(Particle) * count;
    return valid;
}

std::vector<unsigned char> magnetic_divergence_cells(const Domain& domain, const FieldBoundaryConditions* boundaries) {
    const Vector3I size = domain.size();
    bool periodic[3] = {true, true, true};
    if (boundaries)
        for (int axis = 0; axis < 3; ++axis) periodic[axis] = boundaries->is_periodic(axis);
    const bool masked = !periodic[0] || !periodic[1] || !periodic[2];

    // B_d(i) lies on the lower d-face of cell i; the last stored plane has no upper neighbor.
    std::vector<unsigned char> cells(domain.total_size(), 0);
#pragma omp parallel for collapse(3)
    for (int i = 0; i < size.x() - 1; ++i)
        for (int j = 0; j < size.y() - 1; ++j)
            for (int k = 0; k < size.z() - 1; ++k) {
                bool interior = true;
                const Vector3I cell(i, j, k);
                for (int d = 0; d < 3 && masked; ++d) {
                    Vector3I upper = cell;
                    ++upper[d];
                    interior &= domain.is_inside_node_periodic(i, j, k, FieldType::MAGNETIC, d, periodic) &&
                                domain.is_inside_node_periodic(upper.x(), upper.y(), upper.z(), FieldType::MAGNETIC, d,
                                                               periodic);
                }
                cells[domain.sind(i, j, k)] = interior;
            }
    return cells;
}

double max_magnetic_divergence(const Domain& domain, const Field3d& B, const FieldBoundaryConditions* boundaries) {
    RECORD_TIMER;
    const Vector3I size = domain.size();
    const Vector3R h = domain.cell_size();
    const std::vector<unsigned char> cells = magnetic_divergence_cells(domain, boundaries);
    double result = 0;
#pragma omp parallel for collapse(3) reduction(max : result)
    for (int i = 0; i < size.x() - 1; ++i)
        for (int j = 0; j < size.y() - 1; ++j)
            for (int k = 0; k < size.z() - 1; ++k) {
                if (!cells[domain.sind(i, j, k)])
                    continue;
                const double divergence = (B(i + 1, j, k, 0) - B(i, j, k, 0)) / h.x() +
                                          (B(i, j + 1, k, 1) - B(i, j, k, 1)) / h.y() +
                                          (B(i, j, k + 1, 2) - B(i, j, k, 2)) / h.z();
                result = std::max(result, std::abs(divergence));
            }
    return result;
}
}   // namespace symplectic
