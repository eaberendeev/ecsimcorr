#include "whitney_pic.h"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <source_location>

#include "coupling/esirkepov.h"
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

void load_patch(const Field3d& field, const Vector3I& storage_origin, Patch& patch) {
    const PatchRange range(field, storage_origin);
    patch.zero();
    for (int x = range.begin.x(); x < range.end.x(); ++x)
        for (int y = range.begin.y(); y < range.end.y(); ++y)
            for (int z = range.begin.z(); z < range.end.z(); ++z)
                for (int d = 0; d < 3; ++d)
                    patch(x, y, z, d) =
                        field(storage_origin.x() + x, storage_origin.y() + y, storage_origin.z() + z, d);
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

// Exact flow of H_axis over dt for every lane. The transverse position is fixed, so a
// path is cut only at the plane it crosses: one segment in the starting cell and, for
// the lanes that cross, one in the neighbor.
template <int axis, int width>
bool advance_axis(BucketFlow& flow, ParticleBatch<width>& batch, double dt) {
    // Locals: the batch stores must not look as if they could change the flow.
    const double h = flow.cell_size[axis], inverse_h = 1 / h;
    const double origin = flow.origin[axis];
    double coordinate[width], offset[width];
    int step[width];
    bool valid = true;

    // End of the path relative to the starting cell: it must lie in this cell or in
    // a neighbor, as the segments require. The comparisons also reject NaN.
    for (int lane = 0; lane < width; ++lane) {
        coordinate[lane] = batch.coord[axis][lane] + dt * batch.velocity[axis][lane];
        offset[lane] = coordinate[lane] * inverse_h - (origin + batch.node[axis][lane]);
        valid &= (offset[lane] >= -1) & (offset[lane] < 2);
    }
    if (!valid)
        return false;
    // The end cell must also lie within one cell of the bucket, inside the patch.
    for (int lane = 0; lane < width; ++lane) {
        // offset + 1 is not negative, so truncation is the floor.
        step[lane] = static_cast<int>(offset[lane] + 1) - 1;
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
        const double end = offset[lane] - step[lane];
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
            const double u_d = p.coord[d] * (1 / domain.cell_size(d));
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

bool advance_particles(ParticlesArray& particles, const Field3d& B, const Field3d* E, double kick_dt,
                       const std::vector<AxisFlow>& flows, const FieldBoundaryConditions& boundaries,
                       Field3d& current) {
    timer::commonTimer timer(std::source_location::current().function_name(), -1, timer::MeasureUnit::byte);
    const Domain& domain = particles.get_domain();
    const Vector3I size = domain.size();
    const double qm = particles.charge() / particles.mass();
    const double qw = particles.charge() * particles.mpw();
    const double impulse = E ? kick_dt * qm : 0;
    std::vector<std::vector<ParticlesArray::Move>> moves(omp_get_max_threads());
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
                flow.cell_size = domain.cell_size();
                flow.qm = qm;
                flow.qw = qw;
                load_patch(B, storage_origin, flow.magnetic);
                if (E)
                    load_patch(*E, storage_origin, flow.electric);
                flow.current.zero();

                int first = 0;
                if (std::ssize(bucket) >= BATCH_THRESHOLD)
                    for (; first + BATCH_WIDTH <= std::ssize(bucket) && valid; first += BATCH_WIDTH)
                        valid = advance_batch<BATCH_WIDTH>(flow, domain, bucket, first, bucket_cell, impulse, flows);
                for (; first < std::ssize(bucket) && valid; ++first)
                    valid = advance_batch<1>(flow, domain, bucket, first, bucket_cell, impulse, flows);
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
    timer.flat.m = sizeof(Particle) * count;
    return valid;
}

double max_magnetic_divergence(const Domain& domain, const Field3d& B) {
    RECORD_TIMER;
    const Vector3I size = domain.size();
    const Vector3R h = domain.cell_size();
    double result = 0;

    // B_d(i) lies on the lower d-face of cell i; the last stored plane has no upper neighbor.
#pragma omp parallel for collapse(3) reduction(max : result)
    for (int i = 0; i < size.x() - 1; ++i)
        for (int j = 0; j < size.y() - 1; ++j)
            for (int k = 0; k < size.z() - 1; ++k) {
                const double divergence = (B(i + 1, j, k, 0) - B(i, j, k, 0)) / h.x() +
                                          (B(i, j + 1, k, 1) - B(i, j, k, 1)) / h.y() +
                                          (B(i, j, k + 1, 2) - B(i, j, k, 2)) / h.z();
                result = std::max(result, std::abs(divergence));
            }
    return result;
}
}   // namespace symplectic
