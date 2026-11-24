#include <algorithm>
#include <cmath>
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

__device__ Vector3R wrap(Vector3R coord, const ResidentGrid& grid) {
    for (int axis = 0; axis < 3; ++axis) {
        const double lo = grid.lower[axis], hi = grid.upper[axis];
        if (coord[axis] >= lo && coord[axis] < hi)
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
            int storage = stencil.base + component;
            double weight = 1.0;
            for (int axis = 0; axis < 3; ++axis) {
                const int local = (node >> (2 - axis)) & 1;
                const int shift = axis == component;
                storage += (local + shift * stencil.shifted_origin_offset[axis]) * grid.strides[axis];
                weight *= stencil.weights[shift][axis][local];
            }
            owners[component][node] = unknown[storage];
            weights[component][node] = weight;
            if (weight != 0.0)
                atomicAdd(current + owners[component][node], weight * j[component]);
        }
    }
    for (int a = 0; a < 3; ++a)
        for (int b_component = 0; b_component < 3; ++b_component)
            for (int row = 0; row < 8; ++row)
                for (int column = 0; column < 8; ++column) {
                    const double value =
                        factor * rotation[a][b_component] * weights[a][row] * weights[b_component][column];
                    if (value == 0.0)
                        continue;
                    const int p = csr_position(owners[a][row], owners[b_component][column], csr);
                    if (p >= 0)
                        atomicAdd(response + p, value);
                    else
                        atomicExch(error, 1);
                }
}

__device__ int period_index(int logical, int period) {
    const int value = logical % period;
    return (value < 0 ? value + period : value) + GHOST_CELLS;
}

__device__ void deposit_path(const Vector3R& start, const Vector3R& end, const ResidentGrid& grid,
                             const Vector3I& periods, const int* unknown, double macro_charge, double dt,
                             double* current, int* error) {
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
                double value = 0.0;
                for (int k = 0; k < 3; ++k) {
                    value -= scale * (wb[component][k] - wa[component][k]) * transverse;
                    node[component] = period_index(origin[component] + k, periods[component]);
                    if (value != 0.0)
                        atomicAdd(current + unknown[node.dot(grid.strides) + component], value);
                }
            }
    }
}

__global__ void move_particles(ResidentParticle* particles, int count, ResidentGrid grid, Vector3I periods, double dt,
                               double drift, double qm, double macro_charge, double kinetic_scale,
                               const double* electric, const double* magnetic, const int* unknown, double* current,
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
        if (current != nullptr)
            deposit_path(start, end, grid, periods, unknown, macro_charge, dt, current, error);
        particle.position = wrap(end, grid);
    }
}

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
    atomicAdd(energy, 0.5 * (1.0 - factor * factor) *
                          (electric_before * electric_before + magnetic_before * magnetic_before));
}

__global__ void restrict_field(int count, const int* owner, const double* storage, double* out) {
    const int i = thread_index();
    if (i < count)
        out[i] = storage[owner[i]];
}

__global__ void prolong_field(int count, const int* unknown, const double* compact, double* out) {
    const int i = thread_index();
    if (i < count)
        out[i] = compact[unknown[i]];
}

__global__ void right_hand_side(int count, const int* owner, const double* electric, const double* curl_magnetic,
                                const double* current, const double* extra, bool correction, double dt, double* rhs) {
    const int i = thread_index();
    if (i < count) {
        const int s = owner[i];
        rhs[i] = electric[s] + dt * (curl_magnetic[s] - current[i]) + (correction ? extra[s] : -extra[i]);
    }
}

__global__ void work(int count, const int* owner, const double* e, const double* en, const double* external,
                     const double* current, double* result) {
    const int i = thread_index();
    if (i < count) {
        const int s = owner[i];
        atomicAdd(result, (0.5 * (e[s] + en[s]) + external[s]) * current[i]);
    }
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
    DeviceSpecies(const ResidentSpeciesInput& input, int unknown_count)
        : count(checked_particle_count(input.particles.size())),
          charge_to_mass(input.charge / input.mass),
          macro_charge(input.charge * input.weight),
          kinetic_scale(0.5 * input.mass * input.weight),
          particles(count),
          current(unknown_count),
          reductions(3) {
        particles.upload(input.particles.data());
    }

    int count;
    double charge_to_mass;
    double macro_charge;
    double kinetic_scale;
    DeviceBuffer<ResidentParticle> particles;
    DeviceBuffer<double> current;
    DeviceBuffer<double> reductions;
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
          owner(unknown_count),
          unknown(field_count),
          csr_offsets(unknown_count + 1),
          csr_columns(nonzeros),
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
          rhs(unknown_count),
          guess(unknown_count),
          current_predicted(unknown_count),
          current_total(unknown_count),
          curl_e(static_matrix(input.curl_e)),
          curl_b(static_matrix(input.curl_b)),
          maxwell(static_matrix(input.maxwell_term)),
          corrector(std::make_unique<FieldSolver>(input.correction.rows, input.correction.offsets,
                                                  input.correction.columns, input.correction.values,
                                                  input.mixed_precision)),
          response_csr{unknown_count, nonzeros, csr_offsets.data(), csr_columns.data(), response.data()} {
        owner.upload(input.unknown_to_storage);
        unknown.upload(input.storage_to_unknown);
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
            species.push_back(std::make_unique<DeviceSpecies>(input_species, unknown_count));
    }

    void move(DeviceSpecies& sp, double drift, bool push, bool deposit) {
        if (sp.count == 0)
            return;
        move_particles<<<blocks(sp.count), threads>>>(
            sp.particles.data(), sp.count, grid, periods, dt, drift, sp.charge_to_mass, sp.macro_charge,
            sp.kinetic_scale, push && sp.charge_to_mass != 0.0 ? combined_e.data() : nullptr, combined_b.data(),
            unknown.data(), deposit && sp.macro_charge != 0.0 ? sp.current.data() : nullptr,
            push && deposit ? sp.reductions.data() : nullptr, error.data());
        check(cudaGetLastError(), "advance resident CUDA particles");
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
    DeviceBuffer<int> owner, unknown, csr_offsets, csr_columns;
    DeviceBuffer<double> fixed, response, predictor_values;
    DeviceBuffer<int> error;
    DeviceBuffer<double> e, en, b, bn, ep;
    DeviceBuffer<double> external_e, external_b, damping, damping_energy, combined_e, combined_b;
    DeviceBuffer<double> curl, dynamic_term, fixed_term, rhs, guess, current_predicted, current_total;
    std::unique_ptr<FieldSolver> curl_e, curl_b, maxwell, corrector;
    DeviceCsr response_csr;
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

void ResidentState::step(bool correction) {
    Storage& s = *state_;
    const unsigned storage_blocks = blocks(s.field_count), field_blocks = blocks(s.unknown_count);
    s.error.clear();
    s.response.clear();
    s.current_predicted.clear();
    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.b.data(), 1.0, s.external_b.data(), s.combined_b.data());
    for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
        DeviceSpecies& sp = *entry;
        if (correction) {
            sp.current.clear();
            sp.reductions.clear();
        }
        s.move(sp, sp.charge_to_mass == 0.0 || !correction ? s.dt : 0.5 * s.dt, false, correction);
        if (sp.macro_charge == 0.0 || sp.count == 0)
            continue;
        assemble<<<blocks(sp.count), threads>>>(sp.particles.data(), sp.count, s.grid, s.combined_b.data(),
                                                s.unknown.data(), 0.5 * sp.charge_to_mass * s.dt, 0.5 * s.dt,
                                                sp.macro_charge, s.response_csr, s.response.data(),
                                                s.current_predicted.data(), s.error.data());
        check(cudaGetLastError(), "assemble resident CUDA response");
    }

    // I-M and the response share one immutable CSR pattern. The numeric values
    // of both the predictor matrix and the right-hand side stay on the device.
    combine<<<blocks(s.nonzeros), threads>>>(s.nonzeros, 1.0, s.fixed.data(), 1.0, s.response.data(),
                                             s.predictor_values.data());
    restrict_field<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.external_e.data(), s.guess.data());
    s.response_operator->multiply_device(s.guess.data(), s.fixed_term.data());
    s.curl_b->multiply_device(s.b.data(), s.curl.data());
    right_hand_side<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.e.data(), s.curl.data(),
                                               s.current_predicted.data(), s.fixed_term.data(), false, 0.5 * s.dt,
                                               s.rhs.data());
    restrict_field<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.e.data(), s.guess.data());
    s.predictor->update_device_values();
    s.predictor->solve_device(s.rhs.data(), s.guess.data(), SLE_SOLVER_MAX_ITERATIONS, SLE_SOLVER_TOLERANCE);
    prolong_field<<<storage_blocks, threads>>>(s.field_count, s.unknown.data(), s.guess.data(), s.ep.data());
    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.ep.data(), 1.0, s.external_e.data(),
                                         s.combined_e.data());

    if (correction) {
        s.current_total.clear();
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
            DeviceSpecies& sp = *entry;
            if (sp.charge_to_mass == 0.0)
                continue;
            s.move(sp, 0.5 * s.dt, true, true);
            combine<<<field_blocks, threads>>>(s.unknown_count, 1.0, s.current_total.data(), 1.0, sp.current.data(),
                                               s.current_total.data());
        }
        s.maxwell->multiply_device(s.e.data(), s.dynamic_term.data());
        right_hand_side<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.e.data(), s.curl.data(),
                                                   s.current_total.data(), s.dynamic_term.data(), true, s.dt,
                                                   s.rhs.data());
        restrict_field<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.e.data(), s.guess.data());
        s.corrector->solve_device(s.rhs.data(), s.guess.data(), SLE_SOLVER_MAX_ITERATIONS, SLE_SOLVER_TOLERANCE);
        prolong_field<<<storage_blocks, threads>>>(s.field_count, s.unknown.data(), s.guess.data(), s.en.data());
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) {
            DeviceSpecies& sp = *entry;
            if (sp.macro_charge == 0.0 || sp.count == 0)
                continue;
            work<<<field_blocks, threads>>>(s.unknown_count, s.owner.data(), s.e.data(), s.en.data(),
                                            s.external_e.data(), sp.current.data(), sp.reductions.data() + 2);
            rescale<<<blocks(sp.count), threads>>>(sp.particles.data(), sp.count, s.dt, sp.reductions.data(),
                                                   s.error.data());
        }
    } else {
        for (const std::unique_ptr<DeviceSpecies>& entry : s.species) s.move(*entry, 0.0, true, false);
        combine<<<storage_blocks, threads>>>(s.field_count, 2.0, s.ep.data(), -1.0, s.e.data(), s.en.data());
    }

    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.e.data(), 1.0, s.en.data(), s.combined_e.data());
    s.curl_e->multiply_device(s.combined_e.data(), s.curl.data());
    combine<<<storage_blocks, threads>>>(s.field_count, 1.0, s.b.data(), -0.5 * s.dt, s.curl.data(), s.bn.data());
    check(cudaGetLastError(), "advance resident CUDA fields");
    s.validate_step();
    check(cudaMemcpy(s.e.data(), s.en.data(), std::size_t(s.field_count) * sizeof(double), cudaMemcpyDeviceToDevice),
          "advance resident electric field level");
    check(cudaMemcpy(s.b.data(), s.bn.data(), std::size_t(s.field_count) * sizeof(double), cudaMemcpyDeviceToDevice),
          "advance resident magnetic field level");
}

void ResidentState::download_fields(double* electric, double* magnetic, double* predictor, double* predicted_current,
                                    double* response) {
    Storage& s = *state_;
    s.e.download(electric);
    s.b.download(magnetic);
    s.ep.download(predictor);
    prolong_field<<<blocks(s.field_count), threads>>>(s.field_count, s.unknown.data(), s.current_predicted.data(),
                                                      s.combined_e.data());
    check(cudaGetLastError(), "snapshot resident CUDA predictor current");
    s.combined_e.download(predicted_current);
    if (response != nullptr)
        s.response.download(response);
}

void ResidentState::download_species(int species, ResidentParticle* particles, double* current) {
    Storage& s = *state_;
    const DeviceSpecies& sp = *s.species.at(species);
    sp.particles.download(particles, sp.count);
    if (current != nullptr) {
        prolong_field<<<blocks(s.field_count), threads>>>(s.field_count, s.unknown.data(), sp.current.data(),
                                                          s.combined_e.data());
        check(cudaGetLastError(), "snapshot resident CUDA deposited current");
        s.combined_e.download(current);
    }
}
}   // namespace ecsim_cuda
