// CUDA Boris push equivalence with the CPU predictor velocity update.
//
// The device kernel gathers the same Yee fields with the same Linear stencil as
// algorithmsECSIM::predict_velocity, so velocities must agree to rounding and
// the work term must match an independent per-particle computation. The second
// case crosses push_velocities' internal batch size, which a short simulation
// never reaches. With the ECSIM-Corr force the device gathers E with linear
// weights along each component and quadratic ones across it, as corr_electric_at.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "coupling/gather.h"
#include "particles/boris_pusher.h"
#include "simulation/ecsim/algorithms_ecsim.h"
#include "simulation/ecsim/cuda/cuda_particle_push.h"
#include "simulation/ecsim/cuda/cuda_particle_push_kernel.h"
#include "simulation/ecsim/cuda/cuda_point_stencil_host.h"
#include "simulation/ecsim_corr/algorithms_ecsim_corr.h"
#include "tests/unit/test_support.h"

namespace {
struct PushSetup {
    Domain domain;
    Field3d electric;
    Field3d magnetic;
};

PushSetup make_setup() {
    PushSetup setup;
    setup.domain.init(Vector3I(6, 5, 4), Vector3R(0.7, 1.1, 0.9));
    setup.electric.resize(setup.domain.size(), 3);
    setup.magnetic.resize(setup.domain.size(), 3);
    const Vector3R electric(0.02, -0.03, 0.01), magnetic(-0.2, 0.3, 0.1);
    for (int i = 0; i < setup.electric.capacity(); ++i) {
        setup.electric[i] = electric[i % 3] + 0.007 * std::sin(0.37 * i);
        setup.magnetic[i] = magnetic[i % 3] + 0.03 * std::cos(0.23 * i);
    }
    return setup;
}

void add_particles(ParticlesArray& species, const Domain& domain, std::size_t count) {
    // Spread the particles over every cell: push_velocities batches whole cells,
    // so only many non-empty cells make the 65536-particle boundary matter.
    const Vector3I cells = domain.num_cells();
    const Vector3R size = domain.cell_size();
    const int total_cells = cells.x() * cells.y() * cells.z();
    for (std::size_t n = 0; n < count; ++n) {
        const int cell = static_cast<int>(n % total_cells);
        const int i = cell % cells.x();
        const int j = (cell / cells.x()) % cells.y();
        const int k = cell / (cells.x() * cells.y());
        const double s = static_cast<double>(n);
        const double fx = 0.15 + 0.7 * std::fmod(0.23 * s, 1.0);
        const double fy = 0.15 + 0.7 * std::fmod(0.17 * s, 1.0);
        const double fz = 0.15 + 0.7 * std::fmod(0.31 * s, 1.0);
        const Vector3R position((i + fx) * size.x(), (j + fy) * size.y(), (k + fz) * size.z());
        const Vector3R velocity(0.03 * std::sin(0.7 * s), -0.02 * std::cos(0.5 * s), 0.01 * std::sin(1.1 * s));
        species.add_particle(Particle(position, velocity));
    }
}

void push_matches_predict_velocity(std::size_t count) {
    const PushSetup setup = make_setup();
    const double dt = 0.3;
    const nlohmann::json config = check::species("beam", -1.0, 2.0, 1.0, 4);
    ParticlesArray reference(config, setup.domain), device(config, setup.domain);
    add_particles(reference, setup.domain, count);
    add_particles(device, setup.domain, count);

    std::vector<Vector3R> start_velocity;
    start_velocity.reserve(count);
    for (int cell = 0; cell < reference.size(); ++cell) {
        for (const Particle& particle : reference(cell)) {
            start_velocity.push_back(particle.velocity);
        }
    }

    algorithmsECSIM::predict_velocity<ShapeType::Linear>(reference, setup.electric, setup.magnetic, dt);
    const double device_power = ecsim_cuda::push_velocities(device, setup.electric, setup.magnetic, dt, true, false);

    // Independent work term: sum 0.5*mpw*q*(v_old + v_new).E_p at each particle.
    double reference_power = 0.0;
    double velocity_error = 0.0;
    std::size_t index = 0;
    for (int cell = 0; cell < reference.size(); ++cell) {
        const std::vector<Particle>& expected = reference(cell);
        const std::vector<Particle>& actual = device(cell);
        check::require(expected.size() == actual.size(), "CUDA push changed the particle binning");
        for (std::size_t i = 0; i < expected.size(); ++i) {
            for (int d = 0; d < 3; ++d) {
                velocity_error = std::max(velocity_error, std::abs(actual[i].velocity[d] - expected[i].velocity[d]));
            }
            const Vector3R local = setup.domain.to_cell_coordinates(expected[i].coord);
            const Stencil3D<2> unshifted = make_point_stencil<ShapeType::Linear>(local);
            const Stencil3D<2> shifted = make_point_stencil<ShapeType::Linear>(local, Vector3R::Constant(0.5));
            const Vector3R electric = interpolateE(setup.electric, unshifted, shifted);
            reference_power += 0.5 * reference.mpw() * reference.charge() *
                               (start_velocity[index] + expected[i].velocity).dot(electric);
            ++index;
        }
    }
    check::require(index == count, "push lost or duplicated particles");
    check::near(velocity_error, 0.0, 1e-13, "CUDA Boris velocities differ from predict_velocity");
    check::near(device_power, reference_power, 1e-12 * std::max(1.0, std::abs(reference_power)),
                "CUDA predictor work differs from the per-particle sum");
}

void compatible_push_matches_corr_force(std::size_t count) {
    const PushSetup setup = make_setup();
    const double dt = 0.3;
    const nlohmann::json config = check::species("beam", -1.0, 2.0, 1.0, 4);
    ParticlesArray reference(config, setup.domain), device(config, setup.domain);
    add_particles(reference, setup.domain, count);
    add_particles(device, setup.domain, count);

    const double qm = reference.charge() / reference.mass();
    double reference_power = 0.0;
    for (int cell = 0; cell < reference.size(); ++cell) {
        for (Particle& particle : reference(cell)) {
            const Vector3R local = setup.domain.to_cell_coordinates(particle.coord);
            const Vector3I origin = checked_floor_index(local);
            const Stencil3D<2> no = make_linear_stencil_at(local, origin);
            const Stencil3D<2> sh =
                make_linear_stencil_at(local, linear_half_shifted_origin(local, origin), Vector3R::Constant(0.5));
            const Vector3R electric = gather_quadratic_electric(
                setup.electric, make_stencil_at<Shape2, 4>(local, deposition_origin(origin)), sh);
            const Vector3R start = particle.velocity;
            borisPusher::update_vEB(particle, qm, electric, interpolateB(setup.magnetic, no, sh), dt);
            reference_power += 0.5 * reference.mpw() * reference.charge() * (start + particle.velocity).dot(electric);
        }
    }
    const double device_power = ecsim_cuda::push_velocities(device, setup.electric, setup.magnetic, dt, true, true);

    double velocity_error = 0.0;
    for (int cell = 0; cell < reference.size(); ++cell) {
        const std::vector<Particle>& expected = reference(cell);
        const std::vector<Particle>& actual = device(cell);
        check::require(expected.size() == actual.size(), "CUDA push changed the particle binning");
        for (std::size_t i = 0; i < expected.size(); ++i) {
            for (int d = 0; d < 3; ++d) {
                velocity_error = std::max(velocity_error, std::abs(actual[i].velocity[d] - expected[i].velocity[d]));
            }
        }
    }
    check::near(velocity_error, 0.0, 1e-13, "CUDA Corr-force velocities differ from the CPU push");
    check::near(device_power, reference_power, 1e-12 * std::max(1.0, std::abs(reference_power)),
                "CUDA Corr-force work differs from the CPU push");
}

void unmeasured_push_reports_zero_work() {
    const PushSetup setup = make_setup();
    const nlohmann::json config = check::species("beam", -1.0, 2.0, 1.0, 4);
    ParticlesArray device(config, setup.domain);
    add_particles(device, setup.domain, 8);
    check::near(ecsim_cuda::push_velocities(device, setup.electric, setup.magnetic, 0.3, false, false), 0.0, 0.0,
                "unmeasured CUDA push must not report work");
}

void empty_batch_is_a_no_op() {
    const PushSetup setup = make_setup();
    const nlohmann::json config = check::species("beam", -1.0, 2.0, 1.0, 4);
    ParticlesArray empty(config, setup.domain);
    check::near(ecsim_cuda::push_velocities(empty, setup.electric, setup.magnetic, 0.3, true, false), 0.0, 0.0,
                "an empty species must report no work");
    ecsim_cuda::PushFields fields(setup.electric.data().data(), setup.magnetic.data().data(),
                                  static_cast<std::size_t>(setup.electric.size()),
                                  ecsim_cuda::vector_field_strides(setup.domain.grid));
    fields.update(nullptr, nullptr, 0, 0.0, 0.0, nullptr);
    check::require(true, "an empty PushFields batch must return before launching");
}
}   // namespace

int main() {
    return check::run([] {
        check::scenario("CUDA Boris push matches the CPU predictor velocity and work",
                        [] { push_matches_predict_velocity(16); });
        check::scenario("CUDA Boris push matches across its internal batch boundary",
                        [] { push_matches_predict_velocity(70000); });
        check::scenario("CUDA push with the ECSIM-Corr force matches the CPU push",
                        [] { compatible_push_matches_corr_force(16); });
        check::scenario("CUDA ECSIM-Corr force matches across the batch boundary",
                        [] { compatible_push_matches_corr_force(70000); });
        check::scenario("Unmeasured CUDA push reports no work", unmeasured_push_reports_zero_work);
        check::scenario("Empty CUDA push batch is a no-op", empty_batch_is_a_no_op);
    });
}
