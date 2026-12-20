// CUDA response assembly against the CPU assembly on the production pattern.
//
// The pattern and layout come from EcsimFieldSystem, so this exercises the
// periodic unknown mapping as well. The CPU side runs through
// accumulate_species (BEREN_ECSIM_CUDA must be 0 for this test), the device side
// goes through accumulate_cuda directly; the second ctest entry sets
// BEREN_CUDA_RESPONSE_WMMA=1 to cover the tensor-core kernel.

#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "config/boundary_config.h"
#include "fields/maxwell_operators.h"
#include "nlohmann/json.hpp"
#include "simulation/boundary_conditions.h"
#include "simulation/ecsim/algorithms_ecsim.h"
#include "simulation/ecsim/cuda/cuda_response.h"
#include "simulation/ecsim/field_system.h"
#include "simulation/ecsim/response/response.h"
#include "tests/unit/test_support.h"

namespace {
constexpr double dt = 0.3;

bool environment_flag(const char* name) {
    const char* value = std::getenv(name);
    if (value == nullptr) {
        return false;
    }
    const std::string text(value);
    return text != "0" && text != "false";
}

bool wmma_supported() {
    int device = 0;
    cudaDeviceProp properties{};
    check::require(cudaGetDevice(&device) == cudaSuccess, "select device for CUDA response test");
    check::require(cudaGetDeviceProperties(&properties, device) == cudaSuccess, "query CUDA response test device");
    return properties.major >= 8;
}

void build_system(EcsimFieldSystem& system, Field3d& magnetic, const Domain& domain,
                  BoundaryConditionHandler& handler) {
    handler = boundary_conditions_from_config(
        nlohmann::json::parse(R"({"Boundary_conditions":[{"periodic":{"face":"XMIN"}}]})"), domain);
    const MaxwellStencils stencils = assemble_maxwell_stencils(domain, handler);
    system.init(stencils, domain, dt, handler);
    Array3D<int8_t> all_cells(domain.size());
    for (int cell = 0; cell < all_cells.capacity(); ++cell) {
        all_cells(cell) = 1;
    }
    check::require(system.cover_cells(all_cells), "the full cover must rebuild L");
    magnetic.resize(domain.size(), 3);
    const Vector3R field(-0.2, 0.3, 0.1);
    for (int i = 0; i < magnetic.capacity(); ++i) {
        magnetic[i] = field[i % 3] + 0.03 * std::cos(0.23 * i) + 0.002 * std::sin(0.11 * i);
    }
}

void add_particles(ParticlesArray& species, const Domain& domain) {
    const Vector3R size = domain.cell_size();
    // One cell holding every combination of the half-cell shift: the device
    // sorts these particles into several support groups, so both the group scan
    // and the four-wide tensor-core reduction see real work.
    const Vector3I shared(2, 3, 1);
    const double fractions[4] = {0.10, 0.40, 0.70, 0.95};
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            for (int c = 0; c < 4; ++c) {
                species.add_particle(
                    Particle(Vector3R((shared.x() + fractions[a]) * size.x(), (shared.y() + fractions[b]) * size.y(),
                                      (shared.z() + fractions[c]) * size.z()),
                             Vector3R(0.03 - 0.001 * a, -0.02 + 0.001 * b, 0.04 - 0.002 * c)));
            }
        }
    }
    // A sparse cell and a particle whose coupling box reaches the periodic image.
    species.add_particle(
        Particle(Vector3R(3.4 * size.x(), 2.6 * size.y(), 1.4 * size.z()), Vector3R(-0.01, 0.05, -0.03)));
    species.add_particle(
        Particle(Vector3R(5.15 * size.x(), 2.6 * size.y(), 1.4 * size.z()), Vector3R(0.02, 0.01, -0.02)));
    // More particles than the scalar kernel's 32-particle tile.
    const Vector3I dense(1, 1, 2);
    for (int n = 0; n < 40; ++n) {
        const double fraction = 0.02 + 0.96 * (n + 0.5) / 40.0;
        species.add_particle(Particle(
            Vector3R((dense.x() + fraction) * size.x(), (dense.y() + 0.5) * size.y(), (dense.z() + 0.5) * size.z()),
            Vector3R(0.01 * std::sin(n), 0.01 * std::cos(n), 0.004 * (n % 3 - 1))));
    }
}

double response_magnitude(const Operator& matrix) {
    double magnitude = 0.0;
    for (int row = 0; row < matrix.rows(); ++row) {
        for (Operator::InnerIterator it(matrix, row); it; ++it) {
            magnitude += std::abs(it.value());
        }
    }
    return magnitude;
}

void compare_response(const Operator& reference, const Operator& device, double tolerance, const std::string& what) {
    check::require(reference.rows() == device.rows() && reference.cols() == device.cols(), what + ": shape");
    check::require(reference.nonZeros() == device.nonZeros(), what + ": nonzero count");
    double largest = 0.0;
    for (int row = 0; row < reference.rows(); ++row) {
        Operator::InnerIterator expected(reference, row);
        Operator::InnerIterator actual(device, row);
        for (; expected; ++expected, ++actual) {
            check::require(bool(actual), what + ": missing entry");
            check::require(actual.col() == expected.col(), what + ": column order");
            largest = std::max(largest, std::abs(actual.value() - expected.value()));
        }
        check::require(!actual, what + ": extra entry");
    }
    check::near(largest, 0.0, tolerance, what + ": entry values");
}

void device_assembly_matches_cpu() {
    Domain domain;
    domain.init(Vector3I(6, 5, 4), Vector3R(0.7, 1.1, 0.9));
    BoundaryConditionHandler handler;
    EcsimFieldSystem system;
    Field3d magnetic;
    build_system(system, magnetic, domain, handler);
    const nlohmann::json config = check::species("beam", -1.0, 2.0, 1.0, 4);
    Species all_species;
    ParticlesArray& species =
        *all_species.emplace("beam", std::make_unique<ParticlesArray>(config, domain)).first->second;
    add_particles(species, domain);

    Operator reference = system.L;
    Field3d expected_current(domain.size(), 3);
    expected_current.setZero();
    ecsim_response::accumulate_species<ShapeType::Linear>(all_species, magnetic, domain, dt, system.unknown_index,
                                                          system.response_layout, reference, &expected_current);
    check::require(response_magnitude(reference) > 0.0, "reference response must be non-zero");
    check::require(expected_current.data().norm() > 0.0, "reference predictor current must be non-zero");

    Operator device_matrix = system.L;
    Field3d device_current(domain.size(), 3);
    device_current.setZero();
    std::shared_ptr<ecsim_response::cuda::ResponseAssembly> workspace;
    ecsim_response::accumulate_cuda({&species}, magnetic, domain, dt, system.unknown_index, device_matrix,
                                    &device_current, &workspace);
    compare_response(reference, device_matrix, 1e-14, "single species");
    check::near((device_current.data() - expected_current.data()).norm(), 0.0, 1e-14, "fused predictor current");

    // A reused workspace must clear the previous step instead of accumulating it.
    Operator repeated = system.L;
    Field3d repeated_current(domain.size(), 3);
    repeated_current.setZero();
    ecsim_response::accumulate_cuda({&species}, magnetic, domain, dt, system.unknown_index, repeated, &repeated_current,
                                    &workspace);
    compare_response(reference, repeated, 1e-14, "reused workspace");
    check::near((repeated_current.data() - expected_current.data()).norm(), 0.0, 1e-14,
                "reused workspace predictor current");

    // Without a current request the assembly must still produce the response.
    Operator response_only = system.L;
    std::shared_ptr<ecsim_response::cuda::ResponseAssembly> response_workspace;
    ecsim_response::accumulate_cuda({&species}, magnetic, domain, dt, system.unknown_index, response_only, nullptr,
                                    &response_workspace);
    compare_response(reference, response_only, 1e-14, "without current");
    response_only = system.L;
    repeated_current.data().setOnes();
    ecsim_response::accumulate_cuda({&species}, magnetic, domain, dt, system.unknown_index, response_only,
                                    &repeated_current, &response_workspace);
    compare_response(reference, response_only, 1e-14, "enable current in an existing workspace");
    check::near((repeated_current.data() - expected_current.data()).norm(), 0.0, 1e-14, "new current output");
}

void device_assembly_accumulates_species() {
    Domain domain;
    domain.init(Vector3I(6, 5, 4), Vector3R(0.7, 1.1, 0.9));
    BoundaryConditionHandler handler;
    EcsimFieldSystem system;
    Field3d magnetic;
    build_system(system, magnetic, domain, handler);
    Species all_species;
    ParticlesArray& first = *all_species
                                 .emplace("electrons", std::make_unique<ParticlesArray>(
                                                           check::species("electrons", -1.0, 1.0, 1.0, 4), domain))
                                 .first->second;
    ParticlesArray& second =
        *all_species.emplace("ions", std::make_unique<ParticlesArray>(check::species("ions", 2.0, 8.0, 0.5, 2), domain))
             .first->second;
    add_particles(first, domain);
    second.add_particle(Particle(Vector3R(2.0, 2.0, 1.8), Vector3R(-0.02, 0.03, 0.01)));

    Operator reference = system.L;
    ecsim_response::accumulate_species<ShapeType::Linear>(all_species, magnetic, domain, dt, system.unknown_index,
                                                          system.response_layout, reference);

    Operator device_matrix = system.L;
    Field3d device_current(domain.size(), 3);
    device_current.setZero();
    std::shared_ptr<ecsim_response::cuda::ResponseAssembly> workspace;
    ecsim_response::accumulate_cuda({&first, &second}, magnetic, domain, dt, system.unknown_index, device_matrix,
                                    &device_current, &workspace);
    compare_response(reference, device_matrix, 1e-14, "two species");
}
}   // namespace

int main() {
    // The CPU reference must not follow the CUDA switch, whatever the caller's
    // environment says; only the kernel variant is left to BEREN_CUDA_RESPONSE_WMMA.
    setenv("BEREN_ECSIM_CUDA", "0", 1);
    setenv("BEREN_CUDA_RESPONSE", "0", 1);
    return check::run([] {
        if (environment_flag("BEREN_CUDA_RESPONSE_WMMA") && !wmma_supported()) {
            std::cout << "[ SKIP ] FP64 tensor-core response requires compute capability 8.0 or newer\n";
            return;
        }
        check::scenario("CUDA response matches the CPU assembly on the production pattern",
                        device_assembly_matches_cpu);
        check::scenario("CUDA response accumulates several species into one matrix",
                        device_assembly_accumulates_species);
    });
}
