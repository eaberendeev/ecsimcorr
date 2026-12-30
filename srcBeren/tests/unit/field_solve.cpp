#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include "runtime/env_options.h"
#include "simulation/ecsim/simulation_ecsim.h"
#include "simulation/ecsim_corr/simulation_ecsim_corr.h"
#include "test_support.h"

namespace {

nlohmann::json settings() {
    return {{"Scheme", "ecsim"},
            {"Dt", 0.2},
            {"NumCellsX", 3},
            {"NumCellsY", 3},
            {"NumCellsZ", 3},
            {"Dx", 1},
            {"Dy", 1},
            {"Dz", 1},
            {"StartFromTime", 0},
            {"StartTimeStep", 0},
            {"LastTimestep", 1},
            {"n0", 1e10},
            {"k_particles_reservation", 0},
            {"Collisions", nlohmann::json::array()},
            {"diagnostics", {{"outputs", nlohmann::json::array()}}},
            {"Boundary_conditions",
             nlohmann::json::parse(
                 R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])")}};
}

nlohmann::json settings_corr() {
    auto config = settings();
    config["Scheme"] = "ecsim_corr";
    return config;
}

void fill_constant(Field3d& field, const Vector3R& value) {
    const auto sizes = field.sizes();
    for (int i = 0; i < sizes[0]; ++i) {
        for (int j = 0; j < sizes[1]; ++j) {
            for (int k = 0; k < sizes[2]; ++k) {
                for (int d = 0; d < 3; ++d) {
                    field(i, j, k, d) = value[d];
                }
            }
        }
    }
}

void test_constant_fields_with_zero_lmat2() {
    char program[] = "field_solve";
    char* argv[] = {program};
    SimulationEcsim simulation(settings(), {{"particles", nlohmann::json::array()}}, 1, argv);
    simulation.init();

    const Vector3R e_value(0.7, -0.2, 0.4);
    const Vector3R b_value(0.3, -0.1, 0.5);
    const Vector3R j_value(0.4, 0.1, -0.3);
    fill_constant(simulation.fieldE, e_value);
    fill_constant(simulation.fieldB, b_value);
    fill_constant(simulation.fieldJp, j_value);
    simulation.fieldEp.setZero();

    // No particles were added, so the correction matrix has no entries.
    check::near(simulation.field_system.L.norm(), 0.0, 0.0, "empty plasma must leave Lmat2 zero");

    // A constant B has zero discrete curl; build that term explicitly instead
    // of assuming it vanishes so the production RHS is exercised.
    Field3d curl_b(simulation.domain.size(), 3);
    curl_b = simulation.maxwell.curlB * simulation.fieldB;
    check::near(curl_b.norm(), 0.0, 1e-14, "constant B must have zero discrete curl");

    simulation.predict_electric_field(simulation.fieldEp, simulation.fieldE, simulation.fieldE_external,
                                      simulation.fieldB, simulation.fieldJp);

    const auto sizes = simulation.fieldEp.sizes();
    for (int i = 0; i < sizes[0]; ++i) {
        for (int j = 0; j < sizes[1]; ++j) {
            for (int k = 0; k < sizes[2]; ++k) {
                for (int d = 0; d < 3; ++d) {
                    const double expected =
                        e_value[d] - 0.5 * simulation.dt_ * j_value[d] + 0.5 * simulation.dt_ * curl_b(i, j, k, d);
                    check::near(simulation.fieldEp(i, j, k, d), expected, 1e-11,
                                "zero-Lmat2 predictor must give Ep = E + 0.5*dt*(curlB - J)");
                }
            }
        }
    }

    const Field3d rhs = simulation.fieldE - 0.5 * simulation.dt_ * simulation.fieldJp + 0.5 * simulation.dt_ * curl_b;
    const EcsimFieldSystem& system = simulation.field_system;
    const double residual =
        (system.IM * system.restrict(simulation.fieldEp) - system.restrict(rhs)).norm() / system.restrict(rhs).norm();
    check::near(residual, 0.0, 1e-11, "zero-Lmat2 solve must satisfy IMmat*Ep = E + 0.5*dt*(curlB - J)");
}

void test_synthetic_diagonal_lmat2() {
    char program[] = "field_solve";
    char* argv[] = {program};
    SimulationEcsim simulation(settings(), {{"particles", nlohmann::json::array()}}, 1, argv);
    simulation.init();

    const Vector3R e_value(0.7, -0.2, 0.4);
    const Vector3R b_value(0.3, -0.1, 0.5);
    const Vector3R j_value(0.4, 0.1, -0.3);
    fill_constant(simulation.fieldE, e_value);
    fill_constant(simulation.fieldB, b_value);
    fill_constant(simulation.fieldJp, j_value);
    simulation.fieldEp.setZero();

    // Synthetic algebraic check of the A = IMmat + Lmat2 composition: a constant
    // Ep makes IMmat*Ep = Ep (curlE annihilates constants) and Lmat2*Ep =
    // alpha*Ep. This deliberately does not test the assembled physical L, which
    // is covered by lmat2_assembly.
    // L keeps its fixed pattern: write alpha on the diagonal.
    const double alpha = 0.25;
    simulation.field_system.zero_response();
    for (int row = 0; row < simulation.field_system.L.rows(); ++row) {
        simulation.field_system.L.coeffRef(row, row) = alpha;
    }

    Field3d curl_b(simulation.domain.size(), 3);
    curl_b = simulation.maxwell.curlB * simulation.fieldB;
    check::near(curl_b.norm(), 0.0, 1e-14, "constant B must have zero discrete curl");

    simulation.predict_electric_field(simulation.fieldEp, simulation.fieldE, simulation.fieldE_external,
                                      simulation.fieldB, simulation.fieldJp);

    const auto sizes = simulation.fieldEp.sizes();
    for (int i = 0; i < sizes[0]; ++i) {
        for (int j = 0; j < sizes[1]; ++j) {
            for (int k = 0; k < sizes[2]; ++k) {
                for (int d = 0; d < 3; ++d) {
                    const double expected =
                        (e_value[d] - 0.5 * simulation.dt_ * j_value[d] + 0.5 * simulation.dt_ * curl_b(i, j, k, d)) /
                        (1.0 + alpha);
                    check::near(simulation.fieldEp(i, j, k, d), expected, 1e-11,
                                "diagonal Lmat2 must scale the predictor by 1/(1+alpha)");
                }
            }
        }
    }

    const EcsimFieldSystem& system = simulation.field_system;
    const Field3d rhs =
        system.restrict(simulation.fieldE - 0.5 * simulation.dt_ * simulation.fieldJp + 0.5 * simulation.dt_ * curl_b);
    const Operator A = system.IM + system.L;
    const double residual = (A * system.restrict(simulation.fieldEp) - rhs).norm() / rhs.norm();
    check::near(residual, 0.0, 1e-11, "diagonal-Lmat2 solve must satisfy (IMmat+Lmat2)*Ep = rhs");
}

void test_external_field_path() {
    char program[] = "field_solve";
    char* argv[] = {program};
    SimulationEcsim simulation(settings(), {{"particles", nlohmann::json::array()}}, 1, argv);
    simulation.init();

    const Vector3R e_value(0.7, -0.2, 0.4);
    const Vector3R b_value(0.3, -0.1, 0.5);
    const Vector3R j_value(0.4, 0.1, -0.3);
    const Vector3R e_external_value(0.2, -0.1, 0.05);
    fill_constant(simulation.fieldE, e_value);
    fill_constant(simulation.fieldB, b_value);
    fill_constant(simulation.fieldJp, j_value);
    fill_constant(simulation.fieldE_external, e_external_value);
    simulation.fieldEp.setZero();

    // L keeps its fixed pattern: write alpha on the diagonal.
    const double alpha = 0.25;
    simulation.field_system.zero_response();
    for (int row = 0; row < simulation.field_system.L.rows(); ++row) {
        simulation.field_system.L.coeffRef(row, row) = alpha;
    }

    Field3d curl_b(simulation.domain.size(), 3);
    curl_b = simulation.maxwell.curlB * simulation.fieldB;
    check::near(curl_b.norm(), 0.0, 1e-14, "constant B must have zero discrete curl");

    // This is the external-field predictor used by make_step: Lmat2 carries
    // the correction and E_external enters the RHS through -Lmat2*E_external.
    simulation.predict_electric_field(simulation.fieldEp, simulation.fieldE, simulation.fieldE_external,
                                      simulation.fieldB, simulation.fieldJp);

    const auto sizes = simulation.fieldEp.sizes();
    for (int i = 0; i < sizes[0]; ++i) {
        for (int j = 0; j < sizes[1]; ++j) {
            for (int k = 0; k < sizes[2]; ++k) {
                for (int d = 0; d < 3; ++d) {
                    const double expected = (e_value[d] + 0.5 * simulation.dt_ * (curl_b(i, j, k, d) - j_value[d]) -
                                             alpha * e_external_value[d]) /
                                            (1.0 + alpha);
                    check::near(simulation.fieldEp(i, j, k, d), expected, 1e-11,
                                "external-field predictor must subtract Lmat2*E_external");
                }
            }
        }
    }

    const EcsimFieldSystem& system = simulation.field_system;
    const Field3d rhs = system.restrict(simulation.fieldE + 0.5 * simulation.dt_ * (curl_b - simulation.fieldJp)) -
                        system.L * system.restrict(simulation.fieldE_external);
    const Operator A = system.IM + system.L;
    const double residual = (A * system.restrict(simulation.fieldEp) - rhs).norm() / rhs.norm();
    check::near(residual, 0.0, 1e-11, "external-field predictor must satisfy A*Ep = rhs");
}

void test_ecsim_corr_correct_e_constant_fields() {
    char program[] = "field_solve";
    char* argv[] = {program};
    SimulationEcsimCorr simulation(settings_corr(), {{"particles", nlohmann::json::array()}}, 1, argv);
    simulation.init();

    const Vector3R e_value(0.7, -0.2, 0.4);
    const Vector3R b_value(0.3, -0.1, 0.5);
    const Vector3R j_value(0.4, 0.1, -0.3);
    fill_constant(simulation.fieldE, e_value);
    fill_constant(simulation.fieldB, b_value);
    fill_constant(simulation.fieldJe, j_value);
    simulation.fieldEn.setZero();

    // The Corr solve_electric_field_from_deposited_current RHS is E + dt*(curlB*B - J) + Mmat*E. For constant
    // fields curlB*B=0 and Mmat*E=0, so the correction reduces to E - dt*J.
    const Field3d curl_b = simulation.maxwell.curlB * simulation.fieldB;
    check::near(curl_b.norm(), 0.0, 1e-14, "constant B must have zero discrete curl");
    const Field3d m_times_e = simulation.field_system.M * simulation.fieldE;
    check::near(m_times_e.norm(), 0.0, 1e-14, "constant E must be annihilated by Mmat");

    simulation.solve_electric_field_from_deposited_current(simulation.fieldEn, simulation.fieldE, simulation.fieldB,
                                                           simulation.fieldJe, simulation.dt_);

    const auto sizes = simulation.fieldEn.sizes();
    for (int i = 0; i < sizes[0]; ++i) {
        for (int j = 0; j < sizes[1]; ++j) {
            for (int k = 0; k < sizes[2]; ++k) {
                for (int d = 0; d < 3; ++d) {
                    const double expected = e_value[d] - simulation.dt_ * j_value[d];
                    check::near(
                        simulation.fieldEn(i, j, k, d), expected, 1e-11,
                        "Corr solve_electric_field_from_deposited_current must give En = E - dt*J for constant fields");
                }
            }
        }
    }

    const Field3d rhs = simulation.fieldE - simulation.dt_ * simulation.fieldJe;
    const EcsimFieldSystem& system = simulation.field_system;
    const double residual =
        (system.IM * system.restrict(simulation.fieldEn) - system.restrict(rhs)).norm() / system.restrict(rhs).norm();
    check::near(residual, 0.0, 1e-11,
                "Corr solve_electric_field_from_deposited_current must satisfy IMmat*En = E - dt*J");
}

Field3dFp32 deterministic_float_field(int n, int trial) {
    Field3dFp32 field(n);
    for (int i = 0; i < n; ++i) {
        field[i] = ((i * 17 + trial * 7) % 101 - 50) * 0.03125f;
    }
    return field;
}

Field3d deterministic_double_field(int n, int trial) {
    Field3d field(n);
    for (int i = 0; i < n; ++i) {
        field[i] = ((i * 17 + trial * 7) % 101 - 50) * 0.03125;
    }
    return field;
}

void fill_response_values(EcsimFieldSystem& system, int pass) {
    for (int p = 0; p < system.L.nonZeros(); ++p) {
        if (pass == 1) {
            system.L.valuePtr()[p] = 0.0;
        } else if (pass == 0) {
            system.L.valuePtr()[p] = ((p % 11) + 1) * 1.e-5 * ((p % 2) == 0 ? 1.0 : -1.0);
        } else {
            system.L.valuePtr()[p] = p % 7 == 0 ? 0.0 : ((p % 13) - 6) * 1.e-5;
        }
    }
}

void cover_all_cells(EcsimFieldSystem& system, const Domain& domain) {
    Array3D<int8_t> occupied(domain.size());
    for (int i = 0; i < occupied.capacity(); ++i) {
        occupied(i) = 1;
    }
    system.cover_cells(occupied);
}

nlohmann::json periodic_config(int nx, int ny, int nz) {
    nlohmann::json config = settings();
    config["NumCellsX"] = nx;
    config["NumCellsY"] = ny;
    config["NumCellsZ"] = nz;
    config["Boundary_conditions"] = nlohmann::json::parse(
        R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])");
    return config;
}

void check_float_product(PredictorSolver& solver, const Operator& matrix, int n, const std::string& message) {
    for (int trial = 0; trial < 3; ++trial) {
        Field3dFp32 input = deterministic_float_field(n, trial);
        if (trial == 2) {
            // An impulse at the first owner also reaches the opposite periodic seam.
            input.setZero();
            input[0] = 1.0f;
        }
        Field3dFp32 result(n);
        solver.multiply(input, result);
        for (int i = 0; i < n; ++i) {
            double expected = 0.0;
            double magnitude = 0.0;
            for (Operator::InnerIterator entry(matrix, i); entry; ++entry) {
                const double term = double(float(entry.value())) * double(input[entry.col()]);
                expected += term;
                magnitude += std::abs(term);
            }
            // Products of two floats are exact in double. Allow two orders
            // of double summation and one final rounding to float.
            const int terms = matrix.outerIndexPtr()[i + 1] - matrix.outerIndexPtr()[i];
            const double tolerance = 2 * terms * std::numeric_limits<double>::epsilon() * magnitude +
                                     std::numeric_limits<float>::epsilon() * std::abs(expected);
            check::near(result[i], expected, tolerance, message);
        }
    }
}

void check_solve_residual(PredictorSolver& solver, const Operator& matrix, int n, const std::string& message) {
    for (int trial = 0; trial < 2; ++trial) {
        const Field3d rhs = deterministic_double_field(n, trial);
        Field3d solution = Field3d::Zero(n);
        solver.solve(rhs, solution);
        const Field3d residual = matrix * solution - rhs;
        check::require(residual.norm() <= 1.e-10 * rhs.norm(), message);
    }
}

void test_prepared_predictor() {
    const bool mixed = envOptions::useMixedPrecision();
    nlohmann::json config = settings();
    config["NumCellsX"] = 9;
    config["NumCellsY"] = 9;
    config["NumCellsZ"] = 20;
    config["Boundary_conditions"] = nlohmann::json::parse(
        R"([{"open":[{"face":"XMIN"},{"face":"XMAX"},{"face":"YMIN"},{"face":"YMAX"},{"face":"ZMAX"}]},)"
        R"({"er0":{"face":"ZMIN","inner_radius":1.0,"width":1.0,"potential_drop":0.1,"mode":"solv"}}])");
    char program[] = "prepared_predictor";
    char* argv[] = {program};
    SimulationEcsim simulation(config, {{"particles", nlohmann::json::array()}}, 1, argv);
    simulation.init();
    EcsimFieldSystem& system = simulation.field_system;
    cover_all_cells(system, simulation.domain);
    const int n = system.unknowns();
    PredictorSolver solver;
    // Force transitions between populated stencils, zero response coefficients
    // and a new pattern of dropped coefficients at the very same matrix address.
    for (int pass = 0; pass < 3; ++pass) {
        fill_response_values(system, pass);
        const Operator& matrix = system.predictor_matrix();
        solver.prepare(matrix, system.L, system.storage_index, system.unknown_index, system.domain(), system.periodic(),
                       system.response_generation());
        check::require(solver.has_stencil_rows() == mixed,
                       "open/er0 Nz=20 predictor exercises the packed stencil path");
        if (mixed) {
            check_float_product(solver, matrix, n, "prepared predictor product matches CSR");
        }
        check_solve_residual(solver, matrix, n, "both right-hand sides meet the original CSR tolerance");
    }
}

void test_periodic_predictor() {
    const bool mixed = envOptions::useMixedPrecision();
    nlohmann::json config = periodic_config(8, 8, 16);
    char program[] = "periodic_predictor";
    char* argv[] = {program};
    SimulationEcsim simulation(config, {{"particles", nlohmann::json::array()}}, 1, argv);
    simulation.init();
    EcsimFieldSystem& system = simulation.field_system;
    cover_all_cells(system, simulation.domain);
    fill_response_values(system, 0);
    const int n = system.unknowns();
    const Operator& matrix = system.predictor_matrix();
    PredictorSolver solver;
    solver.prepare(matrix, system.L, system.storage_index, system.unknown_index, system.domain(), system.periodic(),
                   system.response_generation());
    check::require(solver.has_stencil_rows() == mixed,
                   "periodic 8x8x16 predictor packs full z rows including wrap neighbours");
    if (mixed) {
        check_float_product(solver, matrix, n, "periodic predictor product matches CSR");
    }
    check_solve_residual(solver, matrix, n, "periodic predictor solve meets the original CSR tolerance");
}

void check_fallback_case(int nz, const std::string& label) {
    const bool mixed = envOptions::useMixedPrecision();
    nlohmann::json config = periodic_config(8, 8, nz);
    char program[] = "fallback_predictor";
    char* argv[] = {program};
    SimulationEcsim simulation(config, {{"particles", nlohmann::json::array()}}, 1, argv);
    simulation.init();
    EcsimFieldSystem& system = simulation.field_system;
    cover_all_cells(system, simulation.domain);
    fill_response_values(system, 0);
    const int n = system.unknowns();
    const Operator& matrix = system.predictor_matrix();
    PredictorSolver solver;
    solver.prepare(matrix, system.L, system.storage_index, system.unknown_index, system.domain(), system.periodic(),
                   system.response_generation());
    check::require(!solver.has_stencil_rows(), label + " keeps only CSR rows");
    if (mixed) {
        check_float_product(solver, matrix, n, label + " product matches CSR");
    }
    check_solve_residual(solver, matrix, n, label + " solve meets the original CSR tolerance");
}

void test_fallback_predictor() {
    check_fallback_case(8, "short z storage (NumCellsZ=8)");
    check_fallback_case(4, "short periodic z axis (NumCellsZ=4)");
}

void test_zero_pattern_fallback() {
    const bool mixed = envOptions::useMixedPrecision();
    nlohmann::json config = periodic_config(6, 6, 6);
    char program[] = "zero_pattern";
    char* argv[] = {program};
    SimulationEcsim simulation(config, {{"particles", nlohmann::json::array()}}, 1, argv);
    simulation.init();
    EcsimFieldSystem& system = simulation.field_system;
    const int n = system.unknowns();
    Operator zero_matrix(n, n);
    zero_matrix.makeCompressed();
    Operator zero_pattern(n, n);
    zero_pattern.makeCompressed();
    PredictorSolver solver;
    solver.prepare(zero_matrix, zero_pattern, system.storage_index, system.unknown_index, system.domain(),
                   system.periodic(), system.response_generation());
    check::require(!solver.has_stencil_rows(), "zero pattern leaves only CSR rows");
    if (mixed) {
        Field3dFp32 input(n);
        Field3dFp32 result(n);
        for (int i = 0; i < n; ++i) {
            input[i] = 1.0f;
            result[i] = 1.0f;
        }
        solver.multiply(input, result);
        for (int i = 0; i < n; ++i) {
            check::near(result[i], 0.0, 0.0,
                        "all-zero matrix multiply writes zero rows including the last split block");
        }
    }
}

void test_predictor_cover_rebuilds() {
    const bool mixed = envOptions::useMixedPrecision();
    nlohmann::json config = periodic_config(8, 8, 20);
    char program[] = "cover_predictor";
    char* argv[] = {program};
    SimulationEcsim simulation(config, {{"particles", nlohmann::json::array()}}, 1, argv);
    simulation.init();
    EcsimFieldSystem& system = simulation.field_system;
    const int n = system.unknowns();
    PredictorSolver solver;
    const auto check_state = [&](const std::string& label) {
        fill_response_values(system, 0);
        const Operator& matrix = system.predictor_matrix();
        solver.prepare(matrix, system.L, system.storage_index, system.unknown_index, system.domain(), system.periodic(),
                       system.response_generation());
        if (mixed) {
            check_float_product(solver, matrix, n, label + ": product matches CSR");
        }
        check_solve_residual(solver, matrix, n, label + ": solve meets the original CSR tolerance");
    };
    Array3D<int8_t> occupied(simulation.domain.size());
    for (int i = 0; i < occupied.capacity(); ++i) {
        occupied(i) = 0;
    }
    check_state("vacuum pattern");
    occupied(simulation.domain.size().x() / 2, simulation.domain.size().y() / 2, simulation.domain.size().z() / 2) = 1;
    check::require(system.cover_cells(occupied), "partial plasma must rebuild the response pattern");
    check_state("partial plasma pattern");
    for (int i = 0; i < occupied.capacity(); ++i) {
        occupied(i) = 1;
    }
    check::require(system.cover_cells(occupied), "full plasma must rebuild the response pattern again");
    check_state("full plasma pattern");
}

}   // namespace

int main() {
    return check::run([] {
        check::scenario("prepared predictor matches independent CSR", test_prepared_predictor);
        check::scenario("prepared predictor rebuilds plan when cover changes", test_predictor_cover_rebuilds);
        check::scenario("periodic predictor packs wrap rows and matches CSR", test_periodic_predictor);
        check::scenario("fallback predictor keeps CSR rows when packing is unavailable", test_fallback_predictor);
        check::scenario("zero predictor pattern exercises the final split block", test_zero_pattern_fallback);
        check::scenario("constant fields with zero Lmat2", test_constant_fields_with_zero_lmat2);
        check::scenario("synthetic diagonal Lmat2 scales the solve", test_synthetic_diagonal_lmat2);
        check::scenario("external-field predictor subtracts Lmat2*E_external", test_external_field_path);
        check::scenario("Corr solve_electric_field_from_deposited_current gives En = E - dt*J for constant fields",
                        test_ecsim_corr_correct_e_constant_fields);
    });
}
