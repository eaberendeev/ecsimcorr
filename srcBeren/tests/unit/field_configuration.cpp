#include <algorithm>
#include <cmath>
#include <numbers>

#include "config/field_config.h"
#include "fields/Coil.h"
#include "fields/external_fieldsB.h"
#include "fields/external_fieldsE.h"
#include "test_case.h"

namespace {
void external_fields_add_the_configured_contributions() {
    Domain domain;
    domain.init(Vector3I(6, 6, 6), Vector3R(0.5, 0.75, 0.25));
    const nlohmann::json uniform = {{"uniform_field", {{"value", {1, 2, 3}}}}};
    const nlohmann::json cylinder = {{"uniformly_charged_cylinder", {{"radius", 0.7}, {"value", 4}}}};
    for (bool as_array : {false, true}) {
        nlohmann::json config;
        if (as_array) {
            config["ExternalFieldE"] = nlohmann::json::array({uniform, cylinder});
        } else {
            config["ExternalFieldE"] = {{"uniform_field", uniform.at("uniform_field")},
                                        {"uniformly_charged_cylinder", cylinder.at("uniformly_charged_cylinder")}};
        }
        Field3d field(domain.size(), 3);
        field.data().setConstant(0.5);
        create_electric_field_config(config)->apply(field, domain);
        // Ex nodes: r=0.25 inside the cylinder and r=0.75 outside it.
        // Er = value*r/2 inside; Er = value*R^2/(2*r) outside.
        check::near(field(GHOST_CELLS + 2, GHOST_CELLS + 3, GHOST_CELLS + 1, 0), 1.5 - 2 * 0.25, 1e-13,
                    "cylinder inner Ex plus uniform and initial E");
        check::near(field(GHOST_CELLS + 4, GHOST_CELLS + 3, GHOST_CELLS + 1, 0), 1.5 + 2 * 0.7 * 0.7 / 0.75, 1e-13,
                    "cylinder outer Ex plus uniform and initial E");
        check::near(field(GHOST_CELLS + 2, GHOST_CELLS + 3, GHOST_CELLS + 1, 2), 3.5, 0,
                    "cylinder preserves the uniform axial E");
    }
    Field3d magnetic(domain.size(), 3);
    magnetic.data().setConstant(0.5);
    create_magnetic_field_config({{"ExternalFieldB", nlohmann::json::array({uniform, uniform})}})
        ->apply(magnetic, domain);
    for (int d = 0; d < 3; ++d) {
        check::near(magnetic(2, 2, 2, d), 0.5 + 2 * (d + 1), 0, "uniform B contributions add to the initial field");
    }
    check::require(!create_electric_field_config(nlohmann::json::object()), "absent external E is disabled");
    check::require(!create_magnetic_field_config({{"ExternalFieldB", nlohmann::json::array({3, "unknown"})}}),
                   "unrecognized magnetic array entries remain ignored");
    Field3d zero_contribution(domain.size(), 3);
    zero_contribution.data().setConstant(0.5);
    create_electric_field_config({{"ExternalFieldE", {{"uniform_field", {{"value", {1, 2}}}}}}})
        ->apply(zero_contribution, domain);
    check::near((zero_contribution.data().array() - 0.5).matrix().norm(), 0, 0,
                "legacy incomplete uniform vector contributes zero");
}

// cosine_field: A_c cos(k . r + phase) at the Yee position of B_c, r from the
// box origin, k_a = 2 pi mode_a / L_a; whole modes repeat across the box.
void cosine_magnetic_field_on_yee_nodes() {
    Domain domain;
    const Vector3R h(0.5, 0.75, 0.25);
    domain.init(Vector3I(6, 6, 6), h);
    const nlohmann::json config = {
        {"InitialFieldB",
         nlohmann::json::array(
             {{{"cosine_field", {{"amplitude", {0.1, 0.2, 0.3}}, {"mode", {1, 0, 2}}, {"phase", 0.4}}}}})}};
    Field3d magnetic(domain.size(), 3);
    magnetic.setZero();
    create_magnetic_field_config(config, "InitialFieldB")->apply(magnetic, domain);
    const int g = GHOST_CELLS, i = 2, j = 3, k = 1;
    const double amplitude[3] = {0.1, 0.2, 0.3};
    for (int c = 0; c < 3; ++c) {
        // B_c sits half a cell off the node across c.
        const double x = (i + (c == 0 ? 0.0 : 0.5)) * h.x(), z = (k + (c == 2 ? 0.0 : 0.5)) * h.z();
        const double expected = amplitude[c] * std::cos(2 * std::numbers::pi * (x / 3.0 + 2 * z / 1.5) + 0.4);
        check::near(magnetic(g + i, g + j, g + k, c), expected, 1e-15, "cosine B at its Yee node");
        // The upper ghost node (physical index 6) is the periodic image of node 0.
        check::near(magnetic(g + 6, g + j, g + k, c) - magnetic(g, g + j, g + k, c), 0, 1e-14,
                    "whole mode repeats across the box");
    }
    // E_c sits half a cell off the node along c.
    Field3d electric(domain.size(), 3);
    electric.setZero();
    create_electric_field_config({{"InitialFieldE", config.at("InitialFieldB")}}, "InitialFieldE")
        ->apply(electric, domain);
    for (int c = 0; c < 3; ++c) {
        const double x = (i + (c == 0 ? 0.5 : 0.0)) * h.x(), z = (k + (c == 2 ? 0.5 : 0.0)) * h.z();
        const double expected = amplitude[c] * std::cos(2 * std::numbers::pi * (x / 3.0 + 2 * z / 1.5) + 0.4);
        check::near(electric(g + i, g + j, g + k, c), expected, 1e-15, "cosine E at its Yee node");
    }
    bool rejected = false;
    try {
        create_magnetic_field_config({{"InitialFieldB", {{"cosine_field", {{"amplitude", {1, 2}}}}}}}, "InitialFieldB");
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    check::require(rejected, "cosine_field needs amplitude and mode vectors");
}

// Independent physical Yee coordinates: changing halo width must not move the
// cylinder or the longitudinal interval of its azimuthal magnetic field.
void external_fields_use_physical_nodes() {
    {
        constexpr int ghost = GHOST_CELLS;
        Domain domain;
        const Vector3R h(0.5, 0.75, 0.25);
        domain.init(Vector3I(4, 3, 4), h);
        Field3d electric(domain.size(), 3), magnetic(domain.size(), 3);
        electric.setZero();
        magnetic.setZero();
        ElectricUniformlyChargedCylinderConfig(10, 2).apply(electric, domain);
        set_Bphi(magnetic, 2, 10, 0.25, 0.75, domain);
        for (int i = 0; i < domain.size().x(); ++i) {
            for (int j = 0; j < domain.size().y(); ++j) {
                for (int k = 0; k < domain.size().z(); ++k) {
                    const double x = (i - ghost) * h.x() - 1;
                    const double y = (j - ghost) * h.y() - 1.125;
                    const double z = (k - ghost + 0.5) * h.z();
                    const bool active = z >= 0.25 && z < 0.75;
                    check::near(electric(i, j, k, 0), x + 0.5 * h.x(), 1e-14, "physical Ex Yee coordinate");
                    check::near(electric(i, j, k, 1), y + 0.5 * h.y(), 1e-14, "physical Ey Yee coordinate");
                    check::near(magnetic(i, j, k, 0), active ? -(y + 0.5 * h.y()) : 0, 1e-14,
                                "Bx physical interval and Yee coordinate");
                    check::near(magnetic(i, j, k, 1), active ? x + 0.5 * h.x() : 0, 1e-14,
                                "By physical interval and Yee coordinate");
                }
            }
        }
        magnetic.setZero();
        set_coils(magnetic, domain, {{0.5, 3, 0.2}});
        check::require(magnetic.data().allFinite(), "coil axis and halo remain finite");
        check::near(magnetic(ghost + 2, ghost + 1, ghost + 1, 0), 0, 1e-14, "radial coil field vanishes on its axis");
    }
}

void cylinder_field_has_no_halo_dependent_cutoff() {
    {
        constexpr int ghost = GHOST_CELLS;
        Domain domain;
        domain.init(Vector3I(4, 3, 2), Vector3R(0.5, 0.75, 1));
        Field3d field(domain.size(), 3);
        field.setZero();
        constexpr double radius = 0.4, value = 2.5;
        ElectricUniformlyChargedCylinderConfig(radius, value).apply(field, domain);
        for (int i = 0; i < domain.size().x(); ++i) {
            for (int j = 0; j < domain.size().y(); ++j) {
                for (int d = 0; d < 2; ++d) {
                    const double x = (i - ghost + (d == 0 ? 0.5 : 0)) * 0.5 - 1;
                    const double y = (j - ghost + (d == 1 ? 0.5 : 0)) * 0.75 - 1.125;
                    const double r2 = x * x + y * y;
                    const double factor = r2 < radius * radius ? 1 : radius * radius / r2;
                    check::near(field(i, j, ghost, d), 0.5 * value * factor * (d == 0 ? x : y), 1e-14,
                                "analytic cylinder field including corners and halo");
                }
            }
        }
    }
}

void azimuthal_interval_excludes_its_exact_end_node() {
    Domain domain;
    domain.init(Vector3I(4, 3, 4), Vector3R(0.5, 0.75, 0.1));
    Field3d field(domain.size(), 3);
    field.setZero();
    const int g = GHOST_CELLS;
    const double end = domain.storage_node_position(g, g, g + 1, FieldType::MAGNETIC, 0).z();
    set_Bphi(field, 2, 10, 0, end, domain);
    check::near(field(g, g, g, 0), 0.75, 1e-14, "Bphi interval includes node before end");
    check::near(field(g, g, g + 1, 0), 0, 0, "Bphi excludes its exact physical end node");
}

void coil_parameters_reproduce_the_axis_field_and_superposition() {
    const std::vector<Coil> parameters{{0.5, 2, 0.3}, {-1, 1.5, -0.1}};
    CoilsArray coils(parameters);
    for (double z : {-2.0, 0.5, 3.0}) {
        double expected = 0;
        for (const Coil& coil : parameters) {
            const double distance = z - coil.z0;
            expected +=
                2 * std::numbers::pi * coil.I * coil.R * coil.R / std::pow(coil.R * coil.R + distance * distance, 1.5);
        }
        check::near(coils.get_Bz(z, 0), expected, 1e-12, "circular-loop axial B from Biot-Savart");
        check::near(coils.get_Br(z, 0), 0, 1e-12, "axial symmetry cancels radial B");
    }
    Domain domain;
    domain.init(Vector3I(4, 4, 4), Vector3R(0.5, 0.5, 0.5));
    const nlohmann::json coil_json =
        nlohmann::json::array({{{"z", 0.5}, {"R", 2}, {"I", 0.3}}, {{"z", -1}, {"R", 1.5}, {"I", -0.1}}});
    Field3d expected(domain.size(), 3), actual(domain.size(), 3);
    expected.data().setConstant(0.5);
    actual.data().setConstant(0.5);
    set_coils(expected, domain, parameters);
    const nlohmann::json config = {
        {"ExternalFieldB",
         nlohmann::json::array({{{"coils", coil_json}}, {{"uniform_field", {{"value", {1, 1, 1}}}}}})}};
    create_magnetic_field_config(config)->apply(actual, domain);
    check::require(actual.data().allFinite() && expected.data().allFinite(),
                   "coil fields must be finite at every node");
    check::near((actual.data() - expected.data()).minCoeff(), 1, 1e-12, "coils add to initial and uniform B");
    check::near((actual.data() - expected.data()).maxCoeff(), 1, 1e-12, "all magnetic nodes retain superposition");
    bool rejected = false;
    try {
        create_magnetic_field_config({{"ExternalFieldB", {{"coils", nlohmann::json::array({{{"z", 0}, {"R", 2}}})}}}});
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    check::require(rejected, "missing coil current must be rejected before applying a field");
}

// Mixed even/odd transverse dimensions put Bx or By exactly on the coil axis.
void coil_yee_nodes_can_lie_on_the_axis() {
    for (const Vector3I cells : {Vector3I(4, 3, 4), Vector3I(3, 4, 4), Vector3I(3, 3, 4)}) {
        Domain domain;
        domain.init(cells, Vector3R(1.0, 1.0, 1.0));
        const int g = GHOST_CELLS;
        Field3d field(domain.size(), 3);
        field.setZero();
        set_coils(field, domain, {{0.0, 3.0, 0.2}});
        check::require(field.data().allFinite(), "coil field is finite at all Yee axis nodes");
        const int i = g + cells.x() / 2, j = g + cells.y() / 2, k = g + 1;
        if (cells.x() % 2 == 0 && cells.y() % 2 == 1) {
            check::near(field(i, j, k, 0), 0, 0, "Bx on the axis is zero");
        }
        if (cells.x() % 2 == 1 && cells.y() % 2 == 0) {
            check::near(field(i, j, k, 1), 0, 0, "By on the axis is zero");
        }
        if (cells.x() % 2 == 1 && cells.y() % 2 == 1) {
            // On the axis: integral_0^(2*pi) dphi = 2*pi, z=1, R=3.
            const double expected = 0.2 * 9 * 2 * std::numbers::pi / std::pow(10.0, 1.5);
            check::near(field(i, j, k, 2), expected, 1e-13, "Bz on the axis has the analytical coil value");
        }
    }
}

void damping_matches_the_spatial_profile_and_removed_energy() {
    Domain domain;
    domain.init(Vector3I(6, 6, 6), Vector3R(0.5, 0.75, 0.25));
    for (const std::string type : {"None", "Rectangle", "CircleXY"}) {
        nlohmann::json config = {{"DampingType", type},
                                 {"DampingCoeff", 0.8},
                                 {"DampCellsX_glob", {2, 1}},
                                 {"DampCellsY_glob", {1, 2}},
                                 {"DampCellsZ_glob", {2, 2}}};
        const DampingParameters parameters = damping_parameters_from_config(config);
        // A parsed record owns its values; subsequent JSON edits cannot change the layer.
        config["DampingCoeff"] = 0;
        Field3d e(domain.size(), 3), b(domain.size(), 3);
        e.data().setConstant(1);
        b.data().setConstant(-2);
        const double removed = damping_fields(e, b, domain, parameters);
        double expected_removed = 0;
        for (int i = 0; i < domain.size().x(); ++i) {
            for (int j = 0; j < domain.size().y(); ++j) {
                for (int k = 0; k < domain.size().z(); ++k) {
                    double factor = 1;
                    if (type == "Rectangle") {
                        const Vector3I index(i, j, k);
                        const std::array<std::array<int, 2>, 3> widths{{{2, 1}, {1, 2}, {2, 2}}};
                        for (int axis = 0; axis < 3; ++axis) {
                            for (int side = 0; side < 2; ++side) {
                                const int distance = side == 0 ? index[axis] : domain.size()[axis] - 1 - index[axis];
                                const int width = widths[axis][side];
                                if (distance < width) {
                                    factor *= 0.8 + 0.2 * std::pow(double(distance) / width, 2);
                                }
                            }
                        }
                    } else if (type == "CircleXY") {
                        // Preserve the circular layer's existing radial convention: X spacing on both axes.
                        const int center = (domain.size().x() - 1) / 2;
                        const double r = 0.5 * std::hypot(i - center, j - center);
                        const double outer = 0.5 * 0.5 * (domain.size().x() - 1);
                        const double width = 2 * 0.5;
                        if (r > outer - width) {
                            factor = r >= outer ? 0.8 : 0.8 + 0.2 * std::pow((outer - r) / width, 2);
                        }
                    }
                    for (int d = 0; d < 3; ++d) {
                        check::near(e(i, j, k, d), factor, 1e-14, "E follows the quadratic damping profile");
                        check::near(b(i, j, k, d), -2 * factor, 1e-14, "B follows the same damping profile");
                    }
                    expected_removed += 0.5 * 3 * (1 + 4) * (1 - factor * factor);
                }
            }
        }
        check::near(removed, expected_removed, 1e-10, "damping returns the independently integrated energy loss");
    }
    check::require(damping_parameters_from_config({{"DampingCoeff", "ignored"}}).type == DampingType::None,
                   "disabled damping ignores unused parameters");
    const DampingParameters circle = damping_parameters_from_config({{"DampingType", "CircleXY"}});
    check::equal(circle.x_cells[0], 0, "missing circular width defaults to zero");
    check::equal(circle.x_cells[1], 0, "missing circular width defaults to zero on both sides");
    bool rejected = false;
    try {
        damping_parameters_from_config({{"DampingType", "unknown"}});
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    check::require(rejected, "unknown damping type is rejected during initialization");
}
}   // namespace

int main() {
    return check::run([] {
        check::scenario("Cylinder field has no halo-dependent cutoff", cylinder_field_has_no_halo_dependent_cutoff);
        check::scenario("Bphi excludes an exact physical end node", azimuthal_interval_excludes_its_exact_end_node);
        check::scenario("External fields use physical Yee nodes for the configured halo",
                        external_fields_use_physical_nodes);
        check::scenario("External E/B: additive JSON composition and analytic cylinder field",
                        external_fields_add_the_configured_contributions);
        check::scenario("Coils: Biot-Savart axis field, parsed superposition and incomplete input",
                        coil_parameters_reproduce_the_axis_field_and_superposition);
        check::scenario("Coil Yee nodes on the axis", coil_yee_nodes_can_lie_on_the_axis);
        check::scenario("Cosine electric and magnetic fields on Yee nodes", cosine_magnetic_field_on_yee_nodes);
        check::scenario("Damping: spatial profiles and energy loss from owned parameters",
                        damping_matches_the_spatial_profile_and_removed_energy);
    });
}
