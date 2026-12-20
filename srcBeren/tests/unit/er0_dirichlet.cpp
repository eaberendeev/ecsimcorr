// Тесты электрической Дирихле-маски условия er0 (режим "solv") и утилит
// наложения строк матрицы / правой части. Сетка маленькая, без частиц.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <nlohmann/json.hpp>
#include <stdexcept>
#include <string>
#include <vector>

#include "config/boundary_config.h"
#include "grid/domain.h"
#include "include/types.h"
#include "simulation/boundary_conditions.h"
#include "test_support.h"
#include "utils/containers.h"
#include "utils/sgs.h"

namespace {

constexpr double kEps = 1e-15;
// Midpoint quadrature of the reference across a step of Er is accurate to ~1e-6 of the step.
constexpr double kValueTol = 1e-5 * 0.1 / SGS::MC2;
// Тот же допуск, что у OpenBoundaryCondition::eps_ (см. boundary_conditions.h).
constexpr double kMaskEps = 1e-10;

// Домен 8x8x6 ячеек по 1.0, ghost=1 -> сетка 11x11x9.
// Плоскость Ex/Ey: z = (k - ghost) * dz; плоскость Ez: z = (k - ghost + 0.5) * dz.
Domain make_domain(bool with_cylinder = false) {
    Domain domain;
    domain.init(Vector3I(8, 8, 6), Vector3R(1.0, 1.0, 1.0));
    if (with_cylinder) {
        domain.set_cylinder(Vector3R(4.0, 4.0, 0.0), 4.0);
    }
    return domain;
}

nlohmann::json bc_json(const std::string& conditions) {
    return nlohmann::json::parse(std::string(R"({"Boundary_conditions": )") + conditions + "}");
}

struct Er0Params {
    Er0Profile profile = Er0Profile::Step;
    double inner_radius = 1.0;
    double r0 = 1.0;
    double width = 1.0;
    double potential_drop = 0.1 / SGS::MC2;
};

int face_plane_k(const Domain& domain, Face face) {
    const int ghost = GHOST_CELLS;
    return (face == Face::ZMIN) ? ghost : domain.size().z() - ghost - 1;
}

// Pointwise radial field of the profile, independent of Er0Condition.
double reference_radial(double rr, const Er0Params& p) {
    constexpr double kPi = 3.14159265358979323846;
    const double ring = -p.potential_drop / p.width;
    const auto cosine_ring = [&](double centre) {
        const double offset = rr - centre;
        return std::abs(offset) < 0.5 * p.width ? 1.0 + std::cos(2.0 * kPi * offset / p.width) : 0.0;
    };
    switch (p.profile) {
        case Er0Profile::Step:
            return (rr >= p.inner_radius && rr <= p.inner_radius + p.width) ? ring : 0.0;
        case Er0Profile::Cosine:
            return ring * cosine_ring(p.r0);
        case Er0Profile::Plateau: {
            const double plateau = -p.potential_drop / p.r0;
            if (rr < p.width) {
                return 0.5 * plateau * (1.0 - std::cos(kPi * rr / p.width));
            }
            if (rr <= p.r0) {
                return plateau;
            }
            if (rr < p.r0 + p.width) {
                return 0.5 * plateau * (1.0 + std::cos(kPi * (rr - p.r0) / p.width));
            }
            return 0.0;
        }
        case Er0Profile::Reversed:
            return ring * (cosine_ring(p.r0 + 0.5 * p.width) - cosine_ring(p.r0 - 0.5 * p.width));
    }
    return 0.0;
}

// Независимый расчёт предписанного значения в узле (i,j,k,d): среднее E·t вдоль ребра,
// т.е. линейный интеграл поля по ребру (для потенциального поля равен -dphi/h).
double expected_value(const Domain& domain, Face face, int i, int j, int k, int d, const Er0Params& p) {
    if (d >= 2 || k != face_plane_k(domain, face)) {
        return 0.0;
    }
    const double dx = domain.cell_size().x();
    const double dy = domain.cell_size().y();
    const double h = (d == 0) ? dx : dy;
    const double center_x = 0.5 * domain.num_cells().x() * dx;
    const double center_y = 0.5 * domain.num_cells().y() * dy;
    const Vector3R pos = domain.storage_node_position(i, j, k, FieldType::ELECTRIC, d);
    constexpr int samples = 200000;
    double sum = 0.0;
    for (int n = 0; n < samples; ++n) {
        const double shift = ((n + 0.5) / samples - 0.5) * h;
        const double xx = pos.x() - center_x + ((d == 0) ? shift : 0.0);
        const double yy = pos.y() - center_y + ((d == 1) ? shift : 0.0);
        const double rr = std::hypot(xx, yy);
        if (rr > 0.0) {
            sum += reference_radial(rr, p) * ((d == 0) ? xx : yy) / rr;
        }
    }
    return sum / samples;
}

bool in_mask(const Domain& domain, Face face, int i, int j, int k, int d) {
    const Vector3R pos = domain.storage_node_position(i, j, k, FieldType::ELECTRIC, d);
    return domain.geom.is_outside_face(face, pos, -0.0 + kMaskEps) &&
           domain.geom.contains_ignoring_face(face, pos, 0.0);
}

struct ExpectedMask {
    std::vector<ElectricDirichletEntry> entries;
    int ring_count = 0;
};

// Независимая реконструкция ожидаемой маски по геометрическим предикатам.
ExpectedMask build_expected(const Domain& domain, Face face, const Er0Params& p) {
    ExpectedMask result;
    for (int i = 0; i < domain.size().x(); ++i) {
        for (int j = 0; j < domain.size().y(); ++j) {
            for (int k = 0; k < domain.size().z(); ++k) {
                for (int d = 0; d < 3; ++d) {
                    if (!in_mask(domain, face, i, j, k, d)) {
                        continue;
                    }
                    const double value = expected_value(domain, face, i, j, k, d, p);
                    result.entries.push_back({domain.vind(i, j, k, d), value});
                    if (std::abs(value) > kValueTol) {
                        result.ring_count++;
                    }
                }
            }
        }
    }
    std::sort(result.entries.begin(), result.entries.end(),
              [](const ElectricDirichletEntry& a, const ElectricDirichletEntry& b) { return a.row < b.row; });
    return result;
}

void check_mask_matches(const std::vector<ElectricDirichletEntry>& actual, const ExpectedMask& expected,
                        const std::string& prefix) {
    check::equal(static_cast<int>(actual.size()), static_cast<int>(expected.entries.size()), prefix + ": размер маски");
    if (actual.size() != expected.entries.size()) {
        return;
    }
    int row_mismatch = 0;
    int value_mismatch = 0;
    for (size_t n = 0; n < actual.size(); ++n) {
        if (actual[n].row != expected.entries[n].row) {
            row_mismatch++;
        }
        if (!std::isfinite(actual[n].value) || std::abs(actual[n].value - expected.entries[n].value) > kValueTol) {
            value_mismatch++;
        }
    }
    check::equal(row_mismatch, 0, prefix + ": набор строк");
    check::equal(value_mismatch, 0, prefix + ": значения");

    int nonzero = 0;
    for (const auto& e : actual) {
        if (std::abs(e.value) > kValueTol) {
            nonzero++;
        }
    }
    check::equal(nonzero, expected.ring_count, prefix + ": число ненулевых (кольцевых) DOF");
}

void test_mask_zmin() {
    Domain domain = make_domain();
    BoundaryConditionHandler handler;
    handler = boundary_conditions_from_config(
        bc_json(R"([{"open": [{"face": "ZMAX"}]}, {"er0": {"face": "ZMIN", )"
                R"("inner_radius": 1.0, "width": 1.0, "potential_drop": 0.1, "mode": "solv"}}])"),
        domain);
    const auto& entries = handler.electric_dirichlet(domain);
    const Er0Params p;
    check_mask_matches(entries, build_expected(domain, Face::ZMIN, p), "ZMIN");

    // «Лишний» узел k=0 (z<0) входит в маску для всех компонент и равен нулю.
    int k0_count = 0;
    int k0_nonzero = 0;
    for (const auto& e : entries) {
        const auto [i, j, k, d] = domain.grid.pos_vind_range(e.row);
        (void) i;
        (void) j;
        (void) d;
        if (k == 0) {
            k0_count++;
            if (e.value != 0.0) {
                k0_nonzero++;
            }
        }
    }
    check::require(k0_count > 0, "ZMIN: лишняя плоскость k=0 в маске");
    check::equal(k0_nonzero, 0, "ZMIN: лишняя плоскость k=0 обнулена");

    // Ez на k=GHOST_CELLS (z=+0.5) лежит внутри домена — это свободный DOF, не в маске.
    int ez_inside = 0;
    for (int i = 0; i < domain.size().x(); ++i) {
        for (int j = 0; j < domain.size().y(); ++j) {
            if (in_mask(domain, Face::ZMIN, i, j, GHOST_CELLS, 2)) {
                ez_inside++;
            }
        }
    }
    check::equal(ez_inside, 0, "ZMIN: Ez(k=GHOST_CELLS) не в маске");
}

void test_mask_zmax() {
    Domain domain = make_domain();
    BoundaryConditionHandler handler;
    handler = boundary_conditions_from_config(
        bc_json(R"([{"open": [{"face": "ZMIN"}]}, {"er0": {"face": "ZMAX", )"
                R"("inner_radius": 1.0, "width": 1.0, "potential_drop": 0.1, "mode": "solv"}}])"),
        domain);
    const auto& entries = handler.electric_dirichlet(domain);
    const Er0Params p;
    check_mask_matches(entries, build_expected(domain, Face::ZMAX, p), "ZMAX");

    const int k_face = face_plane_k(domain, Face::ZMAX);
    const int k_extra = domain.size().z() - 1;

    int ring_face = 0;
    int extra = 0;
    int ez_face = 0;
    int zero_violations = 0;
    for (const auto& e : entries) {
        const auto [i, j, k, d] = domain.grid.pos_vind_range(e.row);
        (void) i;
        (void) j;
        if (k == k_face && d < 2 && e.value != 0.0) {
            ring_face++;
        }
        if (k == k_face && d == 2) {
            ez_face++;
            if (e.value != 0.0) {
                zero_violations++;
            }
        }
        if (k == k_extra) {
            extra++;
            if (e.value != 0.0) {
                zero_violations++;
            }
        }
    }
    check::require(ring_face > 0, "ZMAX: кольцо на k=size_z-2");
    check::require(extra > 0, "ZMAX: лишняя плоскость k=size_z-1 в маске");
    check::require(ez_face > 0, "ZMAX: Ez(k=size_z-2) вне домена — в маске");
    check::equal(zero_violations, 0, "ZMAX: лишняя плоскость и Ez вне домена равны нулю");

    // Ez на k=size_z-3 лежит внутри домена — свободный DOF, не в маске.
    int ez_inside = 0;
    for (int i = 0; i < domain.size().x(); ++i) {
        for (int j = 0; j < domain.size().y(); ++j) {
            if (in_mask(domain, Face::ZMAX, i, j, k_face - 1, 2)) {
                ez_inside++;
            }
        }
    }
    check::equal(ez_inside, 0, "ZMAX: Ez(k=size_z-3) не в маске");
}

// Radial profile on ZMIN: values against independent edge integrals; the prescribed
// in-plane field is a discrete gradient (zero circulation around every face cell)
// and its Ex sum from the axis to the wall is the profile's drop.
void check_profile_zmin(const std::string& name, const std::string& er0_json, const Er0Params& p,
                        double expected_drop) {
    Domain domain = make_domain();
    BoundaryConditionHandler handler;
    handler = boundary_conditions_from_config(bc_json(R"([{"open": [{"face": "ZMAX"}]}, {"er0": )" + er0_json + "}]"),
                                              domain);
    const std::vector<ElectricDirichletEntry>& entries = handler.electric_dirichlet(domain);
    check_mask_matches(entries, build_expected(domain, Face::ZMIN, p), "ZMIN " + name);

    const int k_face = face_plane_k(domain, Face::ZMIN);
    Field3d field(domain.size(), 3);
    field.setZero();
    for (const ElectricDirichletEntry& e : entries) {
        const std::array<int, 4> node = domain.grid.pos_vind_range(e.row);
        field(node[0], node[1], node[2], node[3]) = e.value;
    }
    double max_curl = 0.0;
    for (int i = 0; i + 1 < domain.size().x(); ++i) {
        for (int j = 0; j + 1 < domain.size().y(); ++j) {
            const double curl = field(i, j, k_face, 0) + field(i + 1, j, k_face, 1) - field(i, j + 1, k_face, 0) -
                                field(i, j, k_face, 1);
            max_curl = std::max(max_curl, std::abs(curl));
        }
    }
    check::require(max_curl < 1e-12 * p.potential_drop, name + ": дискретный ротор на грани равен нулю");

    const int i_axis = GHOST_CELLS + domain.num_cells().x() / 2;
    const int j_axis = GHOST_CELLS + domain.num_cells().y() / 2;
    double drop = 0.0;
    double peak = 0.0;
    for (int i = i_axis; i < GHOST_CELLS + domain.num_cells().x(); ++i) {
        drop += field(i, j_axis, k_face, 0) * domain.cell_size().x();
        peak = std::max(peak, std::abs(field(i, j_axis, k_face, 0)));
    }
    check::near(drop, expected_drop, 1e-12 * p.potential_drop, name + ": интеграл Ex от оси до стенки");
    check::require(peak > 0.1 * p.potential_drop, name + ": поле на грани ненулевое");
}

void test_mask_zmin_cosine() {
    Er0Params p;
    p.profile = Er0Profile::Cosine;
    p.r0 = 1.0;
    p.width = 1.0;
    check_profile_zmin("cosine",
                       R"({"face": "ZMIN", "profile": "cosine", "r0": 1.0, "width": 1.0, )"
                       R"("potential_drop": 0.1, "mode": "solv"})",
                       p, -p.potential_drop);
}

void test_mask_zmin_plateau() {
    Er0Params p;
    p.profile = Er0Profile::Plateau;
    p.r0 = 2.5;
    p.width = 1.0;
    check_profile_zmin("plateau",
                       R"({"face": "ZMIN", "profile": "plateau", "r0": 2.5, "width": 1.0, )"
                       R"("potential_drop": 0.1, "mode": "solv"})",
                       p, -p.potential_drop);
}

// Two rings of opposite Er: the core is at the wall potential, so the net drop is zero.
void test_mask_zmin_reversed() {
    Er0Params p;
    p.profile = Er0Profile::Reversed;
    p.r0 = 2.0;
    p.width = 1.0;
    check_profile_zmin("reversed",
                       R"({"face": "ZMIN", "profile": "reversed", "r0": 2.0, "width": 1.0, )"
                       R"("potential_drop": 0.1, "mode": "solv"})",
                       p, 0.0);
}

void test_overwrite_has_no_mask() {
    Domain domain = make_domain();
    BoundaryConditionHandler handler;
    handler = boundary_conditions_from_config(
        bc_json(R"([{"er0": {"face": "ZMIN", "inner_radius": 1.0, "width": 1.0, "potential_drop": 0.1}}])"), domain);
    check::require(handler.electric_dirichlet(domain).empty(), "overwrite: маска пуста по умолчанию");
}

void test_mask_respects_cylinder() {
    Domain domain = make_domain(true);
    BoundaryConditionHandler handler;
    handler = boundary_conditions_from_config(bc_json(R"([{"open": [{"face": "CYLINDER"}, {"face": "ZMAX"}]}, )"
                                                      R"({"er0": {"face": "ZMIN", "inner_radius": 1.0, "width": 1.0, )"
                                                      R"("potential_drop": 0.1, "mode": "solv"}}])"),
                                              domain);
    const auto& entries = handler.electric_dirichlet(domain);
    int outside = 0;
    for (const auto& e : entries) {
        const auto [i, j, k, d] = domain.grid.pos_vind_range(e.row);
        const Vector3R pos = domain.storage_node_position(i, j, k, FieldType::ELECTRIC, d);
        if (std::hypot(pos.x() - 4.0, pos.y() - 4.0) > 4.0 + kMaskEps) {
            outside++;
        }
    }
    check::require(!entries.empty(), "цилиндр: маска не пуста");
    check::equal(outside, 0, "цилиндр: узлы вне цилиндра исключены");
}

void test_open_plus_er0_conflict() {
    Domain domain = make_domain();
    BoundaryConditionHandler handler;
    bool thrown = false;
    try {
        handler =
            boundary_conditions_from_config(bc_json(R"([{"open": [{"face": "ZMIN"}]}, {"er0": {"face": "ZMIN", )"
                                                    R"("inner_radius": 1.0, "width": 1.0, "potential_drop": 0.1, )"
                                                    R"("mode": "solv"}}])"),
                                            domain);
    } catch (const std::runtime_error&) {
        thrown = true;
    }
    check::require(thrown, "open+er0 на одной грани -> ошибка");
}

bool load_throws(const std::string& conditions) {
    Domain domain = make_domain();
    BoundaryConditionHandler handler;
    try {
        handler = boundary_conditions_from_config(bc_json(conditions), domain);
    } catch (const std::exception&) {
        return true;
    }
    return false;
}

void test_invalid_er0_params() {
    check::require(load_throws(R"([{"er0":{"face":"ZMIN","profile":"cosine","r0":0.4,"width":1}}])"),
                   "cosine ring cannot extend to negative radii");
    check::require(!load_throws(R"([{"er0":{"face":"ZMIN","profile":"cosine","r0":0.5,"width":1}}])"),
                   "cosine ring may touch the axis");
    check::require(load_throws(R"([{"er0": {"face": "ZMIN", "width": 0.0}}])"), "er0: width=0 -> ошибка");
    check::require(load_throws(R"([{"er0": {"face": "ZMIN", "inner_radius": -1.0}}])"),
                   "er0: inner_radius<0 -> ошибка");
    check::require(load_throws(R"([{"er0": {"face": "XMIN"}}])"), "er0: face XMIN -> ошибка");
    check::require(load_throws(R"([{"er0": {"face": "ZMIN", "mode": "fast"}}])"), "er0: неизвестный mode -> ошибка");
    check::require(load_throws(R"([{"er0": {"face": "ZMIN", "profile": "gauss"}}])"),
                   "er0: неизвестный profile -> ошибка");
    check::require(load_throws(R"([{"er0": {"face": "ZMIN", "profile": "cosine", "r0": -1.0}}])"),
                   "er0: r0<0 -> ошибка");
    check::require(!load_throws(R"([{"er0": {"face": "ZMIN", "profile": "cosine", "width": 1.0}}])"),
                   "er0: cosine с r0 по умолчанию допустим");
    check::require(!load_throws(R"([{"er0": {"face": "ZMIN"}}])"), "er0: параметры по умолчанию допустимы");
}

void test_mask_with_actual_halo_and_anisotropic_cells() {
    for (Face face : {Face::ZMIN, Face::ZMAX}) {
        Domain domain;
        domain.init(Vector3I(8, 10, 6), Vector3R(0.5, 0.75, 1.25));
        const auto face_name = face == Face::ZMIN ? "ZMIN" : "ZMAX";
        const auto config = bc_json(std::string(R"([{"er0":{"face":")") + face_name +
                                    R"(","inner_radius":1,"width":1,"potential_drop":0.1,"mode":"solv"}}])");
        auto handler = boundary_conditions_from_config(config, domain);
        const auto& entries = handler.electric_dirichlet(domain);
        const auto expected = build_expected(domain, face, Er0Params{});
        check_mask_matches(entries, expected, "actual halo and anisotropic Yee coordinates");
        check::require(expected.ring_count > 0, "nonzero prescribed radial field on the physical face");
        Field3d rhs(domain.size(), 3);
        rhs.data().setConstant(17);
        impose_dirichlet_rhs(rhs, entries, domain);
        for (const auto& entry : entries) {
            check::near(rhs[entry.row], entry.value, kEps,
                        "prescribed value reaches the same raw RHS degree of freedom");
        }
    }
}

void test_impose_dirichlet_rows() {
    Operator mat(6, 6);
    std::vector<Trip> trips;
    for (int i = 0; i < 6; ++i) {
        trips.emplace_back(i, i, 1.0);
        if (i + 1 < 6) {
            trips.emplace_back(i, i + 1, 0.5);
            trips.emplace_back(i + 1, i, 0.5);
        }
    }
    mat.setFromTriplets(trips.begin(), trips.end());
    mat.makeCompressed();

    // Repeated rows and arbitrary order must not cause concurrent writes.
    impose_dirichlet_rows(mat, {{3, -1.0}, {0, 2.5}, {3, -1.0}, {0, 2.5}});

    check::equal(mat.coeff(0, 0), 1.0, kEps, "impose_rows: A(0,0)=1");
    check::equal(mat.coeff(0, 1), 0.0, kEps, "impose_rows: строка 0 обнулена");
    check::equal(mat.coeff(3, 3), 1.0, kEps, "impose_rows: A(3,3)=1");
    check::equal(mat.coeff(3, 2), 0.0, kEps, "impose_rows: строка 3 обнулена");
    // Столбцы закреплённых DOF не трогаются: свободные строки сохраняют связь
    // с предписанным полем (вклад A_fc * g).
    check::equal(mat.coeff(1, 0), 0.5, kEps, "impose_rows: столбец 0 сохранён в свободной строке");
    check::equal(mat.coeff(4, 3), 0.5, kEps, "impose_rows: столбец 3 сохранён в свободной строке");
    check::equal(mat.coeff(1, 1), 1.0, kEps, "impose_rows: свободная строка не изменена");

    // Строка без диагонального элемента -> исключение.
    Operator bad(2, 2);
    std::vector<Trip> bad_trips = {Trip(0, 1, 1.0), Trip(1, 0, 1.0)};
    bad.setFromTriplets(bad_trips.begin(), bad_trips.end());
    bool thrown = false;
    try {
        impose_dirichlet_rows(bad, {{0, 1.0}});
    } catch (const std::runtime_error&) {
        thrown = true;
    }
    check::require(thrown, "impose_rows: нет диагонали -> ошибка");
}

void test_impose_dirichlet_rhs() {
    Domain domain = make_domain();
    Field3d rhs(domain.size(), 3);
    rhs.setZero();

    impose_dirichlet_rhs(rhs, {{0, 2.5}, {3, -1.0}}, domain);

    const auto [i0, j0, k0, d0] = domain.grid.pos_vind_range(0);
    check::equal(rhs(i0, j0, k0, d0), 2.5, kEps, "impose_rhs: строка 0");
    const auto [i1, j1, k1, d1] = domain.grid.pos_vind_range(3);
    check::equal(rhs(i1, j1, k1, d1), -1.0, kEps, "impose_rhs: строка 3");

    double untouched = 0.0;
    for (int i = 0; i < domain.size().x(); ++i) {
        for (int j = 0; j < domain.size().y(); ++j) {
            for (int k = 0; k < domain.size().z(); ++k) {
                for (int d = 0; d < 3; ++d) {
                    const int row = domain.vind(i, j, k, d);
                    if (row != 0 && row != 3) {
                        check::require(std::isfinite(rhs(i, j, k, d)), "finite unconstrained RHS");
                        untouched = std::max(untouched, std::abs(rhs(i, j, k, d)));
                    }
                }
            }
        }
    }
    check::equal(untouched, 0.0, kEps, "impose_rhs: остальные значения не тронуты");
}

}   // namespace

int main() {
    return check::run([] {
        check::scenario("ZMIN prescribed Yee values and extra ghost-plane zeros", test_mask_zmin);
        check::scenario("ZMAX prescribed Yee values and extra ghost-plane zeros", test_mask_zmax);
        check::scenario("Cosine radial profile: independent edge integrals, zero curl and the full drop",
                        test_mask_zmin_cosine);
        check::scenario("Plateau radial profile: independent edge integrals, zero curl and the full drop",
                        test_mask_zmin_plateau);
        check::scenario("Reversed radial profile: independent edge integrals, zero curl and no net drop",
                        test_mask_zmin_reversed);
        check::scenario("Overwrite mode does not constrain solver degrees of freedom", test_overwrite_has_no_mask);
        check::scenario("The electric mask excludes nodes outside the physical cylinder", test_mask_respects_cylinder);
        check::scenario("Conflicting open and Er0 settings must be rejected", test_open_plus_er0_conflict);
        check::scenario("Invalid radial profiles and widths must be rejected", test_invalid_er0_params);
        check::scenario("Dirichlet rows become identity while prescribed columns remain coupled",
                        test_impose_dirichlet_rows);
        check::scenario("Er0 physical face and RHS agree for halos 0/2 and anisotropic cells",
                        test_mask_with_actual_halo_and_anisotropic_cells);
        check::scenario("Only constrained RHS values are replaced", test_impose_dirichlet_rhs);
    });
}
