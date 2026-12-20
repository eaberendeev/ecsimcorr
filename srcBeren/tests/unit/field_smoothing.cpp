// FieldSmoothing keeps the ECSIM-Corr coupling energy-conserving only if S is
// symmetric on the field unknowns, including the edges dropped at walls and the
// periodic joins. A constant field must stay constant away from walls.

#include "simulation/ecsim/field_smoothing.h"

#include <cmath>
#include <random>
#include <string>

#include "config/boundary_config.h"
#include "fields/maxwell_operators.h"
#include "nlohmann/json.hpp"
#include "simulation/boundary_conditions.h"
#include "simulation/ecsim/field_system.h"
#include "test_support.h"

namespace {
struct SmoothingSetup {
    Domain domain;
    BoundaryConditionHandler handler;
    EcsimFieldSystem system;
    Field3d active;
};

void build(SmoothingSetup& setup, const std::string& boundaries) {
    setup.domain.init(Vector3I(6, 5, 4), Vector3R(0.7, 1.1, 0.9));
    setup.handler = boundary_conditions_from_config(nlohmann::json::parse(boundaries), setup.domain);
    setup.system.init(assemble_maxwell_stencils(setup.domain, setup.handler), setup.domain, 0.3, setup.handler);
    Field3d scale(setup.domain.size(), 3), offset(setup.domain.size(), 3);
    scale.data().setOnes();
    offset.setZero();
    setup.handler.apply_to_fields(scale, FieldType::ELECTRIC, setup.domain);
    setup.handler.apply_to_fields(offset, FieldType::ELECTRIC, setup.domain);
    setup.active.resize(setup.domain.size(), 3);
    for (int i = 0; i < setup.active.capacity(); ++i) {
        setup.active[i] = scale[i] != offset[i] ? 1.0 : 0.0;
    }
}

double dot(const Field3d& a, const Field3d& b) {
    return a.data().dot(b.data());
}

void smoothing_is_symmetric(const std::string& boundaries, const std::string& what) {
    SmoothingSetup setup;
    build(setup, boundaries);
    FieldSmoothing smoothing;
    smoothing.init(setup.system, setup.domain, setup.active, 3, 0.5);
    check::require(smoothing.active(), what + ": three passes below center 1 smooth");
    const int n = setup.system.unknowns();
    std::mt19937 generator(7);
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    Field3d x(n), y(n);
    for (int u = 0; u < n; ++u) {
        x[u] = uniform(generator);
        y[u] = uniform(generator);
    }
    Field3d sx = x, sy = y;
    smoothing.apply(sx);
    smoothing.apply(sy);
    const double scale = std::sqrt(dot(x, x) * dot(y, y));
    check::near(dot(x, sy), dot(y, sx), 1e-13 * scale, what + ": x.Sy = y.Sx");
    // Each pass is 1/2 f + 1/12 of the face neighbours, so S is a contraction: |Sx| <= |x|.
    check::require(dot(sx, sx) <= dot(x, x) * (1.0 + 1e-14), what + ": smoothing does not amplify");
}

void periodic_constant_stays_constant() {
    SmoothingSetup setup;
    build(setup,
          R"({"Boundary_conditions":[{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},
              {"periodic":{"face":"ZMIN"}}]})");
    FieldSmoothing smoothing;
    smoothing.init(setup.system, setup.domain, setup.active, 4, 0.5);
    Field3d x(setup.system.unknowns());
    for (int u = 0; u < x.size(); ++u) {
        x[u] = 0.37;
    }
    smoothing.apply(x);
    double largest = 0.0;
    for (int u = 0; u < x.size(); ++u) {
        largest = std::max(largest, std::abs(x[u] - 0.37));
    }
    check::near(largest, 0.0, 1e-15, "a constant field on a periodic grid is unchanged");
}

void center_one_is_identity() {
    SmoothingSetup setup;
    build(setup, R"({"Boundary_conditions":[{"periodic":{"face":"XMIN"}}]})");
    FieldSmoothing smoothing;
    smoothing.init(setup.system, setup.domain, setup.active, 5, 1.0);
    check::require(!smoothing.active(), "center 1 turns smoothing off");
}
}   // namespace

int main() {
    return check::run([] {
        check::scenario("Smoothing is symmetric with periodic x and walls elsewhere", [] {
            smoothing_is_symmetric(R"({"Boundary_conditions":[{"periodic":{"face":"XMIN"}}]})", "periodic x");
        });
        check::scenario("Smoothing is symmetric on a fully periodic grid", [] {
            smoothing_is_symmetric(
                R"({"Boundary_conditions":[{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},
                    {"periodic":{"face":"ZMIN"}}]})",
                "periodic");
        });
        check::scenario("Smoothing is symmetric next to open walls", [] {
            smoothing_is_symmetric(
                R"({"Boundary_conditions":[{"periodic":{"face":"XMIN"}},{"open":[{"face":"ZMIN"},{"face":"ZMAX"}]}]})",
                "open z walls");
        });
        check::scenario("Smoothing keeps a periodic constant", periodic_constant_stays_constant);
        check::scenario("Smoothing with center 1 is off", center_one_is_identity);
    });
}
