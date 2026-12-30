#include <iostream>

#include "coupling/esirkepov.h"
#include "fields/maxwell_operators.h"
#include "simulation/ecsim/field_system.h"
#include "test_support.h"

namespace {
template <class Visit>
void visit_box(Vector3I lo, Vector3I hi, Visit visit) {
    for (int i = lo.x(); i < hi.x(); ++i) {
        for (int j = lo.y(); j < hi.y(); ++j) {
            for (int k = lo.z(); k < hi.z(); ++k) {
                for (int d = 0; d < 3; ++d) {
                    visit(i, j, k, d);
                }
            }
        }
    }
}

int check_exchange(const Domain& domain, bool periodic) {
    local_fields::LocalFieldGrid grid;
    grid.init(domain, {periodic, periodic, periodic});
    const auto& halo = grid.halo();
    if (!halo.use_local_storage() || halo.decomp().procs != Vector3I(2, 2, 2)) {
        std::cerr << "Expected local storage on 2x2x2 ranks\n";
        return 1;
    }
    Field3d field;
    grid.allocate_field(field);
    field.setZero();
    const auto index = [&](int i, int j, int k, int d) {
        Vector3I node(i, j, k);
        if (periodic) {
            for (int a = 0; a < 3; ++a) {
                const int n = domain.size()[a] - 2 * GHOST_CELLS - 1;
                node[a] = GHOST_CELLS + (node[a] - GHOST_CELLS + n) % n;
            }
        }
        return domain.vind(node.x(), node.y(), node.z(), d);
    };
    int errors = 0;
    const auto check = [&](const char* op, int i, int j, int k, int d, double expected) {
        const double actual = field(i, j, k, d);
        if (actual != expected && ++errors == 1) {
            std::cerr << "rank " << Mpi::proc_rank() << " periodic=" << periodic << " " << op << " (" << i << "," << j
                      << "," << k << "," << d << ") " << actual << " expected " << expected << '\n';
        }
    };

    // E and B share the copy operation. Check the entire halo including edges and corners.
    visit_box(halo.lo(), halo.hi(),
              [&](int i, int j, int k, int d) { field(i, j, k, d) = 1 + domain.vind(i, j, k, d); });
    grid.exchange_halo(field);
    visit_box(field.storage_begin(), field.storage_end(),
              [&](int i, int j, int k, int d) { check("copy", i, j, k, d, 1 + index(i, j, k, d)); });

    // Independent J reference: sum every contribution into its physical node, including wrap margins.
    std::vector<double> total(3 * domain.total_size(), 0.0);
    int serial = 0;
    visit_box(field.origin(), field.alloc_end(), [&](int i, int j, int k, int d) {
        const double deposit = ++serial + Mpi::proc_rank() * total.size();
        field(i, j, k, d) = deposit;
        total[index(i, j, k, d)] += deposit;
    });
    Mpi::allreduce(total.data(), static_cast<int>(total.size()), Mpi::Op::Sum);
    grid.exchange_add_current(field);
    visit_box(halo.lo(), halo.hi(),
              [&](int i, int j, int k, int d) { check("sum", i, j, k, d, total[index(i, j, k, d)]); });
    return errors;
}

// The particle starts in the last cell before the x cut and travels less than
// one cell to the wall. Its radial tail deposits Jy beyond the third halo layer.
int check_cylinder_tail(double dy, double angle, double radius, double y) {
    Domain domain;
    domain.init(Vector3I(29, 29, 29), Vector3R(1, dy, 1));
    const Vector3R hit(15.94, y * dy, 4.2);
    domain.set_cylinder(hit - radius * Vector3R(std::cos(angle), std::sin(angle), 0), radius);
    const Vector3I cell = domain.storage_cell_index(hit - Vector3R(0.96, 0, 0));
    const Vector3R end = cylinder_absorbed_path_end(domain, hit, 1.5);
    local_fields::LocalFieldGrid grid;
    grid.init(domain, {});
    const Mpi::DomainDecomp& split = grid.halo().decomp();
    if (!grid.halo().use_local_storage() || split.procs.x() < 2) {
        std::cerr << "Expected local storage split along x\n";
        return 1;
    }
    Field3d local;
    grid.allocate_field(local);
    local.setZero();
    Field3d global(domain.size(), 3);
    global.setZero();
    deposit_absorption_tail<ShapeKernel<ShapeType::Quadratic>::weight, 4>(
        hit, end, domain, [&](const Stencil3D<4>& a, const Stencil3D<4>& b, bool) {
            CurrentBuffer<4> reference;
            decompose_esirkepov_current_reference(a, b, 1, dy, 1, reference);
            flush_current_buffer(global, reference, to_storage_index(a.origin));
            if (split.contains(cell.x(), cell.y(), cell.z())) {
                CurrentBuffer<4> buffer;
                buffer.zero();
                decompose_esirkepov_current(a, b, 1, dy, 1, buffer);
                flush_current_buffer(local, buffer, to_storage_index(a.origin));
            }
        });
    grid.exchange_add_current(local);
    double error = 0;
    visit_box(split.local_begin, split.local_end, [&](int i, int j, int k, int d) {
        error = std::max(error, std::abs(local(i, j, k, d) - global(i, j, k, d)));
    });
    if (error > 1.e-12) {
        std::cerr << "Cylinder tail dy=" << dy << " max current error " << error << '\n';
        return 1;
    }
    return 0;
}

int check_restriction(const Domain& domain, bool periodic) {
    FieldBoundaryConditions boundaries({}, {periodic, periodic, periodic});
    EcsimFieldSystem system;
    system.init(domain, 0.1, boundaries);
    Field3d global, local = system.make_zero_field();
    global.resize(domain.size(), 3);
    global.setZero();
    visit_box(system.halo().lo(), system.halo().hi(), [&](int i, int j, int k, int d) {
        global(i, j, k, d) = local(i, j, k, d) = 1 + domain.vind(i, j, k, d);
    });
    const auto a = system.restrict_all(global);
    const auto b = system.restrict_all(local);
    for (int r = 0; r < system.unknowns(); ++r) {
        if (a[r] != 1 + system.storage_index[r] || a[r] != b[r]) {
            std::cerr << "Wrong restriction at row " << r << '\n';
            return 1;
        }
    }
    // Use only free degrees of freedom. The reduced matrix omits fixed columns.
    global.setZero();
    for (int index = 0; index < global.size(); ++index) {
        const int u = system.unknown_index[index];
        if (u >= 0) {
            global[index] = std::sin(0.31 * system.storage_index[u]);
        }
    }
    visit_box(system.halo().lo(), system.halo().hi(),
              [&](int i, int j, int k, int d) { local(i, j, k, d) = global(i, j, k, d); });
    const auto curls = assemble_maxwell_stencils(domain, boundaries);
    const Eigen::VectorXd reference = global.data() + 0.0025 * (curls.curlB * (curls.curlE * global.data()));
    const auto actual = system.apply_IM_local(local);
    for (int r = 0; r < system.local_unknowns(); ++r) {
        const int index = system.storage_index[system.local_begin() + r];
        if (!(std::abs(actual[r] - reference[index]) < 1.e-12)) {
            std::cerr << "Wrong I-M at storage index " << index << " periodic=" << periodic << " actual=" << actual[r]
                      << " expected=" << reference[index] << '\n';
            return 1;
        }
    }
    return 0;
}

struct FormatCounter {
    friend std::ostream& operator<<(std::ostream& os, const FormatCounter& counter) {
        ++(*counter.calls);
        return os;
    }

    int* calls;
};
}   // namespace

int main(int argc, char** argv) {
    Mpi::Session session(&argc, &argv);
    Domain domain;
    domain.init(Vector3I(12, 14, 16), Vector3R(0.7, 1.1, 0.9));
    int errors = check_exchange(domain, false);
    errors += check_exchange(domain, true);
    errors += check_cylinder_tail(1, 0.57, 6.3, 11.1);
    errors += check_cylinder_tail(3, 0.41, 6.8, 11.9);
    errors += check_restriction(domain, false);
    errors += check_restriction(domain, true);
    ParticlesArray species(check::species("electrons"), domain);
    constexpr int64_t count = int64_t{1} << 30;
    species.step_state.boundary[Face::XMIN].lost_count = count;
    species.reduce_step_state();
    if (species.step_state.boundary.at(Face::XMIN).lost_count != count * Mpi::num_procs()) {
        std::cerr << "Boundary count truncated during reduction\n";
        ++errors;
    }

    int format_calls = 0;
    Mpi::cout_master << FormatCounter{&format_calls};
    if (format_calls != (Mpi::is_root() ? 1 : 0)) {
        std::cerr << "cout_master formatted on non-root rank\n";
        ++errors;
    }
    Mpi::allreduce(errors, Mpi::Op::Sum);
    return errors != 0;
}
