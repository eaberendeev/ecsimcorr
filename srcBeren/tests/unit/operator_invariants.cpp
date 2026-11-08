#include <omp.h>

#include <Eigen/LU>
#include <Eigen/SparseLU>
#include <memory>
#include <numeric>
#include <random>

#include "config/boundary_config.h"
#include "config/field_config.h"
#include "fields/Damping.h"
#include "fields/maxwell_operators.h"
#include "particles/particle_array.h"
#include "simulation/boundary_conditions.h"
#include "simulation/ecsim/field_system.h"
#include "simulation/ecsim/response/response.h"
#include "test_support.h"
#include "utils/sparse.h"
#include "utils/thread_partitioned_matrix.h"

void sparse_sum_and_products_match_eigen() {
    for (int scenario = 0; scenario < 8; ++scenario) {
        const int rows = scenario == 0 ? 0 : 19, cols = 23;
        Operator a(rows, cols), b(rows, cols);
        std::vector<Eigen::Triplet<double>> ta, tb;
        if (scenario > 1)
            for (int r = 0; r < rows; ++r)
                for (int c = 0; c < cols; ++c) {
                    if ((r * 7 + c * 3 + scenario) % 11 == 0)
                        ta.emplace_back(r, c, 0.25 * (r - c));
                    if ((r + c + scenario) % 7 == 0)
                        tb.emplace_back(r, c, -0.25 * (r - c));
                }
        a.setFromTriplets(ta.begin(), ta.end());
        b.setFromTriplets(tb.begin(), tb.end());
        const Operator expected = a + b, actual = parallelSparseSum(a, b);
        if (rows > 0)
            check::near((expected - actual).norm(), 0, 1e-13, "sparse union: empty rows, overlap, cancellation");
        else
            check::require(actual.rows() == 0 && actual.cols() == cols && actual.nonZeros() == 0,
                           "empty sparse matrix shape/portrait changed");
        Field3d x(cols), result(rows);
        for (int i = 0; i < cols; ++i) x[i] = std::cos(i * 0.7);
        spmv(actual, x, result);
        check::near((result.data() - expected * x.data()).norm(), 0, 1e-12, "CSR multiply vs independent Eigen path");
        if (rows > 0) {
            ThreadPartitionedSparseMatrix<double> partitioned(actual);
            spmv(partitioned, x, result);
            check::near((result.data() - expected * x.data()).norm(), 0, 1e-12, "partitioned CSR multiply");
        }
    }
}

void parallel_reductions_match_serial_sums() {
    for (int size : {0, 1, 31, 16383, 32769}) {
        Eigen::VectorXd x(size), y(size);
        long double dot = 0, square = 0;
        for (int i = 0; i < size; ++i) {
            x[i] = std::sin(i * 0.3);
            y[i] = std::cos(i * 0.7);
            dot += static_cast<long double>(x[i]) * y[i];
            square += static_cast<long double>(x[i]) * x[i];
        }
        for (int threads : {1, 2, 4}) {
            omp_set_num_threads(threads);
            check::near(blas::dot(x, y), double(dot), 1e-9, "SIMD/OpenMP dot");
            check::near(blas::squaredNorm(x), double(square), 1e-8, "SIMD/OpenMP norm");
            check::near(blas::normalizedDot(x, y), square ? double(dot / square) : 0, 1e-12,
                        "SIMD/OpenMP normalized dot");
            const auto first = blas::dot(x, y);
            check::near(blas::dot(x, y), first, 0, "fixed-thread reductions must repeat exactly");
        }
    }
    omp_set_num_threads(2);
}

// E=(y,z,x) and the analogous Yee B field have curl=(-1,-1,-1).
// The second check uses an arbitrary field: the discrete identity div(curl)=0
// must hold independently of a particular analytic solution.
void yee_curl_and_divergence_match_known_fields() {
    {
        constexpr int ghost = GHOST_CELLS;
        Domain domain;
        domain.init(Vector3I(6, 6, 6), Vector3R(0.7, 1.1, 0.9));
        const int first = std::max(2, ghost + 1);
        const int end = std::min(domain.size().x() - 2, ghost + domain.num_cells().x() - 1);
        FieldBoundaryConditions bc;
        const int n = 3 * domain.total_size();
        Operator curl_e(n, n), curl_b(n, n), div(domain.total_size(), n);
        auto stencils = assemble_maxwell_stencils(domain, bc);
        curl_e = stencils.curlE;
        curl_b = stencils.curlB;
        div = stencils.divE;
        Field3d e(domain.size(), 3), b(domain.size(), 3);
        for (int i = 0; i < domain.size().x(); ++i)
            for (int j = 0; j < domain.size().y(); ++j)
                for (int k = 0; k < domain.size().z(); ++k)
                    for (int d = 0; d < 3; ++d) {
                        e(i, j, k, d) = domain.storage_node_position(i, j, k, FieldType::ELECTRIC, d)[(d + 1) % 3];
                        b(i, j, k, d) = domain.storage_node_position(i, j, k, FieldType::MAGNETIC, d)[(d + 1) % 3];
                    }
        const Eigen::VectorXd ce = curl_e * e.data(), cb = curl_b * b.data();
        for (int i = first; i < end; ++i)
            for (int j = first; j < end; ++j)
                for (int k = first; k < end; ++k)
                    for (int d = 0; d < 3; ++d) {
                        check::near(ce[domain.vind(i, j, k, d)], -1, 1e-13, "curl E on an affine field");
                        check::near(cb[domain.vind(i, j, k, d)], -1, 1e-13, "curl B on an affine field");
                    }
        std::mt19937 engine(17);
        std::uniform_real_distribution<double> uniform(-1, 1);
        for (int i = 0; i < e.capacity(); ++i) e[i] = uniform(engine);
        const Eigen::VectorXd identity = div * (curl_b * e.data());
        for (int i = first; i < end; ++i)
            for (int j = first; j < end; ++j)
                for (int k = first; k < end; ++k)
                    check::near(identity[domain.sind(i, j, k)], 0, 1e-12, "discrete div(curl B) must vanish");
    }
}

// Compare periodic storage aliases with an independent sum over every raw
// source in the equivalence class. Include periods shorter than a halo band,
// where pairwise folding would reuse already accumulated values.
void periodic_overlap_counts_each_deposit_once() {
    const std::array<Face, 3> faces{Face::XMIN, Face::YMIN, Face::ZMIN};
    constexpr int ghost = GHOST_CELLS;
    for (int period : {1, 2, 3, 7})
        for (int axis = 0; axis < 3; ++axis) {
            Domain domain;
            Vector3I cells(4, 5, 6);
            cells[axis] = period;
            domain.init(cells, Vector3R(0.7, 1.1, 0.9));
            const auto sizes = domain.size();
            PeriodicBoundaryCondition boundary(faces[axis]);
            for (int components : {1, 3}) {
                Field3d field(sizes, components);
                for (int i = 0; i < field.capacity(); ++i) field[i] = 0.2 + std::sin(0.37 * i);
                const Field3d before = field;
                boundary.apply_to_fields(field, components == 1 ? FieldType::DENSITY : FieldType::CURRENT, domain);
                double owner_sum = 0, original_sum = before.data().sum();
                for (int i = 0; i < sizes.x(); ++i)
                    for (int j = 0; j < sizes.y(); ++j)
                        for (int k = 0; k < sizes.z(); ++k) {
                            Vector3I node(i, j, k);
                            const int alias = node[axis];
                            for (int d = 0; d < components; ++d) {
                                long double expected = 0;
                                for (int source = alias % period; source < sizes[axis]; source += period) {
                                    node[axis] = source;
                                    expected += before(node.x(), node.y(), node.z(), d);
                                }
                                check::near(field(i, j, k, d), double(expected), 1e-13,
                                            "periodic density/current aliases sum original deposits once");
                                if (alias >= ghost && alias < ghost + period)
                                    owner_sum += field(i, j, k, d);
                            }
                        }
                check::near(owner_sum, original_sum, 2e-11, "one periodic copy preserves total deposited quantity");
            }
        }
}

// Three short periodic axes meet at halo corners: each deposited contribution
// must still enter exactly one physical copy after all three folds.
void periodic_corner_overlap_preserves_total() {
    Domain domain;
    domain.init(Vector3I(1, 2, 3), Vector3R(0.7, 1.1, 0.9));
    std::vector<std::unique_ptr<FieldBoundaryCondition>> conditions;
    for (Face face : {Face::XMIN, Face::YMIN, Face::ZMIN})
        conditions.push_back(std::make_unique<PeriodicBoundaryCondition>(face));
    FieldBoundaryConditions boundaries(std::move(conditions), {true, true, true});
    Field3d density(domain.size(), 1);
    for (int i = 0; i < density.capacity(); ++i) density[i] = 0.2 + std::sin(0.37 * i);
    const Field3d original = density;
    boundaries.apply_to_fields(density, FieldType::DENSITY, domain);
    const auto active = boundaries.active_range(domain.grid);
    double total = 0;
    for (int i = 0; i < domain.size().x(); ++i)
        for (int j = 0; j < domain.size().y(); ++j)
            for (int k = 0; k < domain.size().z(); ++k) {
                long double expected = 0;
                for (int x = i % 1; x < domain.size().x(); x += 1)
                    for (int y = j % 2; y < domain.size().y(); y += 2)
                        for (int z = k % 3; z < domain.size().z(); z += 3) expected += original(x, y, z, 0);
                check::near(density(i, j, k, 0), double(expected), 1e-13, "periodic corner alias sum");
                if (i >= active.start.x() && i < active.end.x() && j >= active.start.y() && j < active.end.y() &&
                    k >= active.start.z() && k < active.end.z())
                    total += density(i, j, k, 0);
            }
    check::near(total, original.data().sum(), 1e-12, "three-axis periodic overlap conserves one-copy charge");
}

// The response is assembled on field unknowns: every stored image of a node acts
// through its owner. It must equal P^T L P of the response assembled on storage,
// including periods shorter than the particle stencil, where columns join.
void periodic_response_on_unknowns_sums_images() {
    for (int period : {1, 2, 3, 6}) {
        Domain domain;
        domain.init(Vector3I(period, 3, 2), Vector3R(0.7, 1.1, 0.9));
        std::vector<std::unique_ptr<FieldBoundaryCondition>> conditions;
        conditions.push_back(std::make_unique<PeriodicBoundaryCondition>(Face::XMIN));
        conditions.push_back(std::make_unique<PeriodicBoundaryCondition>(Face::YMIN));
        FieldBoundaryConditions boundaries(std::move(conditions), {true, true, false});
        EcsimFieldSystem system;
        system.init(assemble_maxwell_stencils(domain, boundaries), domain, 0.3, boundaries);

        Species species;
        ParticlesArray& sp =
            *species.emplace("beam", std::make_unique<ParticlesArray>(check::species("beam", -1, 2, 1, 4), domain))
                 .first->second;
        std::mt19937 gen(17 + period);
        std::uniform_real_distribution<double> unit(0.0, 1.0);
        for (int p = 0; p < 40; ++p)
            sp.add_particle(Particle(Vector3R(unit(gen) * 0.7 * period, unit(gen) * 3.3, unit(gen) * 1.8),
                                     Vector3R::Constant(0.0)));
        Field3d b(domain.size(), 3);
        for (int i = 0; i < b.capacity(); ++i) b[i] = 0.2 + 0.1 * std::sin(0.37 * i);

        const int n = 3 * domain.total_size();
        std::vector<int> storage(n);
        std::iota(storage.begin(), storage.end(), 0);
        Operator raw = ecsim_response::response_pattern(domain, {false, false, false}, storage, storage);
        const ecsim_response::ResponseLayout raw_layout =
            ecsim_response::response_layout(raw, domain, storage, storage);
        ecsim_response::accumulate_species<ShapeType::Linear>(species, b, domain, 0.3, storage, raw_layout, raw);
        Array3D<int8_t> occupied(domain.size());
        ecsim_response::mark_occupied_cells(sp, occupied);
        check::require(system.cover_cells(occupied), "first particles rebuild the response pattern");
        system.zero_response();
        ecsim_response::accumulate_species<ShapeType::Linear>(species, b, domain, 0.3, system.unknown_index,
                                                              system.response_layout, system.L);

        Eigen::MatrixXd expected = Eigen::MatrixXd::Zero(system.unknowns(), system.unknowns());
        // Fixed components (outside the field domain along z) carry no response.
        for (int row = 0; row < n; ++row)
            for (Operator::InnerIterator it(raw, row); it; ++it)
                if (system.unknown_index[row] >= 0 && system.unknown_index[it.col()] >= 0)
                    expected(system.unknown_index[row], system.unknown_index[it.col()]) += it.value();
        check::require(expected.norm() > 0, "nontrivial periodic response");
        check::near((Eigen::MatrixXd(system.L) - expected).norm(), 0, 1e-14 * expected.norm(),
                    "response on unknowns equals the image sum of the storage response");
    }
}

// The predictor matrix is I-M+L without the response entries no particle reached:
// an entry stays when I-M has it or |L| > LMAT_VALUE_TOLERANCE. Compared with the
// Eigen sum of the two matrices, which have different patterns.
void predictor_matrix_matches_pruned_sum() {
    Domain domain;
    domain.init(Vector3I(6, 5, 4), Vector3R(0.7, 1.1, 0.9));
    FieldBoundaryConditions boundaries;
    EcsimFieldSystem system;
    system.init(assemble_maxwell_stencils(domain, boundaries), domain, 0.3, boundaries);

    // Particles in a corner only: most rows keep the compact I-M row.
    Species species;
    ParticlesArray& sp =
        *species.emplace("beam", std::make_unique<ParticlesArray>(check::species("beam", -1, 2, 1, 4), domain))
             .first->second;
    std::mt19937 gen(5);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    for (int p = 0; p < 30; ++p)
        sp.add_particle(Particle(Vector3R(1.0 + unit(gen), 1.5 + unit(gen), 1.0 + unit(gen)), Vector3R::Zero()));
    Field3d b(domain.size(), 3);
    for (int i = 0; i < b.capacity(); ++i) b[i] = 0.2 + 0.1 * std::sin(0.37 * i);
    Array3D<int8_t> occupied(domain.size());
    ecsim_response::mark_occupied_cells(sp, occupied);
    system.cover_cells(occupied);
    system.zero_response();
    ecsim_response::accumulate_species<ShapeType::Linear>(species, b, domain, 0.3, system.unknown_index,
                                                          system.response_layout, system.L);

    const Operator sum = system.IM + system.L;
    std::vector<Trip> trips;
    for (int row = 0; row < sum.rows(); ++row)
        for (Operator::InnerIterator it(sum, row); it; ++it)
            if (system.IM.coeff(row, it.col()) != 0.0 || std::abs(system.L.coeff(row, it.col())) > LMAT_VALUE_TOLERANCE)
                trips.emplace_back(row, it.col(), it.value());
    Operator expected(sum.rows(), sum.cols());
    expected.setFromTriplets(trips.begin(), trips.end());
    expected.makeCompressed();

    const Operator& actual = system.predictor_matrix();
    check::require(std::ssize(trips) < sum.nonZeros(), "some pattern entries are dropped");
    check::equal(actual.nonZeros(), expected.nonZeros(), "kept entries");
    for (int row = 0; row <= actual.rows(); ++row)
        check::equal(actual.outerIndexPtr()[row], expected.outerIndexPtr()[row], "row starts");
    for (int p = 0; p < actual.nonZeros(); ++p) {
        check::equal(actual.innerIndexPtr()[p], expected.innerIndexPtr()[p], "columns");
        check::near(actual.valuePtr()[p], expected.valuePtr()[p], 0, "values");
    }
}

// Assemble the response of particles in a box of cells on the covered pattern and
// on the full one; both must agree. Returns whether cover_cells() rebuilt.
static bool covered_response_matches_full(EcsimFieldSystem& system, const Domain& domain, const Vector3R& lo,
                                          const Vector3R& hi, unsigned seed) {
    Species species;
    ParticlesArray& sp =
        *species.emplace("beam", std::make_unique<ParticlesArray>(check::species("beam", -1, 2, 1, 4), domain))
             .first->second;
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    for (int p = 0; p < 60; ++p)
        sp.add_particle(
            Particle(Vector3R(lo.x() + (hi.x() - lo.x()) * unit(gen), lo.y() + (hi.y() - lo.y()) * unit(gen),
                              lo.z() + (hi.z() - lo.z()) * unit(gen)),
                     Vector3R::Constant(0.1)));
    Field3d b(domain.size(), 3);
    for (int i = 0; i < b.capacity(); ++i) b[i] = 0.2 + 0.1 * std::sin(0.37 * i);

    Array3D<int8_t> occupied(domain.size());
    ecsim_response::mark_occupied_cells(sp, occupied);
    const bool rebuilt = system.cover_cells(occupied);
    system.zero_response();
    ecsim_response::accumulate_species<ShapeType::Linear>(species, b, domain, 0.3, system.unknown_index,
                                                          system.response_layout, system.L);

    Operator full =
        ecsim_response::response_pattern(domain, {false, false, false}, system.unknown_index, system.storage_index);
    const ecsim_response::ResponseLayout full_layout =
        ecsim_response::response_layout(full, domain, system.unknown_index, system.storage_index);
    ecsim_response::accumulate_species<ShapeType::Linear>(species, b, domain, 0.3, system.unknown_index, full_layout,
                                                          full);
    check::require(system.L.nonZeros() < full.nonZeros(), "the covered pattern is smaller than the full one");
    const double scale = Eigen::MatrixXd(full).norm();
    check::require(scale > 0, "nontrivial response");
    check::near((Eigen::MatrixXd(system.L) - Eigen::MatrixXd(full)).norm(), 0, 1e-14 * scale,
                "response on the covered pattern equals the full-pattern response");
    return rebuilt;
}

// L gets response rows only near the occupied cells, rebuilt when particles leave
// the covered region and kept while they stay in it.
void response_pattern_follows_occupied_cells() {
    Domain domain;
    domain.init(Vector3I(14, 12, 10), Vector3R(0.7, 1.1, 0.9));
    FieldBoundaryConditions boundaries;
    EcsimFieldSystem system;
    system.init(assemble_maxwell_stencils(domain, boundaries), domain, 0.3, boundaries);
    check::equal(system.L.nonZeros(), system.IM.nonZeros(), "no covered cell: L has the pattern of I-M");

    const Vector3R corner_lo(0.7, 1.1, 0.9), corner_hi(2.1, 3.3, 2.7);
    check::require(covered_response_matches_full(system, domain, corner_lo, corner_hi, 3), "first cover rebuilds");
    check::require(!covered_response_matches_full(system, domain, corner_lo, corner_hi, 4),
                   "particles inside the covered cells keep the pattern");
    check::require(covered_response_matches_full(system, domain, Vector3R(6.3, 8.8, 5.4), Vector3R(8.4, 11.0, 7.2), 5),
                   "particles outside the covered cells rebuild the pattern");

    // Most of the box occupied: the cover takes the whole box, whose pattern is the
    // full one united with I-M, and no later occupancy rebuilds it.
    Array3D<int8_t> occupied(domain.size());
    std::fill(occupied.data().begin(), occupied.data().end(), 1);
    occupied(0) = 0;
    check::require(system.cover_cells(occupied), "a large plasma rebuilds the pattern");
    const Operator full = ecsim_response::response_pattern(domain, {false, false, false}, system.unknown_index,
                                                           system.storage_index, {}, &system.IM);
    check::equal(system.L.nonZeros(), full.nonZeros(), "a large plasma gets the full pattern");
    occupied(0) = 1;
    check::require(!system.cover_cells(occupied), "the full pattern is never rebuilt");
}

void small_periodic_response() {
    for (int axis = 0; axis < 3; ++axis)
        for (int cells : {1, 2})
            for (const int ghost : {GHOST_CELLS}) {
                Domain domain;
                Vector3I count(6, 7, 8);
                count[axis] = cells;
                domain.init(count, {0.7, 1.1, 0.9});
                BoundaryConditionHandler bc = boundary_conditions_from_config(
                    {{"Boundary_conditions",
                      nlohmann::json::parse(
                          R"([{"periodic":{"face":"XMIN"}},{"periodic":{"face":"YMIN"}},{"periodic":{"face":"ZMIN"}}])")}},
                    domain);
                Field3d raw(domain.size(), 3), field(domain.size(), 3);
                raw.setZero();
                std::vector<std::pair<int, double>> weights;
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                        for (int k = 0; k < 3; ++k)
                            for (int c = 0; c < 3; ++c) {
                                const int row = domain.vind(ghost - 1 + i, ghost - 1 + j, ghost - 1 + k, c);
                                const double weight = (1 + c) * (1 + i) * (2 + j) * (3 + k) / 1000.0;
                                raw[row] = weight;
                                weights.emplace_back(row, weight);
                            }
                // Independent periodic extension and expected raw particle gather.
                for (int i = 0; i < domain.size().x(); ++i)
                    for (int j = 0; j < domain.size().y(); ++j)
                        for (int k = 0; k < domain.size().z(); ++k) {
                            const int ix = ((i - ghost) % count.x() + count.x()) % count.x();
                            const int iy = ((j - ghost) % count.y() + count.y()) % count.y();
                            const int iz = ((k - ghost) % count.z() + count.z()) % count.z();
                            for (int c = 0; c < 3; ++c)
                                field(i, j, k, c) = std::sin(0.3 * ix + 0.7 * iy - 0.2 * iz + c);
                        }
                double gather = 0;
                for (const auto& [row, weight] : weights) gather += weight * field[row];
                std::vector<Trip> entries;
                for (const auto& [row, a] : weights)
                    for (const auto& [col, b] : weights) entries.emplace_back(row, col, a * b);
                Operator response(field.capacity(), field.capacity());
                response.setFromTriplets(entries.begin(), entries.end());
                Field3d current = raw;
                bc.apply_to_fields(current, FieldType::CURRENT, domain);
                bc.apply_to_operator(response, domain);
                const Field3d result = response * field;
                check::near((result - gather * current).norm(), 0, 2e-12,
                            "periodic response equals scatter(gather(E)) with overlapping ghost layers");
                const auto range = bc.active_range(domain.grid);
                check::near(dot_product_sum(field, result, range), gather * gather, 2e-12,
                            "periodic matrix preserves physical particle response work");
                check::near(dot_product_sum(field, current, range), gather, 2e-13,
                            "each raw ghost deposit contributes once to physical current work");
            }
}

void damping_accounts_for_removed_field_energy() {
    Domain domain;
    domain.init(Vector3I(6, 6, 6), Vector3R(1, 1, 1));
    for (const std::string type : {"Rectangle", "CircleXY"}) {
        Field3d e(domain.size(), 3), b(domain.size(), 3);
        e.data().setConstant(0.7);
        b.data().setConstant(-0.3);
        const double before = 0.5 * (e.squaredNorm() + b.squaredNorm());
        nlohmann::json cfg = {{"DampingType", type},
                              {"DampingCoeff", 0.8},
                              {"DampCellsX_glob", {2, 1}},
                              {"DampCellsY_glob", {1, 2}},
                              {"DampCellsZ_glob", {2, 2}}};
        const double removed = damping_fields(e, b, domain, damping_parameters_from_config(cfg));
        check::near(removed, before - 0.5 * (e.squaredNorm() + b.squaredNorm()), 1e-10,
                    "damping must account for all removed energy");
        check::require(removed > 0, "nonempty damping layer did nothing");
    }
}

// An affine E has curl=(-1,-1,-1), so Faraday increases each B component
// by dt when both electric endpoints are equal. A constant E cannot change B.
void faraday_uses_both_electric_endpoints() {
    Domain domain;
    domain.init(Vector3I(4, 5, 6), Vector3R(0.7, 1.1, 0.9));
    FieldBoundaryConditions boundaries;
    MaxwellOperators maxwell;
    maxwell.init(assemble_maxwell_stencils(domain, boundaries));
    Field3d E(domain.size(), 3), En(domain.size(), 3), B(domain.size(), 3), Bn(domain.size(), 3);
    B.data().setConstant(0.3);
    for (int i = 0; i < domain.size().x(); ++i)
        for (int j = 0; j < domain.size().y(); ++j)
            for (int k = 0; k < domain.size().z(); ++k)
                for (int d = 0; d < 3; ++d) {
                    E(i, j, k, d) = domain.storage_node_position(i, j, k, FieldType::ELECTRIC, d)[(d + 1) % 3];
                }
    // Distinct endpoints detect using E or En alone in place of their average.
    En = 3.0 * E;
    maxwell.advance_magnetic_field(Bn, B, E, En, 0.2);
    for (int i = GHOST_CELLS + 1; i < domain.size().x() - GHOST_CELLS - 1; ++i)
        for (int j = GHOST_CELLS + 1; j < domain.size().y() - GHOST_CELLS - 1; ++j)
            for (int k = GHOST_CELLS + 1; k < domain.size().z() - GHOST_CELLS - 1; ++k)
                for (int d = 0; d < 3; ++d)
                    check::near(Bn(i, j, k, d), 0.7, 1e-13, "Faraday sign, dt and endpoint average");
    E.data().setConstant(0.6);
    En = E;
    maxwell.advance_magnetic_field(Bn, B, E, En, 0.2);
    check::near((Bn - B).norm(), 0, 1e-13, "constant E leaves B unchanged");
}

void field_system_rebuilds_for_changed_timestep() {
    Domain domain;
    domain.init(Vector3I(3, 4, 5), Vector3R(0.7, 1.1, 0.9));
    FieldBoundaryConditions boundaries;
    auto stencils = assemble_maxwell_stencils(domain, boundaries);
    EcsimFieldSystem system;
    system.init(stencils, domain, 0.1, boundaries);
    const Operator first_M = system.M;
    system.L.setIdentity();
    system.init(stencils, domain, 0.2, boundaries);
    check::require(first_M.norm() > 0, "nontrivial Maxwell operator required");
    check::near((system.M - 4.0 * first_M).norm(), 0, 1e-13, "Maxwell combination scales as dt squared");
    // On the unknowns, without prescribed rows: IM = I - M restricted to the unknown rows and columns.
    Eigen::MatrixXd expected = -Eigen::MatrixXd(system.M)(system.storage_index, system.storage_index);
    expected.diagonal().array() += 1.0;
    check::near((Eigen::MatrixXd(system.IM) - expected).norm(), 0, 1e-13, "unconstrained IM=I-M");
    check::near(system.L.norm(), 0, 0, "reinitialization clears the previous plasma response");
}

int main() {
    return check::run([] {
        check::scenario("Sparse matrix sum and products agree with independent Eigen operations",
                        sparse_sum_and_products_match_eigen);
        check::scenario("Parallel scalar products agree with long-double serial sums",
                        parallel_reductions_match_serial_sums);
        check::scenario("Yee curl reproduces an affine field and div(curl B)=0",
                        yee_curl_and_divergence_match_known_fields);
        check::scenario("Faraday uses the mean electric field with the correct sign and dt",
                        faraday_uses_both_electric_endpoints);
        check::scenario("Scheme matrices rebuild with dt squared and clear the plasma response",
                        field_system_rebuilds_for_changed_timestep);
        check::scenario("Periodic density/current preserve alias sums for the configured halo and short periods",
                        periodic_overlap_counts_each_deposit_once);
        check::scenario("Three short periodic axes preserve charge and all halo-corner aliases",
                        periodic_corner_overlap_preserves_total);
        check::scenario("Response on field unknowns sums periodic images, also for short periods",
                        periodic_response_on_unknowns_sums_images);
        check::scenario("Predictor matrix is I-M+L without unreached response entries",
                        predictor_matrix_matches_pruned_sum);
        check::scenario("Response rows follow the occupied cells and rebuild only when particles leave them",
                        response_pattern_follows_occupied_cells);
        check::scenario("Damping reports the actual decrease of E/B energy", damping_accounts_for_removed_field_energy);
        check::scenario("Periodic response matches scatter(gather(E)) on thin periodic grids",
                        small_periodic_response);
    });
}
