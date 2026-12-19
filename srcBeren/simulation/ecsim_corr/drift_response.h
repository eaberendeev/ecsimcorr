#pragma once

#include <algorithm>
#include <array>
#include <map>
#include <vector>

#include "drift_coupling.h"
#include "grid/cell_tiles.h"
#include "simulation/ecsim/field_system.h"

namespace corr_drift {
// Column of h dJ/dE at frozen position and local B, h = dt/2.
// At fixed guide the parallel impulse acts for half a step. The perpendicular
// velocity is E cross B/B^2, with no electron polarization in this model.
inline Vector3R response_column(const Vector3R& B, double h, double charge, double mass, double weight, bool reduced,
                                int column) {
    Vector3R e{};
    e[column] = 1;
    const Vector3R t = (h * charge / mass) * B;
    if (reduced)
        return (weight * h * charge / B.squaredNorm()) * (e.cross(B) + t[column] * B);
    // Full-orbit midpoint velocity from the Boris rotation.
    return (weight * h * h * charge * charge / (mass * (1 + t.squaredNorm()))) * (e + e.cross(t) + t[column] * t);
}

// The infinitesimal Esirkepov path deposits on two edges along the
// current component and three nodes in both transverse directions.
// All particles with the same nearest node share this support.
constexpr int edge_count = 18;
using Weights = std::array<double, edge_count>;
using EdgeIndices = std::array<int, 3 * edge_count>;
using ResponseBlock = std::array<std::array<double, 3 * edge_count>, 3 * edge_count>;

inline Vector3I edge_offset(int component, int index) {
    Vector3I offset;
    offset[component] = index / 9;
    offset[(component + 1) % 3] = index / 3 % 3;
    offset[(component + 2) % 3] = index % 3;
    return offset;
}

inline Weights edge_weights(const Vector3R& x, int component) {
    Weights weights;
    const int y = (component + 1) % 3;
    const int z = (component + 2) % 3;
    for (int i = 0; i < 2; ++i) {
        const double along = Shape(x[component] - i - 0.5);
        for (int j = 0; j < 3; ++j) {
            const double transverse = Shape2(x[y] - j);
            for (int k = 0; k < 3; ++k) weights[9 * i + 3 * j + k] = along * transverse * Shape2(x[z] - k);
        }
    }
    return weights;
}

struct ResponseParticle {
    const Particle* particle;
    const ParticlesArray* species;
    bool reduced;
    size_t previous;
};

inline void add_response_particle(ResponseBlock& block, const ResponseParticle& item, const Domain& domain,
                                  const Guide& guide, double h) {
    const ParticlesArray& sp = *item.species;
    const Vector3R& position = item.particle->coord;
    const Vector3R B = guide.magnetic(position);
    const Vector3R coordinate = domain.to_cell_coordinates(position);
    const Vector3I origin = linear_half_shifted_origin(coordinate, checked_floor_index(coordinate));
    const Vector3R x = coordinate - Vector3R(origin.x(), origin.y(), origin.z());
    std::array<Weights, 3> scatter;
    for (int c = 0; c < 3; ++c) scatter[c] = edge_weights(x, c);
    for (int c = 0; c < 3; ++c) {
        const Weights& gather = scatter[c];
        const Vector3R response = response_column(B, h, sp.charge(), sp.mass(), sp.mpw(), item.reduced, c);
        for (int d = 0; d < 3; ++d) {
            if (response[d] == 0)
                continue;
            for (int i = 0; i < edge_count; ++i) {
                const double factor = scatter[d][i] * response[d];
                double* row = block[d * edge_count + i].data() + c * edge_count;
                for (int j = 0; j < edge_count; ++j) row[j] += factor * gather[j];
            }
        }
    }
}

inline void scatter_response(const ResponseBlock& block, const Vector3I& node, const Domain& domain,
                             EcsimFieldSystem& system) {
    EdgeIndices indices;
    for (int i = 0; i < 3 * edge_count; ++i) {
        const int c = i / edge_count;
        Vector3I n = node - Vector3I::Constant(1) + edge_offset(c, i % edge_count);
        for (int a = 0; a < 3; ++a) n[a] = domain.grid.periodic_node_owner(n[a], a);
        indices[i] = system.unknown_index[domain.vind(n.x(), n.y(), n.z(), c)];
    }
    Operator& L = system.L;
    for (int i = 0; i < 3 * edge_count; ++i) {
        const int row = indices[i];
        const int* begin = L.innerIndexPtr() + L.outerIndexPtr()[row];
        const int* end = L.innerIndexPtr() + L.outerIndexPtr()[row + 1];
        for (int j = 0; j < 3 * edge_count; ++j) {
            if (block[i][j] == 0)
                continue;
            const int* p = std::lower_bound(begin, end, indices[j]);
            assert(p != end && *p == indices[j]);
            L.valuePtr()[p - L.innerIndexPtr()] += block[i][j];
        }
    }
}

inline void assemble_response(EcsimFieldSystem& system, const Species& species,
                              const std::map<std::string, Paths>& paths, const Domain& domain, const Guide& guide,
                              double dt) {
    static_assert(SHAPE_CH == ShapeType::Quadratic);
    Array3D<int8_t> occupied(domain.size());
    // One-based lists per nearest node. Particle storage stays fixed during assembly.
    Array3D<size_t> heads(domain.size());
    std::vector<ResponseParticle> particles;
    size_t count = 0;
    for (const Species::value_type& entry : species)
        if (!entry.second->is_neutral())
            count += entry.second->get_total_num_of_particles();
    particles.reserve(count);
    for (const Species::value_type& entry : species) {
        const ParticlesArray& sp = *entry.second;
        if (sp.is_neutral())
            continue;
        const bool reduced = paths.contains(entry.first);
        for (int cell = 0; cell < sp.size(); ++cell) {
            for (const Particle& p : sp(cell)) {
                const Vector3R x = domain.to_cell_coordinates(p.coord);
                Vector3I node =
                    to_storage_index(linear_half_shifted_origin(x, checked_floor_index(x))) + Vector3I::Constant(1);
                for (int a = 0; a < 3; ++a) node[a] = domain.grid.periodic_node_owner(node[a], a);
                const int index = domain.sind(node.x(), node.y(), node.z());
                particles.push_back({&p, &sp, reduced, heads(index)});
                heads(index) = particles.size();
                occupied(index) = 1;
            }
        }
    }
    system.cover_cells(occupied, ShapeType::Quadratic);
    system.zero_response();
    // Each block writes rows within one node of its center, including periodic joins.
    const CellTiles tiles(domain.size(), domain.num_cells(), 2, omp_get_max_threads());
    std::exception_ptr failure;
#pragma omp parallel
    {
        for (const std::vector<Vector3I>& color : tiles.colors()) {
#pragma omp for schedule(dynamic, 1)
            for (int t = 0; t < std::ssize(color); ++t) {
                try {
                    tiles.for_each_cell(color[t], [&](const Vector3I& node) {
                        size_t index = heads(node.x(), node.y(), node.z());
                        if (!index)
                            return;
                        ResponseBlock block{};
                        while (index) {
                            const ResponseParticle& item = particles[index - 1];
                            add_response_particle(block, item, domain, guide, 0.5 * dt);
                            index = item.previous;
                        }
                        scatter_response(block, node, domain, system);
                    });
                } catch (...) {
#pragma omp critical(corr_response_failure)
                    {
                        if (!failure)
                            failure = std::current_exception();
                    }
                }
            }
        }
    }
    if (failure)
        std::rethrow_exception(failure);
}
}   // namespace corr_drift
