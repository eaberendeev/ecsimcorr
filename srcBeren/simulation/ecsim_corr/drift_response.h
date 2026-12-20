#pragma once

#include <omp.h>

#include <algorithm>
#include <array>
#include <map>
#include <stdexcept>
#include <vector>

#include "drift_guide.h"
#include "grid/cell_tiles.h"
#include "particles/particle_array.h"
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
    if (reduced) {
        return (weight * h * charge / B.squaredNorm()) * (e.cross(B) + t[column] * B);
    }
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

inline Weights edge_weights(const Stencil3D<4>& quadratic, const Stencil3D<2>& half, int component) {
    Weights weights;
    const int y = (component + 1) % 3;
    const int z = (component + 2) % 3;
    for (int i = 0; i < 2; ++i) {
        const double along = quadratic_electric_weight<true>(quadratic, half, static_cast<Axis>(component), i);
        for (int j = 0; j < 3; ++j) {
            const double transverse = quadratic_electric_weight<false>(quadratic, half, static_cast<Axis>(y), j);
            for (int k = 0; k < 3; ++k) {
                weights[9 * i + 3 * j + k] =
                    along * transverse * quadratic_electric_weight<false>(quadratic, half, static_cast<Axis>(z), k);
            }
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

// Reusable per-step workspace for drift-kinetic/Boris response assembly.
struct ResponseScratch {
    Array3D<int8_t> occupied;
    Array3D<size_t> heads;
    std::vector<ResponseParticle> particles;
};

inline void add_response_particle(ResponseBlock& block, const ResponseParticle& item, const Domain& domain,
                                  const Guide& guide, double h) {
    const ParticlesArray& sp = *item.species;
    const Vector3R& position = item.particle->coord;
    const Vector3R coordinate = domain.to_cell_coordinates(position);
    const Vector3I cell_origin = checked_floor_index(coordinate);
    const Vector3I origin = linear_half_shifted_origin(coordinate, cell_origin);
    const Stencil3D<2> half = make_linear_stencil_at(coordinate, origin, Vector3R::Constant(0.5));
    Vector3R B;
    if (item.reduced) {
        B = guide.magnetic(position);
    } else {
        const Stencil3D<2> no = make_linear_stencil_at(coordinate, cell_origin);
        B = interpolateB(guide.field(), no, half);
    }
    const Stencil3D<4> quadratic = make_stencil_at<Shape2, 4>(coordinate, deposition_origin(cell_origin));
    std::array<Weights, 3> scatter;
    for (int c = 0; c < 3; ++c) {
        scatter[c] = edge_weights(quadratic, half, c);
    }
    for (int c = 0; c < 3; ++c) {
        const Weights& gather = scatter[c];
        const Vector3R response = response_column(B, h, sp.charge(), sp.mass(), sp.mpw(), item.reduced, c);
        for (int d = 0; d < 3; ++d) {
            if (response[d] == 0.0) {
                continue;
            }
            const Weights& row_weights = scatter[d];
            for (int i = 0; i < edge_count; ++i) {
                const double factor = row_weights[i] * response[d];
                double* row = block[d * edge_count + i].data() + c * edge_count;
#pragma omp simd
                for (int j = 0; j < edge_count; ++j) {
                    row[j] += factor * gather[j];
                }
            }
        }
    }
}

inline void scatter_response(const ResponseBlock& block, const Vector3I& node, const Domain& domain,
                             const std::array<bool, 3>& periodic, EcsimFieldSystem& system) {
    EdgeIndices indices;
    const Vector3I sizes = domain.size();
    for (int i = 0; i < 3 * edge_count; ++i) {
        const int c = i / edge_count;
        Vector3I n = node - Vector3I::Constant(1) + edge_offset(c, i % edge_count);
        bool stored = true;
        for (int a = 0; a < 3; ++a) {
            if (periodic[a]) {
                n[a] = domain.grid.periodic_node_owner(n[a], a);
            }
            stored = stored && n[a] >= 0 && n[a] < sizes[a];
        }
        indices[i] = stored ? system.unknown_index[domain.vind(n.x(), n.y(), n.z(), c)] : -1;
    }
    Operator& L = system.L;
    for (int i = 0; i < 3 * edge_count; ++i) {
        const int row = indices[i];
        if (row < 0) {
            continue;
        }
        const int* begin = L.innerIndexPtr() + L.outerIndexPtr()[row];
        const int* end = L.innerIndexPtr() + L.outerIndexPtr()[row + 1];
        for (int j = 0; j < 3 * edge_count; ++j) {
            const int col = indices[j];
            if (col < 0 || block[i][j] == 0.0) {
                continue;
            }
            const int* p = std::lower_bound(begin, end, col);
            if (p == end || *p != col) {
                throw std::logic_error("Drift response entry outside the fixed sparsity pattern");
            }
            L.valuePtr()[p - L.innerIndexPtr()] += block[i][j];
        }
    }
}

inline void assemble_response(EcsimFieldSystem& system, const Species& species,
                              const std::map<std::string, Paths>& paths, const Domain& domain, const Guide& guide,
                              double dt, ResponseScratch& scratch) {
    RECORD_TIMER;
    static_assert(SHAPE_CH == ShapeType::Quadratic);
    if (scratch.occupied.size() != domain.size()) {
        scratch.occupied.resize(domain.size());
    }
    if (scratch.heads.size() != domain.size()) {
        scratch.heads.resize(domain.size());
    }
    const int cells = scratch.occupied.capacity();
#pragma omp parallel for schedule(static)
    for (int cell = 0; cell < cells; ++cell) {
        scratch.occupied(cell) = 0;
        scratch.heads(cell) = 0;
    }
    size_t count = 0;
    for (const Species::value_type& entry : species) {
        if (!entry.second->is_neutral()) {
            count += entry.second->get_total_num_of_particles();
        }
    }
    scratch.particles.clear();
    scratch.particles.reserve(count);
    const std::array<bool, 3>& periodic = guide.periodic();
    const Vector3I sizes = domain.size();
    for (const Species::value_type& entry : species) {
        const ParticlesArray& sp = *entry.second;
        if (sp.is_neutral()) {
            continue;
        }
        const bool reduced = paths.contains(entry.first);
        for (int cell = 0; cell < sp.size(); ++cell) {
            for (const Particle& p : sp(cell)) {
                const Vector3R x = domain.to_cell_coordinates(p.coord);
                Vector3I node =
                    to_storage_index(linear_half_shifted_origin(x, checked_floor_index(x))) + Vector3I::Constant(1);
                bool inside = true;
                for (int a = 0; a < 3; ++a) {
                    if (periodic[a]) {
                        node[a] = domain.grid.periodic_node_owner(node[a], a);
                    } else {
                        inside = inside && node[a] >= 0 && node[a] < sizes[a];
                    }
                }
                if (!inside) {
                    continue;
                }
                const int index = domain.sind(node.x(), node.y(), node.z());
                scratch.particles.push_back({&p, &sp, reduced, scratch.heads(index)});
                scratch.heads(index) = scratch.particles.size();
                scratch.occupied(index) = 1;
            }
        }
    }
    system.cover_cells(scratch.occupied, ShapeType::Quadratic);
    system.zero_response();
    // Each block writes rows within one node of its center, including periodic joins.
    const CellTiles tiles(domain.size(), domain.num_cells(), 2, omp_get_max_threads());
    std::exception_ptr failure;
#pragma omp parallel
    {
        ResponseBlock block;
        for (const std::vector<Vector3I>& color : tiles.colors()) {
#pragma omp for schedule(dynamic, 1)
            for (int t = 0; t < std::ssize(color); ++t) {
                try {
                    tiles.for_each_cell(color[t], [&](const Vector3I& node) {
                        size_t index = scratch.heads(node.x(), node.y(), node.z());
                        if (!index) {
                            return;
                        }
                        for (std::array<double, 3 * edge_count>& row : block) {
                            row.fill(0.0);
                        }
                        while (index) {
                            const ResponseParticle& item = scratch.particles[index - 1];
                            add_response_particle(block, item, domain, guide, 0.5 * dt);
                            index = item.previous;
                        }
                        scatter_response(block, node, domain, periodic, system);
                    });
                } catch (...) {
#pragma omp critical(corr_response_failure)
                    {
                        if (!failure) {
                            failure = std::current_exception();
                        }
                    }
                }
            }
        }
    }
    if (failure) {
        std::rethrow_exception(failure);
    }
}
}   // namespace corr_drift
