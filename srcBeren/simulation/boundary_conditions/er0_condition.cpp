#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include "runtime/profiler.h"
#include "simulation/boundary_conditions.h"

// Signed radial field in normalized units: integral Er dr = -potential_drop.
double Er0Condition::radial_field(double radius) const {
    if (profile_ == Er0Profile::Step)
        return radius >= inner_radius_ && radius <= inner_radius_ + width_ ? -potential_drop_ / width_ : 0.0;
    if (profile_ == Er0Profile::Plateau) {
        // Flat Er = -drop/r0 on [width, r0] with cosine ramps of length width at r = 0 and r = r0;
        // the ramps integrate to width/2 each, so the full drop is kept.
        if (radius <= 0.0 || radius >= r0_ + width_)
            return 0.0;
        const double plateau = -potential_drop_ / r0_;
        if (radius < width_)
            return 0.5 * plateau * (1.0 + std::cos(std::numbers::pi * (radius - width_) / width_));
        if (radius <= r0_)
            return plateau;
        return 0.5 * plateau * (1.0 + std::cos(std::numbers::pi * (radius - r0_) / width_));
    }
    if (profile_ == Er0Profile::Reversed) {
        // Two cosine rings of width each, touching at r0: the inner one carries
        // -drop, the outer +drop, so Er changes sign at r0 and the core sits at
        // the wall potential; the extremum of the potential is at r0.
        const double inner = radius - (r0_ - 0.5 * width_);
        const double outer = radius - (r0_ + 0.5 * width_);
        const double ring = -potential_drop_ / width_;
        if (std::abs(inner) < 0.5 * width_)
            return -ring * (1.0 + std::cos(2.0 * std::numbers::pi * inner / width_));
        if (std::abs(outer) < 0.5 * width_)
            return ring * (1.0 + std::cos(2.0 * std::numbers::pi * outer / width_));
        return 0.0;
    }
    const double offset = radius - r0_;
    if (std::abs(offset) >= 0.5 * width_)
        return 0.0;
    return -potential_drop_ / width_ * (1.0 + std::cos(2.0 * std::numbers::pi * offset / width_));
}

namespace {

// Integral of (1 + cos(2 pi (s - centre) / width)) over [from, to] clipped to the ring |s - centre| < width / 2.
double cosine_ring_integral(double from, double to, double centre, double width) {
    const double a = std::max(from, centre - 0.5 * width);
    const double b = std::min(to, centre + 0.5 * width);
    if (b <= a)
        return 0.0;
    const double k = 2.0 * std::numbers::pi / width;
    return b - a + (std::sin(k * (b - centre)) - std::sin(k * (a - centre))) / k;
}

double clipped_length(double from, double to, double lo, double hi) {
    return std::max(0.0, std::min(to, hi) - std::max(from, lo));
}

}  // namespace

// Integral of radial_field from radius to infinity, so Er = -d(potential)/dr and the wall sits at zero.
double Er0Condition::potential(double radius) const {
    const double inf = std::numeric_limits<double>::infinity();
    if (profile_ == Er0Profile::Step)
        return -potential_drop_ / width_ * clipped_length(radius, inf, inner_radius_, inner_radius_ + width_);
    if (profile_ == Er0Profile::Plateau) {
        // The ramps are halves of cosine rings of width 2 * width centred at width and r0.
        const double plateau = -potential_drop_ / r0_;
        const double from = std::max(radius, 0.0);
        return plateau * (0.5 * cosine_ring_integral(from, width_, width_, 2.0 * width_) +
                          clipped_length(from, inf, width_, r0_) +
                          0.5 * cosine_ring_integral(std::max(from, r0_), inf, r0_, 2.0 * width_));
    }
    if (profile_ == Er0Profile::Reversed) {
        const double ring = -potential_drop_ / width_;
        return ring * (cosine_ring_integral(radius, inf, r0_ + 0.5 * width_, width_) -
                       cosine_ring_integral(radius, inf, r0_ - 0.5 * width_, width_));
    }
    return -potential_drop_ / width_ * cosine_ring_integral(radius, inf, r0_, width_);
}

void Er0Condition::collect_entries(std::vector<ElectricDirichletEntry>& out, const Domain& domain) const {
    RECORD_TIMER;

    if (entriesReady_) {
        out.insert(out.end(), entries_.begin(), entries_.end());
        return;
    }

    std::vector<ElectricDirichletEntry> built;

    const Vector3I size = domain.size();
    const double dx = domain.cell_size().x();
    const double dy = domain.cell_size().y();
    const double center_x = 0.5 * domain.num_cells().x() * dx;
    const double center_y = 0.5 * domain.num_cells().y() * dy;

    const double eps = -gap_ + eps_;
    // Кольцо задаётся только на самом граничном слое (k=ghost для ZMIN /
    // k=size_z-ghost-1 для ZMAX), остальные DOF открытого слоя получают 0.
    const int ghost = GHOST_CELLS;
    const int k_face = (face_ == Face::ZMIN) ? ghost : size.z() - ghost - 1;

    for (int i = 0; i < size.x(); ++i) {
        for (int j = 0; j < size.y(); ++j) {
            for (int k = 0; k < size.z(); ++k) {
                for (int d = 0; d < 3; ++d) {
                    const Vector3R pos = domain.storage_node_position(i, j, k, FieldType::ELECTRIC, d);
                    // Только DOF открытого слоя этой грани.
                    if (!domain.geom.is_outside_face(face_, pos, eps))
                        continue;
                    // Уважаем остальные грани (цилиндр, боковые стенки).
                    if (!domain.geom.contains_ignoring_face(face_, pos, 0.0))
                        continue;

                    double value = 0.0;
                    // Ex/Ey are the discrete gradient of the node potential, so the
                    // prescribed in-plane field has zero discrete curl and drives no Bz.
                    if (d < 2 && k == k_face && width_ > 0.0) {
                        const double h = (d == 0) ? dx : dy;
                        const double xx = pos.x() - center_x;
                        const double yy = pos.y() - center_y;
                        const double half_x = (d == 0) ? 0.5 * h : 0.0;
                        const double half_y = (d == 1) ? 0.5 * h : 0.0;
                        value = -(potential(std::hypot(xx + half_x, yy + half_y)) -
                                  potential(std::hypot(xx - half_x, yy - half_y))) /
                                h;
                    }
                    built.push_back({domain.vind(i, j, k, d), value});
                }
            }
        }
    }

    entries_ = built;
    entriesReady_ = true;
    out.insert(out.end(), entries_.begin(), entries_.end());
}

void Er0Condition::init_electric_field(Field3d& fieldE, const Domain& domain) const {
    RECORD_TIMER;

    if (face_ != Face::ZMIN && face_ != Face::ZMAX)
        return;
    if (width_ <= 0.0)
        return;

    std::vector<ElectricDirichletEntry> entries;
    collect_entries(entries, domain);

    // Пишем только ненулевые (кольцевые) значения; слой не зануляем.
    for (const auto& e : entries) {
        if (e.value == 0.0)
            continue;
        const auto [i, j, k, d] = domain.grid.pos_vind_range(e.row);
        fieldE(i, j, k, d) = e.value;
    }
}

void Er0Condition::apply_to_operator(Operator& mat, const Domain& domain, const std::vector<int>& storage_index) {
    RECORD_TIMER;

    if (mode_ != Er0Mode::Solve) {
        OpenBoundaryCondition::apply_to_operator(mat, domain, storage_index);
        return;
    }

    mat.makeCompressed();
    double* values = mat.valuePtr();
    const int* outer = mat.outerIndexPtr();
    const int rows = mat.rows();

    // В solv-режиме зануляем ТОЛЬКО строки открытого слоя er0-грани.
    // Столбцы не трогаем: свободные уравнения должны сохранять отклик тока
    // на предписанное граничное поле.
#pragma omp parallel for schedule(dynamic, 1024)
    for (int row = 0; row < rows; ++row) {
        const auto [i, j, k, d] = domain.grid.pos_vind_range(storage_index[row]);
        const Vector3R pos = domain.storage_node_position(i, j, k, FieldType::ELECTRIC, d);
        if (domain.geom.is_outside_face(face_, pos, -gap_ + eps_)) {
            for (int p = outer[row]; p < outer[row + 1]; ++p) values[p] = 0.0;
        }
    }
}
