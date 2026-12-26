#pragma once

#include <cmath>

#include "grid/geometry.h"
#include "grid/grid.h"

// Fast world -> cell coordinate converter: multiplies by 1/h when every
// cell size is an exact power of two (bitwise identical to division),
// otherwise divides by h.
struct CellCoordMapper {
    Vector3R h;
    Vector3R inv_h;
    bool exact_inv = false;

    explicit CellCoordMapper(const Vector3R& cell_size) noexcept
        : h(cell_size), inv_h(1.0 / cell_size.x(), 1.0 / cell_size.y(), 1.0 / cell_size.z()) {
        const auto is_pow2 = [](double v) noexcept {
            int exp = 0;
            return v > 0.0 && std::frexp(v, &exp) == 0.5;
        };
        exact_inv = is_pow2(h.x()) && is_pow2(h.y()) && is_pow2(h.z());
    }

    inline void to_cell(double x, double y, double z, double& ux, double& uy, double& uz) const noexcept {
        if (exact_inv) {
            ux = x * inv_h.x();
            uy = y * inv_h.y();
            uz = z * inv_h.z();
        } else {
            ux = x / h.x();
            uy = y / h.y();
            uz = z / h.z();
        }
    }
};

// Couples the physical boundary with its mesh for node membership and wall handling.
// Geometry alone cannot classify a Yee node; Grid alone does not know the physical boundary.
class Domain {
   public:
    Geometry geom;
    Grid grid;

    int node_owner(int index, int axis, bool periodic) const {
        return grid.node_owner(index, axis, periodic);
    }

    Vector3R cell_size() const {
        return grid.cell_size();
    }

    double cell_size(int dim) const {
        return grid.cell_size(dim);
    }

    double cell_size(Axis axis) const {
        return grid.cell_size(axis);
    }

    double cell_volume() const {
        return grid.cell_volume();
    }

    Vector3I num_cells() const {
        return grid.num_cells();
    }

    int num_cells(const int dim) const {
        return grid.num_cells(dim);
    }

    int num_cells(Axis axis) const {
        return grid.num_cells(axis);
    }

    Vector3I size() const {
        return grid.size();
    }

    int size(Axis axis) const {
        return grid.size(axis);
    }

    int total_size() const {
        return grid.total_size();
    }

    inline int pos_vind(int index, int n) const {
        return grid.pos_vind(index, n);
    }

    inline int pos_vind(int index, Axis axis) const {
        return grid.pos_vind(index, axis);
    }

    inline int pos_sind(int index, int n) const {
        return grid.pos_sind(index, n);
    }

    inline int pos_sind(int index, Axis axis) const {
        return grid.pos_sind(index, axis);
    }

    inline int sind(int i, int j, int k) const {
        return grid.sind(i, j, k);
    }

    // index for 3D vector fields
    inline int vind(int i, int j, int k, int d, int nd = 3) const {
        return grid.vind(i, j, k, d, nd);
    }

    Vector3I storage_cell_index(const Vector3R& coord) const {
        return grid.storage_cell_index(coord);
    }

    Vector3R to_cell_coordinates(const Vector3R& world_coord) const {
        return grid.to_cell_coordinates(world_coord);
    }

    // Dimensionless cell coordinates in storage, including the lower ghost layers.
    Vector3R to_storage_cell_coordinates(const Vector3R& coord) const {
        const double ghost = GHOST_CELLS;
        return grid.to_cell_coordinates(coord) + Vector3R(ghost, ghost, ghost);
    }

    // Конструктор
    Domain() = default;

    // Инициализация прямоугольной области и сетки
    void init(const Vector3I& num_cells, const Vector3R& cell_size) {
        grid.init(cell_size, num_cells);
        geom.init(Vector3R(0, 0, 0), Vector3R(num_cells.x() * cell_size.x(), num_cells.y() * cell_size.y(),
                                              num_cells.z() * cell_size.z()));
    }

    // Активация цилиндра
    void set_cylinder(const Vector3R& center, double radius) {
        geom.use_cylinder = true;
        geom.cyl_center = center;
        geom.cyl_radius = radius;
    }

    // Axis of cylindrical coordinates: the cylinder axis, else the box centre.
    Vector3R cylindrical_axis() const {
        return geom.use_cylinder ? geom.cyl_center : 0.5 * (geom.box_min + geom.box_max);
    }

    // Проверка принадлежности точки
    bool contains(const Vector3R& p, double eps = 0.0) const {
        return geom.contains(p, eps);
    }

    bool is_inside_node(int linear_index, FieldType field) const {
        const bool scalar = field == FieldType::DENSITY;
        const int i = scalar ? grid.pos_sind(linear_index, Axis::X) : grid.pos_vind(linear_index, Axis::X);
        const int j = scalar ? grid.pos_sind(linear_index, Axis::Y) : grid.pos_vind(linear_index, Axis::Y);
        const int k = scalar ? grid.pos_sind(linear_index, Axis::Z) : grid.pos_vind(linear_index, Axis::Z);
        const int component = scalar ? 0 : grid.pos_vind(linear_index, Axis::Comp);
        return is_inside_node(i, j, k, field, component);
    }

    // Проверка принадлежности узла поля (с учётом сдвигов Yee)
    bool is_inside_node(int i, int j, int k, FieldType field, int component) const {
        // Получаем координату узла
        Vector3R pos = storage_node_position(i, j, k, field, component);
        const double eps = 1.e-12;
        return contains(pos, eps);
    }

    bool is_inside_node_periodic(int i, int j, int k, FieldType field, int component, bool periodic[3]) const {
        Vector3R pos = storage_node_position(i, j, k, field, component);
        return geom.contains(pos, periodic, 1e-12);
    }

    // Получить позицию узла поля по индексам сетки (с учётом ghost)
    Vector3R storage_node_position(int i, int j, int k, FieldType field, int component) const {
        return grid.storage_node_position(i, j, k, field, component);
    }
};
