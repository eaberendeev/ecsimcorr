#include "external_fieldsE.h"

#include "cosine_field.h"
#include "runtime/profiler.h"

// Локальные хелперы для сложения полей
static void add_uniform_field(Field3d& field, double ex, double ey, double ez) {
    RECORD_TIMER_PARAMS(sizeof(double) * field.data().size(), timer::MeasureUnit::byte);
    const Vector3I b = field.storage_begin();
    const Vector3I e = field.storage_end();
    for (int i = b.x(); i < e.x(); ++i) {
        for (int j = b.y(); j < e.y(); ++j) {
            for (int k = b.z(); k < e.z(); ++k) {
                field(i, j, k, Axis::X) += ex;
                field(i, j, k, Axis::Y) += ey;
                field(i, j, k, Axis::Z) += ez;
            }
        }
    }
}

void ElectricUniformFieldConfig::apply(Field3d& fieldE, const Domain&) const {
    // Однородный вклад добавляется, а не затирается
    add_uniform_field(fieldE, ex, ey, ez);
}

void set_uniformly_charged_cylinder(Field3d& fieldE, const Domain& domain, const double r_cyl, const double value) {
    RECORD_TIMER_PARAMS(sizeof(double) * fieldE.data().size(), timer::MeasureUnit::byte);
    const Vector3I b = fieldE.storage_begin();
    const Vector3I e = fieldE.storage_end();
    const Vector3R center = 0.5 * (domain.geom.box_min + domain.geom.box_max);
    const double center_x = center.x();
    const double center_y = center.y();
    for (int k = b.z(); k < e.z(); k++) {
        for (int i = b.x(); i < e.x(); i++) {
            for (int j = b.y(); j < e.y(); j++) {
                const Vector3R ex_node = domain.storage_node_position(i, j, k, FieldType::ELECTRIC, 0);
                double yy = ex_node.y() - center_y;
                double xx = ex_node.x() - center_x;
                double rr = std::hypot(xx, yy);
                // Er = 0.5*r; r < radius
                // Er = 0.5*radius*radius/r; r > radius
                if (rr == 0 || rr < r_cyl) {
                    fieldE(i, j, k, 0) = 0.5 * value * xx;   // rr * (xx / rr);
                } else {
                    fieldE(i, j, k, 0) = 0.5 * value * r_cyl * r_cyl / rr * (xx / rr);
                }

                const Vector3R ey_node = domain.storage_node_position(i, j, k, FieldType::ELECTRIC, 1);
                xx = ey_node.x() - center_x;
                yy = ey_node.y() - center_y;
                rr = std::hypot(xx, yy);
                if (rr == 0 || rr < r_cyl) {
                    fieldE(i, j, k, 1) = 0.5 * value * yy;   // rr * (yy / rr);
                } else {
                    fieldE(i, j, k, 1) = 0.5 * value * r_cyl * r_cyl / rr * (yy / rr);
                }
            }
        }
    }
}

void ElectricUniformlyChargedCylinderConfig::apply(Field3d& fieldE, const Domain& domain) const {
    RECORD_TIMER;
    // Т.к. set_uniformly_charged_cylinder перезаписывает компоненты,
    // формируем временное поле и потом добавляем
    Field3d tmp = fieldE;   // копия по геометрии
    tmp.setZero();
    set_uniformly_charged_cylinder(tmp, domain, radius, value);
    fieldE += tmp;
}

void ElectricCompositeFieldConfig::apply(Field3d& fieldE, const Domain& domain) const {
    for (auto& p : parts) {
        p->apply(fieldE, domain);
    }
}

void ElectricCosineFieldConfig::apply(Field3d& fieldE, const Domain& domain) const {
    RECORD_TIMER;
    add_cosine_field(fieldE, domain, FieldType::ELECTRIC, amplitude, mode, phase);
}
