#include <algorithm>
#include <cmath>
#include <numbers>
#include <random>

#include "particle_array.h"
#include "particle_boundaries.h"
#include "particle_sources.h"
#include "runtime/mpi_comm.h"
#include "runtime/profiler.h"

SecondaryEmissionModel::SecondaryEmissionModel(Face face, const std::string& product_species,
                                               const std::vector<EmissionSourceRule>& rules, bool from_wall)
    : face_(face),
      product_(product_species),
      rules_(rules),
      eng_(17u + 0x9e3779b9u * static_cast<unsigned>(Mpi::proc_rank())),
      from_wall_(from_wall) {
    // CYLINDER поддерживается: параметры цилиндра (центр и радиус) доступны
    // через domain.geom в момент вызова emit().
}

ParticlesArray* SecondaryEmissionModel::find_product(
    std::unordered_map<std::string, std::unique_ptr<ParticlesArray>>& all_species) const {
    auto it = all_species.find(product_);
    if (it == all_species.end()) {
        return nullptr;
    }
    return it->second.get();
}

Vector3R SecondaryEmissionModel::reflect_inward(const Vector3R& coord, const Domain& domain) const {
    // Препусловие: coord СНАРУЖИ домена (вызывается только для частиц,
    // поглощённых на грани face_). Зеркалирование относительно грани
    // возвращает точку внутрь домена.
    const Vector3R& box_min = domain.geom.box_min;
    const Vector3R& box_max = domain.geom.box_max;
    Vector3R res = coord;
    switch (face_) {
        case Face::XMIN:
            res.x() = 2.0 * box_min.x() - coord.x();
            break;
        case Face::XMAX:
            res.x() = 2.0 * box_max.x() - coord.x();
            break;
        case Face::YMIN:
            res.y() = 2.0 * box_min.y() - coord.y();
            break;
        case Face::YMAX:
            res.y() = 2.0 * box_max.y() - coord.y();
            break;
        case Face::ZMIN:
            res.z() = 2.0 * box_min.z() - coord.z();
            break;
        case Face::ZMAX:
            res.z() = 2.0 * box_max.z() - coord.z();
            break;
        case Face::CYLINDER: {
            // Geometry is validated once when the boundary is configured.
            assert(domain.geom.use_cylinder);
            const Vector3R& c = domain.geom.cyl_center;
            const Vector3R r(coord.x() - c.x(), coord.y() - c.y(), 0.0);
            const double R = r.norm();
            if (R <= 0.0) {
                return coord;
            }
            const double scale = (2.0 * domain.geom.cyl_radius - R) / R;
            res.x() = c.x() + r.x() * scale;
            res.y() = c.y() + r.y() * scale;
            break;
        }
        default:
            break;
    }
    return res;
}

Vector3R SecondaryEmissionModel::wall_crossing(const Particle& src, const Domain& domain) const {
    // Back along the last straight drift to the face, kept a rounding step inside the domain.
    // The box is [box_min, box_max) (Geometry::contains): box_min is inside, box_max is not.
    const Vector3R& box_min = domain.geom.box_min;
    const Vector3R& box_max = domain.geom.box_max;
    if (face_ == Face::CYLINDER) {
        const Vector3R& c = domain.geom.cyl_center;
        const double radius = domain.geom.cyl_radius * (1.0 - 1e-12);
        const Vector3R r(src.coord.x() - c.x(), src.coord.y() - c.y(), 0.0);
        const Vector3R v(src.velocity.x(), src.velocity.y(), 0.0);
        // |r - v t| = radius: the smaller root is where the drift left the cylinder.
        const double a = v.dot(v);
        const double half_b = r.dot(v);
        const double discriminant = half_b * half_b - a * (r.dot(r) - radius * radius);
        if (a > 0.0 && discriminant >= 0.0) {
            const double t = (half_b - std::sqrt(discriminant)) / a;
            if (t >= 0.0) {
                Vector3R res = src.coord - src.velocity * t;
                res.z() = std::clamp(res.z(), box_min.z(), std::nextafter(box_max.z(), box_min.z()));
                return res;
            }
        }
        // No straight drift back to the wall: the nearest wall point.
        const double R = r.norm();
        if (R <= 0.0) {
            return src.coord;
        }
        const double scale = radius / R;
        return Vector3R(c.x() + r.x() * scale, c.y() + r.y() * scale, src.coord.z());
    }
    const int axis = (face_ == Face::XMIN || face_ == Face::XMAX)   ? 0
                     : (face_ == Face::YMIN || face_ == Face::YMAX) ? 1
                                                                    : 2;
    const bool lower = face_ == Face::XMIN || face_ == Face::YMIN || face_ == Face::ZMIN;
    const double plane = lower ? box_min[axis] : box_max[axis];
    const double inside = lower ? plane : std::nextafter(plane, box_min[axis]);
    Vector3R res = src.coord;
    const double vn = src.velocity[axis];
    if (vn != 0.0) {
        res -= src.velocity * ((src.coord[axis] - plane) / vn);
    }
    for (int d = 0; d < 3; ++d) {
        res[d] = std::clamp(res[d], box_min[d], std::nextafter(box_max[d], box_min[d]));
    }
    res[axis] = inside;
    return res;
}

Vector3R SecondaryEmissionModel::inward_normal(const Vector3R& coord, const Domain& domain) const {
    switch (face_) {
        case Face::XMIN:
            return Vector3R(1, 0, 0);
        case Face::XMAX:
            return Vector3R(-1, 0, 0);
        case Face::YMIN:
            return Vector3R(0, 1, 0);
        case Face::YMAX:
            return Vector3R(0, -1, 0);
        case Face::ZMIN:
            return Vector3R(0, 0, 1);
        case Face::ZMAX:
            return Vector3R(0, 0, -1);
        case Face::CYLINDER: {
            // Geometry is validated once when the boundary is configured.
            assert(domain.geom.use_cylinder);
            const Vector3R& c = domain.geom.cyl_center;
            const Vector3R r(coord.x() - c.x(), coord.y() - c.y(), 0.0);
            const double R = r.norm();
            if (R <= 0.0) {
                return Vector3R(1, 0, 0);
            }
            return Vector3R(-r.x() / R, -r.y() / R, 0.0);   // единичная нормаль внутрь домена
        }
        default:
            return Vector3R(1, 0, 0);
    }
}

void SecondaryEmissionModel::emit(const Particle& src, ParticlesArray& src_species,
                                  std::unordered_map<std::string, std::unique_ptr<ParticlesArray>>& all_species,
                                  BoundaryEmitter& emitter, const Domain& domain) {
    assert(std::isfinite(src.coord.x()) && std::isfinite(src.coord.y()) && std::isfinite(src.coord.z()) &&
           std::isfinite(src.velocity.x()) && std::isfinite(src.velocity.y()) && std::isfinite(src.velocity.z()));
    // validate_emissions() resolves product species before the simulation loop.
    ParticlesArray* product_species = find_product(all_species);
    assert(product_species != nullptr);
    const double mpw_dst = product_species->mpw();
    const double mass_dst = product_species->mass();

    // Кинетическая энергия налетевшей частицы в кэВ (без веса макрочастицы):
    // v нормирована на c, mass в массах электрона, MC2 = 511 кэВ.
    const double e_inc_kev = 0.5 * src_species.mass() * src.velocity.dot(src.velocity) * SGS::MC2;

    std::uniform_real_distribution<double> uniform01(0.0, 1.0);
    std::uniform_real_distribution<double> uniform_phi(0.0, 2.0 * std::numbers::pi);

    // Ламбертовское (косинусное) распределение направлений вокруг нормали n
    // внутрь домена: cosθ = sqrt(u1), φ = 2π·u2.
    const auto sample_lambertian = [&](const Vector3R& n, double speed) -> Vector3R {
        Vector3R t1;
        if (std::abs(n.x()) < 0.9) {
            t1 = Vector3R(1, 0, 0).cross(n);
        } else {
            t1 = Vector3R(0, 1, 0).cross(n);
        }
        t1 = t1.normalized();
        const Vector3R t2 = n.cross(t1);

        const double cos_theta = std::sqrt(uniform01(eng_));
        const double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);
        const double phi = uniform_phi(eng_);
        const Vector3R dir = cos_theta * n + sin_theta * (std::cos(phi) * t1 + std::sin(phi) * t2);
        return speed * dir;
    };

    for (const auto& rule : rules_) {
        if (rule.species != src_species.name()) {
            continue;
        }

        // Эффективный yield с учётом энергии налетевшей частицы.
        double yield = rule.yield;
        if (rule.yield_model == EmissionSourceRule::YieldModel::Vaughan) {
            if (e_inc_kev < rule.threshold_kev) {
                yield = 0.0;
            } else {
                const double w = e_inc_kev / rule.energy_max_kev;
                const double k = (w <= 1.0) ? 0.62 : 0.25;   // Vaughan, IEEE TED 36(9), 1989
                yield = rule.delta_max * std::pow(w * std::exp(1.0 - w), k);
            }
        } else if (rule.yield_model == EmissionSourceRule::YieldModel::Threshold) {
            yield = (e_inc_kev >= rule.threshold_kev) ? rule.yield : 0.0;
        }
        const double expected_macro = yield * (src_species.mpw() / mpw_dst);
        int n = static_cast<int>(std::floor(expected_macro));
        if (uniform01(eng_) < (expected_macro - static_cast<double>(n))) {
            n += 1;
        }

        for (int i_p = 0; i_p < n; ++i_p) {
            const Vector3R coord = from_wall_ ? wall_crossing(src, domain) : reflect_inward(src.coord, domain);
            const Vector3R nrm = inward_normal(coord, domain);
            Vector3R v;
            switch (rule.energy_type) {
                case EmissionSourceRule::EnergyType::Fixed: {
                    const double speed = convert_kev_to_velocity(rule.fixed_kev, mass_dst);
                    v = sample_lambertian(nrm, speed);
                    break;
                }
                case EmissionSourceRule::EnergyType::Temperature: {
                    GaussianVelocity gauss(rule.temperature_mean, convert_kev_to_sigma(rule.temperature_kev, mass_dst));
                    v = gauss.sample(eng_);
                    // Отражаем нормальную компоненту внутрь домена
                    const double vn = v.dot(nrm);
                    if (vn < 0.0) {
                        v -= (2.0 * vn) * nrm;
                    }
                    break;
                }
                case EmissionSourceRule::EnergyType::Fraction: {
                    const double E_inc = 0.5 * src_species.mass() * src.velocity.dot(src.velocity);
                    const double E_em = rule.fraction * E_inc;
                    double speed = 0.0;
                    if (E_em > 0.0) {
                        speed = std::sqrt(2.0 * E_em / mass_dst);
                    }
                    v = sample_lambertian(nrm, speed);
                    break;
                }
            }
            emitter.emit_to_species(product_, Particle{coord, v}, from_wall_ ? face_ : Face::UNAVAILABLE);
            product_species->step_state.add_emitted(face_, get_energy_particle(v, mass_dst, mpw_dst));
        }
    }
}
