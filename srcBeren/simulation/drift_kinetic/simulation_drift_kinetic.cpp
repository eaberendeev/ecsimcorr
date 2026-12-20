#include "simulation_drift_kinetic.h"

#include <omp.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "particles/particle_path.h"
#include "runtime/profiler.h"
#include "simulation/eccapfim/algorithms_eccapfim.h"
#include "simulation/ecsim/response/response_points.h"
#include "utils/containers.h"
#include "utils/util.h"

namespace {
// `model` of a species: "kinetic", "drift_kinetic" or "adaptive"; empty if not given.
std::string species_model(const nlohmann::json& particles_config, const std::string& name) {
    if (!particles_config.contains("particles") || !particles_config["particles"].is_array()) {
        return {};
    }
    for (const nlohmann::json& entry : particles_config["particles"]) {
        if (!entry.is_object() || entry.value("Name", std::string()) != name) {
            continue;
        }
        const std::string model = entry.value("model", std::string());
        if (!model.empty() && model != "kinetic" && model != "drift_kinetic" && model != "adaptive") {
            throw std::invalid_argument("particle model of " + name + " must be kinetic, drift_kinetic or adaptive");
        }
        return model;
    }

    return {};
}

Vector3R vector_from_json(const nlohmann::json& value, const Vector3R& fallback) {
    if (!value.is_array() || value.size() != 3) {
        return fallback;
    }
    return Vector3R(value[0].get<double>(), value[1].get<double>(), value[2].get<double>());
}
}   // namespace

void SimulationDriftKinetic::init() {
    SimulationEccapfim::init();
    coupling_ = std::make_unique<driftKinetic::YeeCoupling>(domain, &bc_handler);
    const nlohmann::json eccapfim_config = system_config.value("Eccapfim", nlohmann::json::object());
    // B^{n+1} enters the guiding-centre orbit, so B is a nonlinear unknown.
    if (!eccapfim_config.contains("coupled_fields")) {
        coupled_fields_ = true;
    }
    if (!coupled_fields_) {
        throw std::invalid_argument("drift_kinetic requires Eccapfim.coupled_fields=true");
    }
    // Anderson on guiding centres takes 12-50 iterations per step with long
    // plateaus (strong mirror 40x40x120, dt 10): a stall stop after 10 or 30
    // iterations without halving the residual ends good steps, so it is off
    // unless configured.
    if (!eccapfim_config.contains("anderson_stall")) {
        anderson_stall_ = 0;
    }
    // The mass matrix ages faster here than for kinetic markers: rebuilt every
    // 3 steps the mirror runs 7-10% faster than every 10 (40 steps; every step
    // is no better than every 3).
    if (!eccapfim_config.contains("mass_matrix_every_steps")) {
        mass_matrix_every_steps_ = 3;
    }
    // Nonperiodic axes: open (absorbing) faces only; er0 absorbs particles like
    // open. The guiding-centre stencil with the B differences reaches two nodes
    // past a wall: two ghost layers.
    const char* face_names[7] = {"XMIN", "XMAX", "YMIN", "YMAX", "ZMIN", "ZMAX", "CYLINDER"};
    std::array<bool, 7> open_faces{};
    for (const nlohmann::json& entry : system_config.value("Boundary_conditions", nlohmann::json::array())) {
        for (const char* absorbing : {"open", "er0"}) {
            if (!entry.is_object() || !entry.contains(absorbing)) {
                continue;
            }
            const nlohmann::json& faces = entry.at(absorbing);
            for (const nlohmann::json& face : faces.is_array() ? faces : nlohmann::json::array({faces})) {
                for (int f = 0; f < 7; ++f) {
                    if (face.value("face", std::string()) == face_names[f]) {
                        open_faces[f] = true;
                    }
                }
            }
        }
    }
    // A cylinder (inside the X-Y box, checked by ECCAPFIM) replaces the X and Y faces.
    for (int d = domain.geom.use_cylinder ? 2 : 0; d < 3; ++d) {
        if (bc_handler.is_periodic(d)) {
            continue;
        }
        walls_ = true;
        if (GHOST_CELLS < 2) {
            throw std::invalid_argument(
                "drift_kinetic with walls needs two ghost layers: configure with -DBEREN_GHOST_CELLS=2");
        }
        if (!open_faces[2 * d] || !open_faces[2 * d + 1]) {
            throw std::invalid_argument("drift_kinetic guiding centres support open (absorbing) walls only");
        }
    }

    if (domain.geom.use_cylinder) {
        walls_ = true;
        if (!open_faces[static_cast<int>(Face::CYLINDER)]) {
            throw std::invalid_argument("drift_kinetic with CylinderDomain needs an open CYLINDER face");
        }
    }
    // Guiding centres have their own recovery files next to the kinetic ones.
    for (const nlohmann::json& output :
         system_config.value("diagnostics", nlohmann::json::object()).value("outputs", nlohmann::json::array())) {
        if (output.value("type", std::string()) == "recovery" && output.contains("interval")) {
            recovery_interval_ = output.at("interval").get<int>();
        }
    }

    const nlohmann::json kinetic = system_config.value("DriftKinetic", nlohmann::json::object());
    evolve_fields_ = kinetic.value("evolve_fields", true);
    const nlohmann::json push = system_config.value("DriftKineticPush", nlohmann::json::object());
    // Sequential Picard with safeguarded Aitken relaxation (xpic
    // DRIFT_KINETIC_AITKEN=1) halves the orbit iterations of plain Picard.
    const std::string solver = push.value("solver", std::string("aitken"));
    if (solver != "picard" && solver != "aitken") {
        throw std::invalid_argument("DriftKineticPush.solver must be picard or aitken");
    }
    use_aitken_ = solver == "aitken";
    push_atol_ = push.value("atol", 1e-16);
    push_rtol_ = push.value("rtol", 1e-13);
    orbit_tolerance_floor_ = std::min(orbit_tolerance_floor_, push_rtol_);
    push_iterations_ = push.value("max_iterations", 100);
    push_.set_tolerances(push_atol_, push_rtol_, push_iterations_);
    adaptive_.configure(push.value("substepping", true), push.value("max_substep_depth", 4));
    coord_is_gc_ = push.value("coord_is_gc", false);
    fail_on_terminal_nonconvergence_ = push.value("fail_on_terminal_nonconvergence", false);
    fail_on_final_nonconvergence_ = push.value("fail_on_final_nonconvergence", true);

    const nlohmann::json model_switch = system_config.value("ModelSwitch", nlohmann::json::object());
    // Defaults: a marker returns to the kinetic model where its orbit deposits
    // at least 94 % of the magnetic moment (omega_c dt < 0.5,
    // numerical_moment_factor) and becomes a guiding centre at omega_c dt > 1;
    // the centre is displaced by less than a cell.
    switch_omega_to_guiding_ = model_switch.value("omega_dt_to_guiding_center", 1.0);
    switch_omega_to_kinetic_ = model_switch.value("omega_dt_to_kinetic", 0.5 * switch_omega_to_guiding_);
    switch_radius_to_guiding_ = model_switch.value("larmor_radius_to_guiding_center", 1.0);
    switch_radius_to_kinetic_ = model_switch.value("larmor_radius_to_kinetic", 1.5 * switch_radius_to_guiding_);
    switch_interval_ = model_switch.value("interval", 1);
    if (!(switch_omega_to_kinetic_ >= 0.0) || !(switch_omega_to_guiding_ >= switch_omega_to_kinetic_) ||
        !(switch_radius_to_guiding_ > 0.0) || !(switch_radius_to_kinetic_ >= switch_radius_to_guiding_) ||
        switch_interval_ < 1) {
        throw std::invalid_argument(
            "ModelSwitch requires 0 <= omega_dt_to_kinetic <= omega_dt_to_guiding_center, "
            "0 < larmor_radius_to_guiding_center <= larmor_radius_to_kinetic and interval >= 1");
    }

    for (Field3d* field : {&fieldJ_guiding, &fieldM, &magnetic_begin_, &magnetic_end_}) {
        field->resize(domain.size(), 3);
        field->setZero();
    }

    convert_initial_particles();
    // Restart: the kinetic markers of a guiding-centre species are not stored
    // (the species list holds them as guiding centres), so their containers are
    // empty here and are filled from the guiding-centre recovery files.
    if (system_config.value("StartFromTime", 0.0) > 0) {
        for (Species::value_type& entry : particles_) {
            if (entry.second->get_total_num_of_particles() > 0) {
                throw std::logic_error("drift_kinetic restart: " + entry.first + " already has markers");
            }
            driftKinetic::read_guiding_centers(*entry.second, recovery_file("..", entry.first));
            std::cout << "  Loaded guiding centres " << entry.first << " from recovery\n";
        }
    } else {
        switch_models(0);   // initial markers of the adaptive species are loaded as kinetic
        // The energy of the kinetic part before step 0 is the one after the sorting.
        for (const std::pair<const std::string, SwitchingSpecies>& entry : switching_) {
            species.at(entry.second.kinetic)->begin_step();
        }
    }

    previous_energy_ = guiding_center_energy(fieldB + fieldBInit);
    for (const Species::value_type& entry : particles_) {
        const std::string& name = entry.first;
        Field3d& current = species_current_[name];
        current.resize(domain.size(), 3);
        current.setZero();
        moment_adapters_[name] = std::make_unique<driftKinetic::GuidingCenterMoments>(name, particles_, *coupling_,
                                                                                      fieldBn, fieldBInit, current);
        moment_sources_[name] = moment_adapters_[name].get();
    }
}

void SimulationDriftKinetic::init_fields() {
    SimulationEccapfim::init_fields();
    // Uniform prescribed fields for tests; ExternalFieldE/B take precedence.
    const nlohmann::json kinetic = system_config.value("DriftKinetic", nlohmann::json::object());
    if (kinetic.contains("electric") && !system_config.contains("ExternalFieldE")) {
        const Vector3R electric = vector_from_json(kinetic["electric"], Vector3R(0, 0, 0));
        for (int i = 0; i < domain.size().x(); ++i) {
            for (int j = 0; j < domain.size().y(); ++j) {
                for (int k = 0; k < domain.size().z(); ++k) {
                    for (int c = 0; c < 3; ++c) {
                        fieldE_external(i, j, k, c) = electric[c];
                    }
                }
            }
        }
    }

    if (kinetic.contains("magnetic") && !system_config.contains("ExternalFieldB")) {
        const Vector3R magnetic = vector_from_json(kinetic["magnetic"], Vector3R(0, 0, 1));
        if (!(magnetic.length() > 0.0) || !std::isfinite(magnetic.length())) {
            throw std::invalid_argument("drift_kinetic requires a finite nonzero DriftKinetic.magnetic field");
        }
        for (int i = 0; i < domain.size().x(); ++i) {
            for (int j = 0; j < domain.size().y(); ++j) {
                for (int k = 0; k < domain.size().z(); ++k) {
                    for (int c = 0; c < 3; ++c) {
                        fieldBInit(i, j, k, c) = magnetic[c];
                    }
                }
            }
        }
    }
}

bool SimulationDriftKinetic::has_kinetic_checkpoint(const std::string& name) const {
    const std::string model = species_model(particles_config, name);
    return model == "adaptive" ||
           (system_config.value("Scheme", std::string("drift_kinetic")) != "drift_kinetic" && model != "drift_kinetic");
}

// Kinetic markers become guiding centres: by default the marker is the
// particle position and the centre is shifted by the Larmor vector
// v x b / (q/m |B|) (xpic `from_particle_position`); with `coord_is_gc` the
// marker already is the centre. mu = m v_perp^2 / (2 |B|) uses B at the marker.
void SimulationDriftKinetic::convert_initial_particles() {
    RECORD_TIMER;
    const Field3d magnetic = fieldB + fieldBInit;
    for (auto it = species.begin(); it != species.end();) {
        const std::string name = it->first;
        ParticlesArray& sp = *it->second;
        const std::string model = species_model(particles_config, name);
        if (model == "adaptive") {
            // Both descriptions: the kinetic markers stay, the guiding-centre part starts empty.
            if (sp.is_neutral()) {
                throw std::invalid_argument("adaptive particle model requires a charged species: " + name);
            }
            const std::string guiding_name = name + "_gc";
            if (species.count(guiding_name)) {
                throw std::invalid_argument("species name " + guiding_name + " is taken by the adaptive " + name);
            }
            particles_.emplace(guiding_name, std::make_unique<driftKinetic::DriftKineticParticles>(
                                                 domain, guiding_name, sp.charge(), sp.mass(), sp.mpw()));
            push_stats_[guiding_name] = {};
            switching_[guiding_name].kinetic = name;
            ++it;
            continue;
        }

        if (has_kinetic_checkpoint(name)) {
            ++it;
            continue;
        }

        if (sp.is_neutral()) {
            throw std::invalid_argument("drift_kinetic requires charged particle species: " + name);
        }
        std::unique_ptr<driftKinetic::DriftKineticParticles> particles =
            std::make_unique<driftKinetic::DriftKineticParticles>(domain, name, sp.charge(), sp.mass(), sp.mpw());
        const double qm = sp.charge() / sp.mass();
        for (int cell = 0; cell < sp.size(); ++cell) {
            for (const Particle& particle : sp(cell)) {
                const Vector3R B = coupling_->magnetic_at(magnetic, particle.coord);
                const double lenB = B.length();
                if (!(lenB > 0.0) || !std::isfinite(lenB)) {
                    throw std::invalid_argument("drift_kinetic requires a nonzero magnetic field at every marker");
                }
                const Vector3R b = B / lenB;
                const double v_parallel = particle.velocity.dot(b);
                const Vector3R v_perpendicular = particle.velocity - v_parallel * b;
                driftKinetic::GuidingCenter guiding;
                guiding.position = particle.coord;
                if (!coord_is_gc_) {
                    guiding.position += particle.velocity.cross(b) / (qm * lenB);
                }
                guiding.position = bc_handler.wrap_periodic(guiding.position, domain);
                guiding.v_parallel = v_parallel;
                guiding.mu = 0.5 * sp.mass() * v_perpendicular.squaredNorm() / lenB;
                guiding.charge = sp.charge();
                guiding.mass = sp.mass();
                guiding.weight = sp.mpw();
                particles->add(guiding);
            }
        }
        particles_.emplace(name, std::move(particles));
        push_stats_[name] = {};
        charged_species.erase(name);
        particle_sources.erase(name);
        it = species.erase(it);
    }
}

double SimulationDriftKinetic::guiding_center_energy(const Field3d& magnetic) const {
    RECORD_TIMER;
    double energy = 0.0;
    for (const Species::value_type& entry : particles_) {
        const driftKinetic::DriftKineticParticles& sp = *entry.second;
#pragma omp parallel for reduction(+ : energy) schedule(dynamic, 64)
        for (int cell = 0; cell < sp.size(); ++cell) {
            for (const driftKinetic::GuidingCenter& p : sp(cell)) {
                const double lenB = coupling_->magnetic_at(magnetic, p.position).length();
                energy += p.weight * (0.5 * p.mass * p.v_parallel * p.v_parallel + p.mu * lenB);
            }
        }
    }

    return energy;
}

Vector3R SimulationDriftKinetic::extra_momentum() const {
    RECORD_TIMER;
    const Field3d magnetic = fieldBn + fieldBInit;
    Vector3R momentum(0, 0, 0);
    for (const Species::value_type& entry : particles_) {
        for (int cell = 0; cell < entry.second->size(); ++cell) {
            for (const driftKinetic::GuidingCenter& p : (*entry.second)(cell)) {
                momentum +=
                    (p.mass * p.weight * p.v_parallel) * coupling_->magnetic_at(magnetic, p.position).normalized();
            }
        }
    }
    return momentum;
}

driftKinetic::DriftKineticParticles& SimulationDriftKinetic::guiding_centers(const std::string& name) {
    return *particles_.at(name);
}

const driftKinetic::PushStatistics& SimulationDriftKinetic::push_statistics(const std::string& name) const {
    return push_stats_.at(name);
}

void SimulationDriftKinetic::switch_models(int timestep) {
    if (switching_.empty()) {
        return;
    }
    RECORD_TIMER;
    const Field3d magnetic = fieldBn + fieldBInit;
    const Field3d electric = fieldEn + fieldE_external;
    const double h = std::min({domain.cell_size(0), domain.cell_size(1), domain.cell_size(2)});
    const double radius_to_guiding = switch_radius_to_guiding_ * h;
    const double radius_to_kinetic = switch_radius_to_kinetic_ * h;
    for (std::pair<const std::string, SwitchingSpecies>& switching : switching_) {
        SwitchingSpecies& entry = switching.second;
        ParticlesArray& kinetic = *species.at(entry.kinetic);
        driftKinetic::DriftKineticParticles& guiding = *particles_.at(switching.first);
        const double q = kinetic.charge();
        const double m = kinetic.mass();
        const double w = kinetic.mpw();
        const double omega_dt_per_field = std::abs(q) * dt_ / m;   // omega_c dt = this * |B|
        long to_guiding = 0;
        long to_kinetic = 0;
        double defect = 0.0;
        const int chunk = algorithmsECCAPFIM::particle_cell_chunk(kinetic.size());
        // A marker stays in its cell, so the cells are independent.
#pragma omp parallel for schedule(dynamic, chunk) reduction(+ : to_guiding, to_kinetic, defect)
        for (int cell = 0; cell < kinetic.size(); ++cell) {
            std::vector<Particle>& markers = kinetic(cell);
            std::vector<driftKinetic::GuidingCenter>& centres = guiding(cell);
            const size_t centres_before = centres.size();
            for (size_t p = 0; p < markers.size();) {
                const Vector3R& x = markers[p].coord;
                const Vector3R B = coupling_->magnetic_at(magnetic, x);
                bool magnetized = omega_dt_per_field * B.length() > switch_omega_to_guiding_;
                if (magnetized) {
                    // E at the marker with the weights of the orbit gather (a zero-length orbit).
                    const Vector3R E =
                        algorithmsECCAPFIM::gather_orbit(electric, magnetic, x, x, domain, bc_handler).electric;
                    magnetized = driftKinetic::larmor_radius(markers[p].velocity, E, B, q, m) < radius_to_guiding;
                }

                if (!magnetized) {
                    ++p;
                    continue;
                }

                const driftKinetic::GuidingCenter centre = driftKinetic::to_guiding_center(markers[p], B, q, m, w);
                defect += w * (0.5 * m * centre.v_parallel * centre.v_parallel + centre.mu * B.length() -
                               0.5 * m * markers[p].velocity.squaredNorm());
                centres.push_back(centre);
                markers[p] = markers.back();
                markers.pop_back();
                ++to_guiding;
            }
            // Only the centres that entered the call as centres are examined.
            for (size_t p = centres_before; p-- > 0;) {
                const Vector3R B = coupling_->magnetic_at(magnetic, centres[p].position);
                if (!(omega_dt_per_field * B.length() < switch_omega_to_kinetic_ ||
                      driftKinetic::larmor_radius(centres[p], B) > radius_to_kinetic)) {
                    continue;
                }
                const Particle marker =
                    driftKinetic::to_kinetic(centres[p], B, driftKinetic::hashed_gyrophase(centres[p], timestep));
                defect += w * (0.5 * m * marker.velocity.squaredNorm() -
                               0.5 * m * centres[p].v_parallel * centres[p].v_parallel - centres[p].mu * B.length());
                markers.push_back(marker);
                centres[p] = centres.back();
                centres.pop_back();
                ++to_kinetic;
            }
        }

        entry.statistics = {to_guiding, to_kinetic, defect};
    }
}

void SimulationDriftKinetic::prepare_step(int timestep) {
    // Model changes come first: the energies recorded below are those of the
    // markers as they enter the step.
    for (std::pair<const std::string, SwitchingSpecies>& entry : switching_) {
        entry.second.statistics = {};
    }
    if (timestep % switch_interval_ == 0) {
        switch_models(timestep);
    }
    SimulationEccapfim::prepare_step(timestep);
    previous_energy_ = guiding_center_energy(fieldB + fieldBInit);
    warned_this_step_ = false;
}

double SimulationDriftKinetic::extra_kinetic_energy() const {
    return guiding_center_energy(fieldBn + fieldBInit);
}

double SimulationDriftKinetic::extra_previous_kinetic_energy() const {
    return previous_energy_;
}

double SimulationDriftKinetic::extra_dirichlet_work() const {
    const IndexRange range = bc_handler.active_range(domain.grid);
    return dt_ * (dot_product_sum(fieldM, maxwell.curlE * fieldEp, range) -
                  dot_product_sum(fieldEp, maxwell.curlB * fieldM, range));
}

double SimulationDriftKinetic::extra_external_work() const {
    return dt_ * dot_product_sum(fieldE_external, fieldJ_guiding, bc_handler.active_range(domain.grid));
}

void SimulationDriftKinetic::begin_nonlinear_step() {
    RECORD_TIMER;
    SimulationEccapfim::begin_nonlinear_step();
    trial_particles_.clear();
    substep_levels_.clear();
    magnetic_begin_ = fieldB + fieldBInit;
    for (const Species::value_type& entry : particles_) {
        const std::string& name = entry.first;
        const driftKinetic::DriftKineticParticles& markers_by_cell = *entry.second;
        trial_particles_[name] = markers_by_cell.clone();
        std::vector<std::vector<int>>& levels = substep_levels_[name];
        std::vector<std::vector<Vector3R>>& start_magnetic = step_start_magnetic_[name];
        const int cells = markers_by_cell.size();
        levels.resize(cells);
        start_magnetic.resize(cells);
        for (int cell = 0; cell < cells; ++cell) {
            levels[cell].assign(markers_by_cell(cell).size(), 0);
            start_magnetic[cell].resize(markers_by_cell(cell).size());
        }
        // Each field evaluation starts from these same positions and B^n.
        const int chunk = algorithmsECCAPFIM::particle_cell_chunk(cells);
#pragma omp parallel for schedule(dynamic, chunk)
        for (int cell = 0; cell < cells; ++cell) {
            const std::vector<driftKinetic::GuidingCenter>& markers = markers_by_cell(cell);
            for (size_t p = 0; p < markers.size(); ++p) {
                start_magnetic[cell][p] = coupling_->magnetic_at(magnetic_begin_, markers[p].position);
            }
        }
    }
}

bool SimulationDriftKinetic::outside_walls(const Vector3R& position) const {
    for (int d = 0; d < 3; ++d) {
        if (!bc_handler.is_periodic(d) &&
            (position[d] < domain.geom.box_min[d] || position[d] > domain.geom.box_max[d])) {
            return true;
        }
    }
    if (!domain.geom.use_cylinder) {
        return false;
    }
    const double dx = position.x() - domain.geom.cyl_center.x();
    const double dy = position.y() - domain.geom.cyl_center.y();
    return dx * dx + dy * dy > domain.geom.cyl_radius * domain.geom.cyl_radius;
}

// The guiding centre whose step ends outside the box is advanced again over
// [0, theta] (with substeps if enabled); bisection on theta finds the largest
// fraction that stays inside, to the orbit tolerance, and the end is put on
// the wall plane. On return `leaves` cover [0, theta] in step fractions.
template <typename FieldFn>
bool SimulationDriftKinetic::cut_at_wall(const driftKinetic::GuidingCenter& start, const FieldFn& fields,
                                         std::vector<driftKinetic::Leaf>& leaves, double& theta, int level) const {
    const Vector3R full_end = leaves.back().finish.position;
    // Chord estimate of the wall hit (planes and cylinder), then bisection.
    double lo = 0.0;
    double hi = 1.0;
    Vector3R chord_end = full_end;
    const BoundaryCrossing chord =
        shape_particle_path(start.position, full_end, domain, bc_handler.path_policy(), chord_end);
    const double guess = chord.clipped ? chord.t_hit : 1.0;
    std::vector<driftKinetic::Leaf> inside;
    std::vector<driftKinetic::Leaf> trial;
    driftKinetic::PushStatistics scratch;
    const double length = (domain.geom.box_max - domain.geom.box_min).length();
    for (int iteration = 0; iteration < 80; ++iteration) {
        const double fraction = iteration == 0 ? std::clamp(guess, 1e-3, 1.0 - 1e-9) : 0.5 * (lo + hi);
        const auto scaled = [&](const Vector3R& a, const Vector3R& b, double t0, double t1) {
            return fields(a, b, fraction * t0, fraction * t1);
        };
        int trial_level = level;
        const bool valid =
            adaptive_.advance(push_, start, start, fraction * dt_, scaled, use_aitken_, trial, scratch, trial_level);
        if (valid && !outside_walls(trial.back().finish.position)) {
            lo = fraction;
            inside.swap(trial);
        } else {
            hi = fraction;
        }

        if (!inside.empty() && (hi - lo) * (full_end - start.position).length() < 1e-12 * length) {
            break;
        }
    }

    if (inside.empty()) {
        return false;
    }
    theta = lo;
    for (driftKinetic::Leaf& leaf : inside) {
        leaf.begin *= theta;
        leaf.end *= theta;
    }
    // The end lies within the tolerance of the wall: put it on the wall.
    Vector3R& end = inside.back().finish.position;
    const double tolerance = 1e-9 * length;
    for (int d = 0; d < 3; ++d) {
        if (bc_handler.is_periodic(d)) {
            continue;
        }
        if (end[d] - domain.geom.box_min[d] < tolerance) {
            end[d] = domain.geom.box_min[d];
        } else if (domain.geom.box_max[d] - end[d] < tolerance) {
            end[d] = domain.geom.box_max[d];
        }
    }

    if (domain.geom.use_cylinder) {
        const Vector3R& center = domain.geom.cyl_center;
        const double radius = domain.geom.cyl_radius;
        const double dx = end.x() - center.x();
        const double dy = end.y() - center.y();
        const double r = std::hypot(dx, dy);
        // Inside by construction; the bisection leaves it within the tolerance.
        if (r > 0 && radius - r < tolerance) {
            end.x() = center.x() + dx * (radius / r);
            end.y() = center.y() + dy * (radius / r);
        }
    }

    leaves.swap(inside);
    return true;
}

void SimulationDriftKinetic::evaluate_current(const Field3d& electric, const Field3d& magnetic) {
    RECORD_TIMER;
    SimulationEccapfim::evaluate_current(electric, magnetic);   // kinetic species -> fieldJ

    // `magnetic` is the full B^{n+1/2} iterate; B^{n+1} follows from the midpoint rule.
    magnetic_end_ = 2.0 * magnetic - magnetic_begin_;
    const double push_rtol = std::max(push_rtol_, orbit_tolerance_);
    push_.set_tolerances(push_atol_ * push_rtol / push_rtol_, push_rtol, push_iterations_);
    const driftKinetic::MagneticLevels levels{&magnetic_begin_, &magnetic, &magnetic_end_};
    coupling_->prepare(levels);
    // Thread-private source arrays, summed per species after its push: no atomic updates.
    const int threads = omp_get_max_threads();
    thread_current_.resize(threads);
    thread_magnetization_.resize(threads);
    for (int t = 0; t < threads; ++t) {
        for (Field3d* field : {&thread_current_[t], &thread_magnetization_[t]}) {
            if (field->capacity() != fieldJ_guiding.capacity()) {
                field->resize(domain.size(), 3);
            }
        }
    }
    fieldJ_guiding.setZero();
    fieldM.setZero();

    for (const Species::value_type& entry : particles_) {
        const std::string& name = entry.first;
#pragma omp parallel for schedule(static)
        for (int t = 0; t < threads; ++t) {
            thread_current_[t].setZero();
            thread_magnetization_[t].setZero();
        }

        const driftKinetic::DriftKineticParticles& initial = *entry.second;
        driftKinetic::DriftKineticParticles& trial = *trial_particles_.at(name);
        std::vector<std::vector<Absorption>>& absorbed = absorbed_[name];
        absorbed.assign(initial.size(), {});
        std::vector<std::vector<int>>& substep_levels = substep_levels_.at(name);
        const std::vector<std::vector<Vector3R>>& start_magnetic = step_start_magnetic_.at(name);
        driftKinetic::PushStatistics stats;
        long invalid = 0;
        std::exception_ptr failure;
        const int chunk = algorithmsECCAPFIM::particle_cell_chunk(initial.size());
        timer::commonTimer timerPush("guiding-centre push");
#pragma omp parallel
        {
            driftKinetic::PushStatistics local;
            std::vector<driftKinetic::Leaf> leaves;
            Field3d& current = thread_current_[omp_get_thread_num()];
            Field3d& magnetization = thread_magnetization_[omp_get_thread_num()];
            // B at an interior substep start is reused within the orbit iteration.
            Vector3R cached_start(0, 0, 0);
            Vector3R cached_field(0, 0, 0);
            double cached_theta = -1.0;
            const Vector3R* step_start_field = nullptr;
            const driftKinetic::IntervalFieldFunction fields =
                [&](const Vector3R& a, const Vector3R& end, double theta0, double theta1) -> driftKinetic::Fields {
                // A trial end past an open wall is evaluated at the wall: the stencil
                // stays in storage, and such orbits are cut at the wall anyway.
                Vector3R b = end;
                if (walls_) {
                    for (int d = 0; d < 3; ++d) {
                        if (!bc_handler.is_periodic(d)) {
                            b[d] = std::clamp(b[d], domain.geom.box_min[d], domain.geom.box_max[d]);
                        }
                    }
                }
                if (theta0 > 0.0 && (theta0 != cached_theta || !(a == cached_start))) {
                    cached_field = coupling_->start_magnetic(levels, a, {theta0, theta1});
                    cached_start = a;
                    cached_theta = theta0;
                }

                return coupling_->interpolate(electric, levels, a, b, {theta0, theta1},
                                              theta0 == 0.0 ? step_start_field : &cached_field);
            };
#pragma omp for schedule(dynamic, chunk) reduction(+ : invalid)
            for (int cell = 0; cell < initial.size(); ++cell) {
                try {
                    const std::vector<driftKinetic::GuidingCenter>& start = initial(cell);
                    std::vector<driftKinetic::GuidingCenter>& end = trial(cell);
                    absorbed[cell].assign(start.size(), {});
                    for (size_t p = 0; p < start.size(); ++p) {
                        step_start_field = &start_magnetic[cell][p];
                        int& level = substep_levels[cell][p];
                        if (!adaptive_.advance(push_, start[p], end[p], dt_, fields, use_aitken_, leaves, local,
                                               level)) {
                            ++invalid;
                            continue;
                        }

                        double theta = 1.0;
                        if (walls_ && outside_walls(leaves.back().finish.position)) {
                            if (!cut_at_wall(start[p], fields, leaves, theta, level)) {
                                ++invalid;
                                continue;
                            }
                            // Absorbed at the wall: energy with |B| at the hit level theta.
                            const driftKinetic::GuidingCenter& hit = leaves.back().finish;
                            const double lenB = coupling_->start_magnetic(levels, hit.position, {theta, 1.0}).length();
                            Absorption& a = absorbed[cell][p];
                            a.energy = hit.weight * (0.5 * hit.mass * hit.v_parallel * hit.v_parallel + hit.mu * lenB);
                            for (int d = 0; d < 3 && a.face < 0; ++d) {
                                if (!bc_handler.is_periodic(d)) {
                                    if (hit.position[d] <= domain.geom.box_min[d]) {
                                        a.face = 2 * d;
                                    } else if (hit.position[d] >= domain.geom.box_max[d]) {
                                        a.face = 2 * d + 1;
                                    }
                                }
                            }
                            if (a.face < 0 && domain.geom.use_cylinder) {
                                a.face = static_cast<int>(Face::CYLINDER);
                            }
                        }

                        const double qw = start[p].charge * start[p].weight;
                        const double muw = start[p].mu * start[p].weight;
                        for (const driftKinetic::Leaf& leaf : leaves) {
                            const double fraction = leaf.end - leaf.begin;
                            const Vector3R velocity = (leaf.finish.position - leaf.start.position) / (fraction * dt_);
                            coupling_->deposit(current, magnetization, levels, leaf.start.position,
                                               leaf.finish.position, velocity, qw * fraction, muw * fraction,
                                               {leaf.begin, leaf.end}, leaf.begin == 0.0 ? step_start_field : nullptr);
                        }

                        end[p] = leaves.back().finish;
                    }
                } catch (...) {
#pragma omp critical(drift_kinetic_failure)
                    if (!failure) {
                        failure = std::current_exception();
                    }
                }
            }
#pragma omp critical(drift_kinetic_stats)
            stats.merge(local);
        }

        timerPush.finish();
        if (failure) {
            std::rethrow_exception(failure);
        }
        if (invalid > 0) {
            throw std::runtime_error("drift_kinetic: invalid guiding-centre orbit for " + std::to_string(invalid) +
                                     " particles of " + name);
        }
        if (stats.leaf_failures > 0) {
            if (fail_on_terminal_nonconvergence_) {
                throw std::runtime_error("drift_kinetic: guiding-centre push did not converge for " + name);
            }
            if (!warned_this_step_) {
                std::cerr << "WARNING: drift_kinetic push non-convergence step=" << current_timestep_
                          << " species=" << name << " leaf_failures=" << stats.leaf_failures
                          << " max_FR=" << stats.max_leaf_residue_r << " max_FV=" << stats.max_leaf_residue_v << '\n';
                warned_this_step_ = true;
            }
        }

        push_stats_[name] = stats;
        if (iteration_log_) {
            std::cout << "DRIFT_KINETIC_PUSH step=" << current_timestep_ << " species=" << name
                      << " particles=" << stats.particles << " leaves=" << stats.leaves << " retries=" << stats.retries
                      << " leaf_failures=" << stats.leaf_failures << " depth=" << stats.depth
                      << " mean_iterations=" << stats.average_iterations() << std::endl;
        }

        Field3d& species_current = species_free_current_[name];
        Field3d& species_magnetization = species_magnetization_[name];
        for (Field3d* field : {&species_current, &species_magnetization}) {
            if (field->capacity() != fieldJ_guiding.capacity()) {
                field->resize(domain.size(), 3);
            }
        }
        timer::commonTimer timerFold(
            "guiding-centre current fold",
            static_cast<int64_t>(fieldJ_guiding.capacity()) * (2 * threads + 4) * sizeof(double),
            timer::MeasureUnit::byte);
#pragma omp parallel for schedule(static)
        for (int p = 0; p < fieldJ_guiding.capacity(); ++p) {
            double j = 0.0;
            double m = 0.0;
            for (int t = 0; t < threads; ++t) {
                j += thread_current_[t](p);
                m += thread_magnetization_[t](p);
            }

            species_current(p) = j;
            species_magnetization(p) = m;
            fieldJ_guiding(p) += j;
            fieldM(p) += m;
        }

        timerFold.finish();
    }

    algorithmsECCAPFIM::copy_periodic_nodes(fieldJ_guiding, domain, bc_handler);
    algorithmsECCAPFIM::copy_periodic_nodes(fieldM, domain, bc_handler);
    // B does not change on the masked wall nodes, so the guiding centres do no
    // work M . dB there; M on those nodes must not drive a current either.
    bc_handler.apply_to_fields(fieldM, FieldType::MAGNETIC, domain);
    // Magnetization current curl_B M on the same Yee operator as curl_B B.
    fieldJ += fieldJ_guiding + maxwell.curlB * fieldM;
}

void SimulationDriftKinetic::accept_nonlinear_step() {
    RECORD_TIMER;
    // The whole step is checked before any species is accepted.
    if (fail_on_final_nonconvergence_) {
        for (const Species::value_type& entry : trial_particles_) {
            const driftKinetic::PushStatistics& stats = push_stats_.at(entry.first);
            if (stats.failed_particles > 0) {
                throw std::runtime_error("drift_kinetic: accepted push has " + std::to_string(stats.failed_particles) +
                                         " non-converged particles of " + entry.first);
            }
        }
    }
    SimulationEccapfim::accept_nonlinear_step();
    // Guiding centres absorbed by the walls in the accepted evaluation leave
    // the species; their energy at the wall is the lost energy of the step.
    lost_energy_ = 0.0;
    lost_by_face_.clear();
    for (Species::value_type& entry : trial_particles_) {
        driftKinetic::DriftKineticParticles* trial = entry.second.get();
        std::array<std::pair<double, long>, 7>& faces = lost_by_face_[entry.first];
        faces.fill({0.0, 0});
        const auto it = absorbed_.find(entry.first);
        if (it == absorbed_.end()) {
            continue;
        }
        for (int cell = 0; cell < trial->size() && cell < static_cast<int>(it->second.size()); ++cell) {
            std::vector<driftKinetic::GuidingCenter>& markers = (*trial)(cell);
            const std::vector<Absorption>& flags = it->second[cell];
            std::vector<driftKinetic::GuidingCenter> kept;
            kept.reserve(markers.size());
            for (size_t p = 0; p < markers.size(); ++p) {
                if (p < flags.size() && flags[p].energy >= 0.0) {
                    lost_energy_ += flags[p].energy;
                    if (flags[p].face >= 0) {
                        faces[flags[p].face].first += flags[p].energy;
                        ++faces[flags[p].face].second;
                    }

                    continue;
                }

                kept.push_back(markers[p]);
            }

            markers = std::move(kept);
        }
    }

    absorbed_.clear();
    for (Species::value_type& entry : trial_particles_) {
        driftKinetic::DriftKineticParticles& trial = *entry.second;
        for (int cell = 0; cell < trial.size(); ++cell) {
            for (driftKinetic::GuidingCenter& p : trial(cell)) {
                p.position = bc_handler.wrap_periodic(p.position, domain);
            }
        }
        trial.update_cells();
    }

    particles_ = std::move(trial_particles_);
    trial_particles_.clear();
    // Diagnostic current of each species: J_gc + curl_B M of the accepted evaluation.
    for (std::pair<const std::string, Field3d>& entry : species_current_) {
        Field3d& current = entry.second;
        Field3d free = species_free_current_.at(entry.first);
        Field3d magnetization = species_magnetization_.at(entry.first);
        algorithmsECCAPFIM::copy_periodic_nodes(free, domain, bc_handler);
        algorithmsECCAPFIM::copy_periodic_nodes(magnetization, domain, bc_handler);
        current = free + maxwell.curlB * magnetization;
    }
}

// Prescribed fields (`DriftKinetic.evolve_fields = false`): one push with
// E^n and B^n, no field solve.
void SimulationDriftKinetic::make_step(int timestep) {
    if (evolve_fields_) {
        SimulationEccapfim::make_step(timestep);
        return;
    }

    RECORD_TIMER;
    current_timestep_ = timestep;
    residual_evaluations_ = 1;
    begin_nonlinear_step();
    fieldEp = fieldE;
    fieldBHalf = fieldB;
    evaluate_current(fieldE + fieldE_external, fieldB + fieldBInit);
    fieldEn = fieldE;
    fieldBn = fieldB;
    nonlinear_iterations = 0;
    nonlinear_residual = 0;
    accept_nonlinear_step();
}

void SimulationDriftKinetic::mark_extra_mass_cells(Array3D<int8_t>& occupied) const {
    for (const Species::value_type& entry : particles_) {
        const driftKinetic::DriftKineticParticles& sp = *entry.second;
        if (sp.is_neutral()) {
            continue;
        }
#pragma omp parallel for schedule(static)
        for (int cell = 0; cell < sp.size(); ++cell) {
            if (!sp(cell).empty()) {
                occupied(cell) = 1;
            }
        }
    }
}

// Guiding centres at R^n: V = v_par b + E x b / B with the mid-step v_par, so
// (dt/2) dJ/dE = (dt/2)^2 q^2 w / m b b^T + (dt/2) q w / B [. x b]
// (xpic hybrid_drift_kinetic::form_mass_matrix, straight field lines), added
// to the response of the kinetic particles with the same Linear weights.
void SimulationDriftKinetic::add_extra_mass_response(const Field3d& magnetic) {
    RECORD_TIMER;
    for (const Species::value_type& entry : particles_) {
        const driftKinetic::DriftKineticParticles& sp = *entry.second;
        if (sp.is_neutral()) {
            continue;
        }
        const double a = 0.25 * dt_ * dt_ * sp.charge() * sp.charge() * sp.weight() / sp.mass();
        const double c = 0.5 * dt_ * sp.charge() * sp.weight();
        const auto cell_points = [&](const Vector3I& cell, Block& block) {
            const std::vector<driftKinetic::GuidingCenter>& centers = sp(cell.x(), cell.y(), cell.z());
            for (const driftKinetic::GuidingCenter& center : centers) {
                const Vector3R B = coupling_->magnetic_at(magnetic, center.position);
                const double lenB = B.length();
                // A centre at a magnetic null has no drift response.
                if (!(lenB > 0.0) || !std::isfinite(lenB)) {
                    continue;
                }
                const Vector3R b = B / lenB;
                const double d = c / lenB;
                Eigen::Matrix3d T;
                T << a * b.x() * b.x(), a * b.x() * b.y() + d * b.z(), a * b.x() * b.z() - d * b.y(),
                    a * b.y() * b.x() - d * b.z(), a * b.y() * b.y(), a * b.y() * b.z() + d * b.x(),
                    a * b.z() * b.x() + d * b.y(), a * b.z() * b.y() - d * b.x(), a * b.z() * b.z();
                ecsim_response::update_point(center.position, T, cell, domain, block);
            }
            return !centers.empty();
        };
        ecsim_response::accumulate_points(domain.size(), cell_points, domain, field_system_.unknown_index,
                                          field_system_.response_layout, field_system_.L);
    }
}

void SimulationDriftKinetic::add_extra_diagnostics(Diagnostics& diag) {
    RECORD_TIMER;
    const Field3d magnetic = fieldBn + fieldBInit;
    for (const Species::value_type& entry : particles_) {
        const std::string& name = entry.first;
        const driftKinetic::DriftKineticParticles& sp = *entry.second;
        double energy = 0.0;
        for (int cell = 0; cell < sp.size(); ++cell) {
            for (const driftKinetic::GuidingCenter& p : sp(cell)) {
                energy += p.weight * (0.5 * p.mass * p.v_parallel * p.v_parallel +
                                      p.mu * coupling_->magnetic_at(magnetic, p.position).length());
            }
        }
        const driftKinetic::PushStatistics& stats = push_stats_.at(name);
        diag.addValue(name, energy);
        diag.addValue(name + "Particles", static_cast<double>(sp.get_total_num_of_particles()));
        diag.addValue(name + "PushIterations", stats.average_iterations());
        diag.addValue(name + "PushMaxIterations", stats.max_iterations);
        diag.addValue(name + "PushRetries", static_cast<double>(stats.retries));
        diag.addValue(name + "PushLeafFailures", static_cast<double>(stats.leaf_failures));
        diag.addValue(name + "PushFailedParticles", static_cast<double>(stats.failed_particles));
    }
    // Markers moved between the models before this step (at step 0: by the initial sorting).
    double switch_defect = 0.0;
    for (const std::pair<const std::string, SwitchingSpecies>& entry : switching_) {
        const SwitchStatistics& statistics = entry.second.statistics;
        diag.addValue(entry.first + "FromKinetic", static_cast<double>(statistics.to_guiding_center));
        diag.addValue(entry.first + "ToKinetic", static_cast<double>(statistics.to_kinetic));
        switch_defect += statistics.energy_defect;
    }

    if (!switching_.empty()) {
        diag.addValue("modelSwitchEnergyDefect", switch_defect);
    }
    // Absorption per face, for every guiding-centre species (the table columns are fixed at step 0).
    for (const Species::value_type& entry : particles_) {
        const std::string& name = entry.first;
        const char* face_names[7] = {"XMIN", "XMAX", "YMIN", "YMAX", "ZMIN", "ZMAX", "CYLINDER"};
        const auto it = lost_by_face_.find(name);
        for (int f = 0; f < (domain.geom.use_cylinder ? 7 : 6); ++f) {
            const std::pair<double, long> stats =
                it != lost_by_face_.end() ? it->second[f] : std::pair<double, long>{0.0, 0};
            diag.addBoundary(name + "_" + face_names[f] + "LostE", stats.first);
            diag.addBoundary(name + "_" + face_names[f] + "LostN", static_cast<double>(stats.second));
        }
    }
    // Guiding-centre side of the energy theorem: dK_gc = dt E . J_gc - M . dB;
    // absorbed centres leave with their energy at the wall.
    const IndexRange range = bc_handler.active_range(domain.grid);
    const double current_work = dt_ * dot_product_sum(fieldEp + fieldE_external, fieldJ_guiding, range);
    const double magnetization_work = dot_product_sum(fieldM, fieldBn - fieldB, range);
    const double kinetic_change = guiding_center_energy(magnetic) - previous_energy_;
    diag.addValue("guidingCenterCurrentWork", current_work);
    diag.addValue("guidingCenterMagnetizationWork", magnetization_work);
    diag.addValue("guidingCenterLostEnergy", lost_energy_);
    diag.addValue("guidingCenterEnergyResidual", kinetic_change + lost_energy_ - current_work + magnetization_work);
}

void SimulationDriftKinetic::make_diagnostic(int timestep) {
    SimulationEccapfim::make_diagnostic(timestep);
    // With the kinetic recovery output: the same step, the accepted r^{n+1}, v_par^{n+1}, mu.
    if (recovery_interval_ > 0 && timestep % recovery_interval_ == 0) {
        for (const Species::value_type& entry : particles_) {
            ensure_directory(".//Recovery//Particles//" + entry.first);
            driftKinetic::write_guiding_centers(*entry.second, recovery_file(".", entry.first));
        }
    }
}

std::string SimulationDriftKinetic::recovery_file(const std::string& root, const std::string& name) {
    return root + "//Recovery//Particles//" + name + "//" + name + ".gc.backup";
}
