#include "simulation_symplectic.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

#include "config/field_config.h"
#include "config/symplectic_config.h"
#include "diagnostics/DensityMeasurements.h"
#include "diagnostics/DiagnosticMeasurements.h"
#include "diagnostics/EnergyMeasurements.h"
#include "diagnostics/OutputFactory.h"
#include "io/recovery.h"
#include "runtime/profiler.h"
#include "simulation/diagnostic_gather.h"

namespace {
void validate_boundaries(const Domain& domain, const BoundaryConditionHandler& boundaries) {
    const PathPolicy& open = boundaries.path_policy();
    if (domain.geom.use_cylinder) {
        const double radius = domain.geom.cyl_radius;
        const Vector3R center = domain.geom.cyl_center;
        if (!open.clips(Face::CYLINDER)) {
            throw std::invalid_argument("symplectic requires an open CYLINDER boundary");
        }
        for (int axis = 0; axis < 2; ++axis) {
            if (boundaries.is_periodic(axis) || center[axis] - radius < domain.geom.box_min[axis] ||
                center[axis] + radius > domain.geom.box_max[axis]) {
                throw std::invalid_argument("symplectic requires the open cylinder to fit inside nonperiodic X and Y");
            }
        }
    }

    constexpr Face low[] = {Face::XMIN, Face::YMIN, Face::ZMIN};
    constexpr Face high[] = {Face::XMAX, Face::YMAX, Face::ZMAX};
    for (int axis = 0; axis < 3; ++axis) {
        if (!boundaries.is_periodic(axis) && !(domain.geom.use_cylinder && axis < 2) &&
            !(open.clips(low[axis]) && open.clips(high[axis]))) {
            throw std::invalid_argument("symplectic requires each box axis to be periodic or open at both ends");
        }
    }
}

// At a wall node some of the edges in div E are constrained. The
// interior Gauss diagnostic uses only complete Yee divergence stencils.
SmartPtr<char> gauss_nodes(const Domain& domain, const BoundaryConditionHandler& boundaries) {
    RECORD_TIMER;
    const Vector3I size = domain.size();
    bool periodic[3] = {boundaries.is_periodic(0), boundaries.is_periodic(1), boundaries.is_periodic(2)};
    SmartPtr<char> interior(domain.total_size());
    std::fill_n(interior.get(), interior.size, 0);
#pragma omp parallel for collapse(3)
    for (int i = 1; i < size.x(); ++i) {
        for (int j = 1; j < size.y(); ++j) {
            for (int k = 1; k < size.z(); ++k) {
                const Vector3I node(i, j, k);
                bool active = domain.is_inside_node_periodic(i, j, k, FieldType::DENSITY, 0, periodic);
                for (int d = 0; d < 3 && active; ++d) {
                    Vector3I lower = node;
                    --lower[d];
                    active = domain.is_inside_node_periodic(i, j, k, FieldType::ELECTRIC, d, periodic) &&
                             domain.is_inside_node_periodic(lower.x(), lower.y(), lower.z(), FieldType::ELECTRIC, d,
                                                            periodic);
                }
                interior[domain.sind(i, j, k)] = active;
            }
        }
    }
    return interior;
}

// The kernels index by position without checks: reject bad input once, before stepping.
void validate_initial_state(const Domain& domain, const Species& species, const Field3d& electric,
                            const Field3d& magnetic) {
    RECORD_TIMER;
    int fields_ok = (electric.data().allFinite() && magnetic.data().allFinite()) ? 1 : 0;
    Mpi::allreduce(fields_ok, Mpi::Op::Min);
    if (fields_ok == 0) {
        throw std::runtime_error("non-finite symplectic fields");
    }

    int nonfinite_particle = 0;
    int outside_particle = 0;
    for (const Species::value_type& entry : species) {
        entry.second->for_each_particle([&](const Particle& p) {
            for (int d = 0; d < 3; ++d) {
                if (!std::isfinite(p.coord[d]) || !std::isfinite(p.velocity[d])) {
                    nonfinite_particle = 1;
                }
            }
            if (!domain.contains(p.coord)) {
                outside_particle = 1;
            }
        });
    }
    Mpi::allreduce(nonfinite_particle, Mpi::Op::Max);
    if (nonfinite_particle != 0) {
        throw std::runtime_error("non-finite symplectic particle");
    }
    Mpi::allreduce(outside_particle, Mpi::Op::Max);
    if (outside_particle != 0) {
        throw std::runtime_error("symplectic particle outside the box");
    }
}
}   // namespace

void SimulationSymplectic::init() {
    RECORD_TIMER;
    validate_symplectic_config(system_config);
    Simulation::init();
    validate_initial_state(domain, species, electric, magnetic);

    if (symplectic::max_magnetic_divergence(domain, magnetic, &bc_handler) > 1e-12) {
        throw std::invalid_argument("symplectic requires divergence-free initial B");
    }

    for (const Species::value_type& entry : species) {
        entry.second->currentOnGrid.setZero();
    }
    if (system_config.value("StartFromTime", 0.0) > 0) {
        const nlohmann::json::const_iterator pending = recovery_manifest_.find("pending_dt");
        if (pending == recovery_manifest_.end() || !pending->is_number() || *pending < 0) {
            throw std::runtime_error("Invalid symplectic pending_dt in recovery checkpoint");
        }
        pending_dt_ = pending->get<double>();
        if (pending_dt_ != 0) {
            restore_kick_field();
        }
    }
    gauss_initial_ = gauss_defect();
    energy_initial_ = field_energy(electric) + field_energy(magnetic);
    for (const Species::value_type& entry : species) {
        energy_initial_ += entry.second->get_kinetic_energy();
    }
}

void SimulationSymplectic::init_fields() {
    RECORD_TIMER;
    validate_boundaries(domain, bc_handler);
    open_ = bc_handler.path_policy().active();
    if (open_) {
        gauss_nodes_ = gauss_nodes(domain, bc_handler);
    }

    const std::array<bool, 3> periodic{bc_handler.is_periodic(0), bc_handler.is_periodic(1), bc_handler.is_periodic(2)};
    local_grid_.init(domain, periodic, GHOST_CELLS);

    const nlohmann::json config = system_config.value("Symplectic", nlohmann::json::object());
    {
        MaxwellStencils stencils = assemble_maxwell_stencils(domain, bc_handler);
        curlB_local_ = local_grid_.slice_operator(stencils.curlB);
        curlE_local_ = local_grid_.slice_operator(stencils.curlE);
        maxwell.init(std::move(stencils));
    }

    local_grid_.allocate_field(electric, 3);
    local_grid_.allocate_field(magnetic, 3);
    local_grid_.allocate_field(zero_field_, 3);
    local_grid_.allocate_field(scratch_, 3);
    local_grid_.allocate_field(kick_field_, 3);
    electric.setZero();
    magnetic.setZero();
    zero_field_.setZero();
    scratch_.setZero();
    kick_field_.setZero();

    if (system_config.value("StartFromTime", 0.0) > 0) {
        read_fields_from_recovery(electric, magnetic);
    } else {
        const Vector3R e = initial_symplectic_vector(config, "initial_electric");
        const Vector3R m = initial_symplectic_vector(config, "initial_magnetic");
#pragma omp parallel for schedule(static)
        for (int64_t i = 0; i < electric.size(); ++i) {
            electric[i] = e[static_cast<int>(i % 3)];
            magnetic[i] = m[static_cast<int>(i % 3)];
        }
        // Self-consistent perturbation of a fresh run on top of the uniform fields, e.g. a wave.
        if (std::unique_ptr<ElectricFieldConfig> perturbation =
                create_electric_field_config(system_config, "InitialFieldE")) {
            perturbation->apply(electric, domain);
        }
        if (std::unique_ptr<MagneticFieldConfig> perturbation =
                create_magnetic_field_config(system_config, "InitialFieldB")) {
            perturbation->apply(magnetic, domain);
        }
    }
    if (open_) {
        bc_handler.apply_nonperiodic_to_fields(electric, FieldType::ELECTRIC, domain);
        bc_handler.apply_nonperiodic_to_fields(magnetic, FieldType::MAGNETIC, domain);
    }
    // Synchronize halos and periodic ghost images from physical owners (also after recovery).
    local_grid_.exchange_halo(electric);
    local_grid_.exchange_halo(magnetic);

    // A prescribed coil field: it rotates the particles, but stays out of the field
    // energy and of the Maxwell flows.
    if (std::unique_ptr<MagneticFieldConfig> external = create_magnetic_field_config(system_config, "ExternalFieldB")) {
        local_grid_.allocate_field(external_magnetic_, 3);
        external_magnetic_.setZero();
        external->apply(external_magnetic_, domain);
        int finite = external_magnetic_.data().allFinite() ? 1 : 0;
        Mpi::allreduce(finite, Mpi::Op::Min);
        if (finite == 0) {
            throw std::invalid_argument("non-finite symplectic ExternalFieldB");
        }
        local_grid_.exchange_halo(external_magnetic_);
        if (!open_ && symplectic::max_magnetic_divergence(domain, external_magnetic_) > 1e-12) {
            throw std::invalid_argument("periodic symplectic runs require discretely divergence-free ExternalFieldB");
        }
    } else if (system_config.contains("ExternalFieldB") && !system_config.at("ExternalFieldB").empty()) {
        throw std::invalid_argument("invalid symplectic ExternalFieldB");
    }
}

void SimulationSymplectic::init_particles(const nlohmann::json& j) {
    Simulation::init_particles(j);
    for (Species::value_type& kv : species) {
        local_grid_.allocate_field(kv.second->currentOnGrid, 3);
        kv.second->currentOnGrid.setZero();
    }
}

double SimulationSymplectic::field_energy(const Field3d& field) const {
    return 0.5 * dot_product_sum(field, field, bc_handler.active_range(domain.grid));
}

Field3d SimulationSymplectic::gauss_defect() const {
    RECORD_TIMER;
    Field3d defect(domain.size(), 1);
    if (electric.is_local()) {
        Field3d global_e;
        local_grid_.gather_field(electric, global_e);
        spmv(maxwell.divE, global_e, defect);
    } else {
        spmv(maxwell.divE, electric, defect);
    }
    // The Whitney nodal charge is the Linear shape of the shared density deposit.
    defect -= measure_charge_density(species, domain, bc_handler, ShapeType::Linear);
    if (open_) {
#pragma omp parallel for
        for (int64_t i = 0; i < defect.size(); ++i) {
            if (!gauss_nodes_[i]) {
                defect[i] = 0;
            }
        }
    }
    return defect;
}

void SimulationSymplectic::prepare_step(int timestep) {
    RECORD_TIMER;
    // A particle injected now joins the pass with the pending kick and flows of the
    // others: it enters half a step early, which a source does not notice.
    for (ParticlesArray* sp_ptr : ordered_species) {
        ParticlesArray& sp = *sp_ptr;
        // The energy before the step is not used: skip its pass over the particles.
        sp.step_state.begin_step(0);
        sp.currentOnGrid.setZero();
        sp.step_state.injection_energy =
            inject_particles_step(sp, particle_sources.at(sp.name()).injection, timestep, domain, dt_,
                                  system_config.value("co_locate_species", true));
    }
}

void SimulationSymplectic::particle_pass(std::initializer_list<symplectic::AxisFlow> flows) {
    RECORD_TIMER;
    const Field3d* kick = pending_dt_ != 0 ? &kick_field_ : nullptr;
    const Field3d* external = external_magnetic_.size() > 0 ? &external_magnetic_ : nullptr;
    bool updated_electric = false;
    for (ParticlesArray* sp_ptr : ordered_species) {
        ParticlesArray& sp = *sp_ptr;
        if (sp.is_neutral()) {
            continue;
        }
        const double previous_loss = sp.step_state.total_lost_energy();
        Field3d& current = scratch_;
        current.setZero();
        const bool all_ok = symplectic::advance_particles(sp, magnetic, external, kick, pending_dt_, flows, bc_handler,
                                                          bc_handler.path_policy(), current);
        if (!all_ok) [[unlikely]] {
            throw std::runtime_error("symplectic: " + sp.name() +
                                     " moves more than a cell per axis; restart with a smaller Dt");
        }
        local_grid_.exchange_add_current(current);
        double delta_loss = sp.step_state.total_lost_energy() - previous_loss;
        Mpi::allreduce(delta_loss, Mpi::Op::Sum);
        boundary_energy_ -= delta_loss;
        bc_handler.apply_nonperiodic_to_fields(current, FieldType::CURRENT, domain);

        // E does not enter the kinetic flows, so the deposits of all particles commute.
        electric -= current;
        blas::axpby(1.0 / dt_, current, 1.0, sp.currentOnGrid);
        updated_electric = true;
    }
    if (updated_electric) {
        local_grid_.exchange_halo(electric);
    }
}

// The wall conditions apply to E itself, not to its increment: er0 writes the
// prescribed plate values, which must not be added every step.
void SimulationSymplectic::magnetic_flow(double dt) {
    RECORD_TIMER;
    local_grid_.add_scaled_local(curlB_local_, magnetic, dt, electric);
    if (open_) {
        bc_handler.apply_nonperiodic_to_fields(electric, FieldType::ELECTRIC, domain);
    }
    local_grid_.exchange_halo(electric);
}

void SimulationSymplectic::commit_step_boundary_energy() {
    for (ParticlesArray* sp : ordered_species) {
        sp->reduce_step_state();
        const SpeciesStepState& state = sp->step_state;
        boundary_energy_ += state.injection_energy;
        if (sp->is_neutral()) {
            boundary_energy_ -= state.total_lost_energy();
        }
    }
}

void SimulationSymplectic::make_step([[maybe_unused]] int timestep) {
    RECORD_TIMER_PARAMS(timestep);
    // Xiao et al. (2015), Eq. (55): palindrome of exact Hamiltonian flows
    // Hx Hy Hz (dt/2), HB(dt/2), HE(dt), HB(dt/2), Hz Hy Hx (dt/2).
    // The particle part of HE and the last kinetic flows wait for the next step: B stays
    // fixed until its first HB, the second HB(dt/2) changes only E, and Hx(dt/2) Hx(dt/2)
    // is Hx(dt). One pass then does the pending flows and the first flows of this step.
    const double half = 0.5 * dt_;
    const double pending = 0.5 * pending_dt_;
    if (pending_dt_ == 0) {
        particle_pass({{0, half}, {1, half}, {2, half}});
    } else {
        particle_pass({{2, pending}, {1, pending}, {0, pending + half}, {1, half}, {2, half}});
    }
    advance_neutral_particles(dt_);
    field_flow();
    pending_dt_ = dt_;
    commit_step_boundary_energy();
}

void SimulationSymplectic::field_flow() {
    RECORD_TIMER;
    const double half = 0.5 * dt_;
    magnetic_flow(half);
    kick_field_ = electric;
    scratch_.setZero();
    local_grid_.apply_local(curlE_local_, kick_field_, scratch_);
    if (open_) {
        bc_handler.apply_nonperiodic_to_fields(scratch_, FieldType::MAGNETIC, domain);
    }
    blas::axpby(-dt_, scratch_, 1.0, magnetic);
    local_grid_.exchange_halo(magnetic);
    magnetic_flow(half);
}

void SimulationSymplectic::restore_kick_field() {
    RECORD_TIMER;
    // From the end state, E - dt/2 curlB B is the E between the two HB.
    scratch_.setZero();
    local_grid_.apply_local(curlB_local_, magnetic, scratch_);
    blas::axpby(1.0, electric, -0.5 * pending_dt_, scratch_);
    if (open_) {
        bc_handler.apply_nonperiodic_to_fields(scratch_, FieldType::ELECTRIC, domain);
    }
    local_grid_.exchange_halo(scratch_);
    kick_field_ = scratch_;
}

void SimulationSymplectic::synchronize() {
    RECORD_TIMER;
    if (pending_dt_ == 0) {
        return;
    }
    const double pending = 0.5 * pending_dt_;
    particle_pass({{2, pending}, {1, pending}, {0, pending}});
    pending_dt_ = 0;
}

void SimulationSymplectic::diagnostic_values(Diagnostics& values) const {
    RECORD_TIMER;
    double kinetic_before = 0;
    double kinetic = 0;
    double lost = 0;
    collect_per_species_diagnostics(values, species, kinetic_before, kinetic, lost);
    const double e = field_energy(electric);
    const double b = field_energy(magnetic);
    const double energy = kinetic + e + b;
    values.addValue("totalLostEnergy", lost);
    values.addValue("energyFieldE", e);
    values.addValue("energyFieldB", b);
    values.addValue("energyTotal", energy);
    // The lazy kinetic state lags the walls by up to half a step.
    values.addValue("energyError", energy - energy_initial_ - boundary_energy_);

    const Field3d defect = gauss_defect();
    values.addValue("gaussError", defect.data().lpNorm<Eigen::Infinity>());
    values.addValue("gaussDrift", (defect - gauss_initial_).data().lpNorm<Eigen::Infinity>());
    values.addValue("divB", symplectic::max_magnetic_divergence(domain, magnetic, &bc_handler));
}

void SimulationSymplectic::make_diagnostic(int timestep) {
    RECORD_TIMER;
    if (timestep == 0) {
        timestep = system_config.value("StartTimeStep", 0);
    }
    const bool has_external_B = external_magnetic_.size() > 0;
    const Field3d& local_imposed_B = has_external_B ? external_magnetic_ : zero_field_;
    if (!diagnostic_) {
        const bool use_local = local_grid_.use_local_storage();
        const Field3d& bind_E = use_local ? diag_electric_ : electric;
        const Field3d& bind_B = use_local ? diag_magnetic_ : magnetic;
        const Field3d& bind_zero = use_local ? diag_zero_field_ : zero_field_;
        const Field3d& bind_extB =
            use_local ? (has_external_B ? diag_external_magnetic_ : diag_zero_field_) : local_imposed_B;
        diagnostic_ = std::make_unique<Diagnostics>(species);
        outputs_ = OutputFactory::create(system_config.value("diagnostics", nlohmann::json::object()), domain, species,
                                         system_config, bind_E, bind_B, bind_zero, bind_extB);
        bool any_global = false;
        for (const std::unique_ptr<IDiagnosticOutput>& out : outputs_) {
            if (out->uses_global_fields()) {
                any_global = true;
                break;
            }
        }
        diag_uses_global_buffers_ = use_local && any_global;
        if (diag_uses_global_buffers_) {
            diag_electric_.resize(domain.size(), 3);
            diag_magnetic_.resize(domain.size(), 3);
            diag_zero_field_ = Field3d::Zero(domain.size(), 3);
            if (has_external_B) {
                local_grid_.gather_field(external_magnetic_, diag_external_magnetic_);
            }
        }
    }

    // The energies and the Gauss defect cost a pass over the particles each: measure them
    // only for a step whose values are written.
    const auto reads_values = [timestep](const std::unique_ptr<IDiagnosticOutput>& output) -> bool {
        return output->reads_values(timestep);
    };
    if (std::any_of(outputs_.begin(), outputs_.end(), reads_values)) {
        diagnostic_values(*diagnostic_);
    }

    simulation_detail::ScopedGlobalCurrents current_guard;
    simulation_detail::prepare_global_diagnostic_data(timestep, outputs_, local_grid_, diag_uses_global_buffers_,
                                                      electric, magnetic, diag_electric_, diag_magnetic_,
                                                      ordered_species, current_guard);

    const Field3d& out_E = diag_uses_global_buffers_ ? diag_electric_ : electric;
    const Field3d& out_B = diag_uses_global_buffers_ ? diag_magnetic_ : magnetic;
    const Field3d& out_zero = diag_uses_global_buffers_ ? diag_zero_field_ : zero_field_;
    const Field3d& out_extB =
        diag_uses_global_buffers_ ? (has_external_B ? diag_external_magnetic_ : diag_zero_field_) : local_imposed_B;

    DiagnosticSources sources{domain, species, out_E, out_B, out_zero, out_extB, bc_handler, SHAPE};
    sources.pending_dt = pending_dt_;
    write_diagnostics(timestep, *diagnostic_, sources, outputs_);
}

void SimulationSymplectic::finalize() {
    RECORD_TIMER;
    for (std::unique_ptr<IDiagnosticOutput>& out : outputs_) {
        out->finalize();
    }
    Simulation::finalize();
}
