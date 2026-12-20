#include "simulation_symplectic.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <stdexcept>

#include "config/field_config.h"
#include "config/symplectic_config.h"
#include "diagnostics/DensityMeasurements.h"
#include "diagnostics/DiagnosticMeasurements.h"
#include "diagnostics/EnergyMeasurements.h"
#include "diagnostics/OutputFactory.h"
#include "io/recovery.h"
#include "runtime/env_options.h"
#include "runtime/profiler.h"

#ifdef BEREN_ENABLE_CUDA
#include "simulation/symplectic/cuda/cuda_symplectic.h"
#endif

namespace {
// Read by every init(), so one process can compare host and device runs.
bool uses_device() {
    return envOptions::getenvParsed<bool>("BEREN_SYMPLECTIC_CUDA", false);
}

// The physical owner of a storage node along the periodic axes.
[[maybe_unused]] Vector3I periodic_owner(const Grid& grid, const FieldBoundaryConditions& boundaries, int i, int j,
                                         int k) {
    return {boundaries.is_periodic(0) ? grid.periodic_node_owner(i, 0) : i,
            boundaries.is_periodic(1) ? grid.periodic_node_owner(j, 1) : j,
            boundaries.is_periodic(2) ? grid.periodic_node_owner(k, 2) : k};
}

#ifdef BEREN_ENABLE_CUDA
// 1 where the wall conditions of `type` keep a free vector-field entry
// (neither zeroed nor overwritten with a prescribed value such as er0).
std::vector<unsigned char> field_mask(const Domain& domain, BoundaryConditionHandler& boundaries, FieldType type) {
    Field3d ones(domain.size(), 3), zeros(domain.size(), 3);
    ones.data().setOnes();
    zeros.setZero();
    boundaries.apply_to_fields(ones, type, domain);
    boundaries.apply_to_fields(zeros, type, domain);
    std::vector<unsigned char> mask(ones.capacity());
    for (int i = 0; i < ones.capacity(); ++i) {
        mask[i] = ones[i] != zeros[i];
    }
    return mask;
}
#endif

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
        const bool periodic = boundaries.is_periodic(axis);
        if (periodic && (open.clips(low[axis]) || open.clips(high[axis]))) {
            throw std::invalid_argument("symplectic cannot combine periodic and open boundaries on one axis");
        }
        if (!periodic && !(domain.geom.use_cylinder && axis < 2) &&
            !(open.clips(low[axis]) && open.clips(high[axis]))) {
            throw std::invalid_argument("symplectic requires each box axis to be periodic or open at both ends");
        }
    }
}

// At a wall node some of the edges in div E are constrained. The
// interior Gauss diagnostic uses only complete Yee divergence stencils.
std::vector<char> gauss_nodes(const Domain& domain, const BoundaryConditionHandler& boundaries) {
    const Vector3I size = domain.size();
    bool periodic[3] = {boundaries.is_periodic(0), boundaries.is_periodic(1), boundaries.is_periodic(2)};
    std::vector<char> interior(domain.total_size());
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
    if (!electric.data().allFinite() || !magnetic.data().allFinite()) {
        throw std::runtime_error("non-finite symplectic fields");
    }

    for (const Species::value_type& entry : species) {
        const ParticlesArray& sp = *entry.second;
        for (int cell = 0; cell < sp.size(); ++cell) {
            for (const Particle& p : sp(cell)) {
                for (int d = 0; d < 3; ++d) {
                    if (!std::isfinite(p.coord[d]) || !std::isfinite(p.velocity[d])) {
                        throw std::runtime_error("non-finite symplectic particle");
                    }
                }
                if (!domain.contains(p.coord)) {
                    throw std::runtime_error("symplectic particle outside the box");
                }
            }
        }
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
    // Recovery stores the state between steps, with the last kick and flows pending.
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
    if (uses_device()) {
        start_device();
    }
}

void SimulationSymplectic::start_device() {
    RECORD_TIMER;
#ifdef BEREN_ENABLE_CUDA
    const Grid& grid = domain.grid;
    const Geometry& geom = domain.geom;
    const symplectic_cuda::Mesh mesh{
        domain.size(),      {domain.vind(1, 0, 0, 0), domain.vind(0, 1, 0, 0), domain.vind(0, 0, 1, 0)},
        domain.cell_size(), geom.box_min,
        geom.box_max,       {bc_handler.is_periodic(0), bc_handler.is_periodic(1), bc_handler.is_periodic(2)},
        geom.use_cylinder,  geom.cyl_center,
        geom.cyl_radius};
    const MaxwellStencils stencils = assemble_maxwell_stencils(domain, bc_handler);
    const Vector3I size = domain.size();
    std::vector<int> owner(electric.capacity());
    std::vector<unsigned char> wall_buckets(open_ ? domain.total_size() : 0);
    for (int i = 0; i < size.x(); ++i) {
        for (int j = 0; j < size.y(); ++j) {
            for (int k = 0; k < size.z(); ++k) {
                const Vector3I node = periodic_owner(grid, bc_handler, i, j, k);
                for (int d = 0; d < 3; ++d) {
                    owner[domain.vind(i, j, k, d)] = domain.vind(node.x(), node.y(), node.z(), d);
                }
                if (open_) {
                    wall_buckets[domain.sind(i, j, k)] = symplectic::reaches_wall(
                        domain, bc_handler, bc_handler.path_policy(), to_node_index(Vector3I(i, j, k)));
                }
            }
        }
    }
    std::vector<unsigned char> cylinder_nodes;
    if (geom.use_cylinder) {
        cylinder_nodes.resize(std::size_t(size.x()) * size.y());
        for (int i = 0; i < size.x(); ++i) {
            for (int j = 0; j < size.y(); ++j) {
                cylinder_nodes[std::size_t(i) * size.y() + j] =
                    node_inside_cylinder_field(domain, i - GHOST_CELLS, j - GHOST_CELLS, 0);
            }
        }
    }
    unsigned clip_faces = 0;
    for (Face face : ALL_FACES) {
        if (bc_handler.path_policy().clips(face)) {
            clip_faces |= 1u << static_cast<int>(face);
        }
    }
    const std::vector<unsigned char> electric_mask = field_mask(domain, bc_handler, FieldType::ELECTRIC);
    const std::vector<unsigned char> magnetic_mask = field_mask(domain, bc_handler, FieldType::MAGNETIC);
    const std::vector<unsigned char> divergence_cells = symplectic::magnetic_divergence_cells(domain, &bc_handler);
    // field_energy sums the active range.
    const IndexRange active = bc_handler.active_range(grid);
    std::vector<unsigned char> energy_nodes(domain.total_size(), 0);
    for (int i = active.start.x(); i < active.end.x(); ++i) {
        for (int j = active.start.y(); j < active.end.y(); ++j) {
            for (int k = active.start.z(); k < active.end.z(); ++k) {
                energy_nodes[domain.sind(i, j, k)] = 1;
            }
        }
    }

    std::vector<symplectic_cuda::SpeciesInput> inputs;
    device_species_.clear();
    for (const Species::value_type& entry : species) {
        ParticlesArray& sp = *entry.second;
        if (sp.is_neutral()) {
            continue;
        }
        symplectic_cuda::SpeciesInput input{sp.charge(), sp.mass(), sp.mpw(), {}};
        for (int cell = 0; cell < sp.size(); ++cell) {
            for (const Particle& p : sp(cell)) {
                input.particles.push_back({p.coord, p.velocity});
            }
            // Release the host memory: the device keeps the particles.
            std::vector<Particle>().swap(sp(cell));
        }
        inputs.push_back(std::move(input));
        device_species_.push_back(&sp);
    }
    host_particles_current_ = false;
    const symplectic_cuda::Input input{mesh,
                                       stencils.curlE.outerIndexPtr(),
                                       stencils.curlB.outerIndexPtr(),
                                       owner.data(),
                                       electric_mask.data(),
                                       magnetic_mask.data(),
                                       open_ ? wall_buckets.data() : nullptr,
                                       geom.use_cylinder ? cylinder_nodes.data() : nullptr,
                                       clip_faces,
                                       stencils.divE.outerIndexPtr(),
                                       stencils.divE.innerIndexPtr(),
                                       stencils.divE.valuePtr(),
                                       energy_nodes.data(),
                                       divergence_cells.data(),
                                       electric.data().data(),
                                       magnetic.data().data(),
                                       kick_field_.data().data(),
                                       external_magnetic_.capacity() > 0 ? external_magnetic_.data().data() : nullptr};
    device_ = std::make_shared<symplectic_cuda::State>(input, inputs);
    std::cout << "Symplectic CUDA: " << device_species_.size() << " charged species on the device\n";
#else
    throw std::invalid_argument("BEREN_SYMPLECTIC_CUDA requires a build with ENABLE_CUDA=ON");
#endif
}

void SimulationSymplectic::download_device_fields() {
#ifdef BEREN_ENABLE_CUDA
    RECORD_TIMER;
    device_->download_fields(electric.data().data(), magnetic.data().data());
    for (int i = 0; i < std::ssize(device_species_); ++i) {
        device_->download_current(i, device_species_[i]->currentOnGrid.data().data());
    }
#endif
}

void SimulationSymplectic::download_device_particles() {
#ifdef BEREN_ENABLE_CUDA
    RECORD_TIMER;
    if (host_particles_current_) {
        return;
    }
    std::vector<symplectic_cuda::Particle> snapshot;
    for (int i = 0; i < std::ssize(device_species_); ++i) {
        ParticlesArray& sp = *device_species_[i];
        device_->download_particles(i, snapshot);
        for (int cell = 0; cell < sp.size(); ++cell) {
            sp(cell).clear();
        }
        for (const symplectic_cuda::Particle& p : snapshot) {
            sp.add_particle(Particle(p.position, p.velocity));
        }
    }
    host_particles_current_ = true;
#endif
}

void SimulationSymplectic::init_fields() {
    RECORD_TIMER;
    validate_boundaries(domain, bc_handler);
    open_ = bc_handler.path_policy().active();
    if (open_) {
        gauss_nodes_ = gauss_nodes(domain, bc_handler);
    }

    // The periodic Yee operators update every stored image of a node alike,
    // so the fields never need a separate ghost exchange.
    const nlohmann::json config = system_config.value("Symplectic", nlohmann::json::object());
    synchronous_diagnostics_ = config.value("synchronous_diagnostics", false);
    maxwell.init(assemble_maxwell_stencils(domain, bc_handler));

    electric = Field3d::Zero(domain.size(), 3);
    magnetic = Field3d::Zero(domain.size(), 3);
    zero_field_ = Field3d::Zero(domain.size(), 3);
    scratch_ = Field3d::Zero(domain.size(), 3);
    kick_field_ = Field3d::Zero(domain.size(), 3);

    if (system_config.value("StartFromTime", 0.0) > 0) {
        read_fields_from_recovery(electric, magnetic);
    } else {
        const Vector3R e = initial_symplectic_vector(config, "initial_electric");
        const Vector3R b = initial_symplectic_vector(config, "initial_magnetic");
#pragma omp parallel for schedule(static)
        for (int i = 0; i < electric.capacity(); ++i) {
            electric[i] = e[i % 3];
            magnetic[i] = b[i % 3];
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
    // The physical owners define the ghost images, also of a checkpoint.
    bc_handler.copy_periodic_nodes(electric, domain);
    bc_handler.copy_periodic_nodes(magnetic, domain);
    if (open_) {
        bc_handler.apply_to_fields(electric, FieldType::ELECTRIC, domain);
        bc_handler.apply_to_fields(magnetic, FieldType::MAGNETIC, domain);
    }

    // A prescribed coil field: it rotates the particles, but stays out of the field
    // energy and of the Maxwell flows.
    if (std::unique_ptr<MagneticFieldConfig> external = create_magnetic_field_config(system_config, "ExternalFieldB")) {
        external_magnetic_ = Field3d::Zero(domain.size(), 3);
        external->apply(external_magnetic_, domain);
        if (!external_magnetic_.data().allFinite()) {
            throw std::invalid_argument("non-finite symplectic ExternalFieldB");
        }
        bc_handler.copy_periodic_nodes(external_magnetic_, domain);
        // The Poisson bracket needs div B = 0: a periodic run refuses a field without it, an
        // open run reports it on the solved cells.
        const double divergence =
            symplectic::max_magnetic_divergence(domain, external_magnetic_, open_ ? &bc_handler : nullptr);
        if (!open_ && divergence > 1e-12) {
            throw std::invalid_argument("periodic symplectic runs require discretely divergence-free ExternalFieldB");
        }
        if (open_) {
            std::cout << "symplectic: max |div B| of ExternalFieldB on the solved cells " << divergence << std::endl;
        }
    } else if (system_config.contains("ExternalFieldB") && !system_config.at("ExternalFieldB").empty()) {
        throw std::invalid_argument("invalid symplectic ExternalFieldB");
    }
}

double SimulationSymplectic::field_energy(const Field3d& field) const {
    return 0.5 * dot_product_sum(field, field, bc_handler.active_range(domain.grid));
}

Field3d SimulationSymplectic::gauss_defect() const {
    RECORD_TIMER;
    Field3d defect(domain.size(), 1);
    // The Whitney nodal charge is the Linear shape of the shared density deposit.
#ifdef BEREN_ENABLE_CUDA
    if (device_) {
        device_->download_electric_divergence(defect.data().data());
        Field3d charge(domain.size(), 1);
        device_->download_charge_density(charge.data().data());
        bc_handler.apply_to_fields(charge, FieldType::DENSITY, domain);
        defect -= charge;
    } else
#endif
    {
        spmv(maxwell.divE, electric, defect);
        defect -= measure_charge_density(species, domain, bc_handler, ShapeType::Linear);
    }
    if (open_) {
#pragma omp parallel for
        for (int i = 0; i < defect.capacity(); ++i) {
            if (!gauss_nodes_[i]) {
                defect[i] = 0;
            }
        }
    }
    return defect;
}

void SimulationSymplectic::prepare_step(int timestep) {
    RECORD_TIMER;
    // A charged particle injected now is born at the start of the step: the pass gives it
    // the flows of this step alone, without the pending kick and flows of the last one.
    for (const Species::value_type& entry : species) {
        ParticlesArray& sp = *entry.second;
        // The energy before the step is not used: skip its pass over the particles.
        sp.step_state.begin_step(0);
        sp.currentOnGrid.setZero();
        const std::vector<ParticlesArray*>::const_iterator resident =
            std::find(device_species_.cbegin(), device_species_.cend(), &sp);
        [[maybe_unused]] const bool on_device = resident != device_species_.cend();
        const bool charged = !sp.is_neutral();
        std::vector<Particle>& injected = newborn_[sp.name()];
        injected.clear();
        sp.step_state.injection_energy = inject_particles_step(
            sp, particle_sources.at(sp.name()).injection, timestep, domain, dt_,
            system_config.value("co_locate_species", true), charged ? &injected : nullptr, !charged);
#ifdef BEREN_ENABLE_CUDA
        if (on_device) {
            std::vector<symplectic_cuda::Particle> upload;
            upload.reserve(injected.size());
            for (const Particle& p : injected) {
                upload.push_back({p.coord, p.velocity});
            }
            device_->inject_particles(static_cast<int>(resident - device_species_.cbegin()), upload);
            injected.clear();
        }
#endif
    }
#ifdef BEREN_ENABLE_CUDA
    if (device_) {
        device_->zero_currents();
    }
#endif
    host_particles_current_ = !device_;
}

void SimulationSymplectic::particle_pass(const std::vector<symplectic::AxisFlow>& flows,
                                         const std::vector<symplectic::AxisFlow>& newborn_flows) {
    RECORD_TIMER;
#ifdef BEREN_ENABLE_CUDA
    if (device_) {
        std::vector<symplectic_cuda::Flow> device_flows, device_newborn_flows;
        for (const symplectic::AxisFlow& flow : flows) {
            device_flows.push_back({flow.axis, flow.dt});
        }
        for (const symplectic::AxisFlow& flow : newborn_flows) {
            device_newborn_flows.push_back({flow.axis, flow.dt});
        }
        if (!device_->particle_pass(pending_dt_, device_flows, dt_, device_newborn_flows)) [[unlikely]] {
            throw std::runtime_error("symplectic: a particle moves more than a cell per axis; reduce Dt");
        }
        for (int i = 0; i < std::ssize(device_species_); ++i) {
            const symplectic_cuda::Losses losses = device_->losses(i);
            for (Face face : ALL_FACES) {
                const int f = static_cast<int>(face);
                if (losses.count[f] == 0) {
                    continue;
                }
                BoundaryStepEvents& wall = device_species_[i]->step_state.boundary[face];
                wall.lost_energy += losses.energy[f];
                wall.lost_count += losses.count[f];
            }
        }
        host_particles_current_ = false;
        return;
    }
#endif
    const Field3d* kick = pending_dt_ != 0 ? &kick_field_ : nullptr;
    for (const Species::value_type& entry : species) {
        ParticlesArray& sp = *entry.second;
        if (sp.is_neutral()) {
            continue;
        }
        advance_charged(sp, kick, flows);
        std::vector<Particle>& born = newborn_[sp.name()];
        if (born.empty()) {
            continue;
        }
        // The newborn pass alone over the buckets, then back with the others.
        std::vector<std::vector<Particle>> others(sp.size());
        for (int cell = 0; cell < sp.size(); ++cell) {
            others[cell].swap(sp(cell));
        }
        sp.add_particles(born);
        born.clear();
        advance_charged(sp, nullptr, newborn_flows);
        for (int cell = 0; cell < sp.size(); ++cell) {
            others[cell].insert(others[cell].end(), sp(cell).begin(), sp(cell).end());
            others[cell].swap(sp(cell));
        }
    }
}

void SimulationSymplectic::advance_charged(ParticlesArray& sp, const Field3d* kick,
                                           const std::vector<symplectic::AxisFlow>& flows) {
    const Field3d* external = external_magnetic_.capacity() > 0 ? &external_magnetic_ : nullptr;
    Field3d& current = scratch_;
    current.setZero();
    if (!symplectic::advance_particles(sp, magnetic, external, kick, pending_dt_, flows, bc_handler,
                                       bc_handler.path_policy(), current)) [[unlikely]] {
        throw std::runtime_error("symplectic: " + sp.name() + " moves more than a cell per axis; reduce Dt");
    }
    bc_handler.apply_to_fields(current, FieldType::CURRENT, domain);

    // E does not enter the kinetic flows, so the deposits of all particles commute.
    electric -= current;
    blas::axpby(1.0 / dt_, current, 1.0, sp.currentOnGrid);
}

void SimulationSymplectic::apply_curl(const ThreadPartitionedSparseMatrix<double>& curl, const Field3d& field,
                                      FieldType result) {
    spmv(curl, field, scratch_);
    if (open_) {
        bc_handler.apply_to_fields(scratch_, result, domain);
    }
}

// The wall conditions apply to E itself, not to its increment: er0 writes the
// prescribed plate values, which must not be added every step.
void SimulationSymplectic::magnetic_flow(double dt) {
    RECORD_TIMER;
    spmv(maxwell.curlB, magnetic, scratch_);
    blas::axpby(dt, scratch_, 1.0, electric);
    if (open_) {
        bc_handler.apply_to_fields(electric, FieldType::ELECTRIC, domain);
    }
}

void SimulationSymplectic::make_step([[maybe_unused]] int timestep) {
    RECORD_TIMER_PARAMS(timestep);
    // Xiao et al. (2015), Eq. (55): palindrome of exact Hamiltonian flows
    // Hx Hy Hz (dt/2), HB(dt/2), HE(dt), HB(dt/2), Hz Hy Hx (dt/2).
    // The particle part of HE and the last kinetic flows wait for the next step: B stays
    // fixed until its first HB, the second HB(dt/2) changes only E, and Hx(dt/2) Hx(dt/2)
    // is Hx(dt). One pass then does the pending flows and the first flows of this step.
    const double half = 0.5 * dt_, pending = 0.5 * pending_dt_;
    std::vector<symplectic::AxisFlow> flows;
    if (pending_dt_ != 0) {
        flows = {{2, pending}, {1, pending}};
    }
    flows.insert(flows.end(), {{0, pending + half}, {1, half}, {2, half}});
    particle_pass(flows, {{0, half}, {1, half}, {2, half}});
    advance_neutral_particles(dt_);
    field_flow();
    pending_dt_ = dt_;
    for (const Species::value_type& entry : species) {
        boundary_energy_ += entry.second->step_state.injection_energy;
    }
    boundary_energy_ -= wall_losses();
}

void SimulationSymplectic::complete_pending() {
    if (pending_dt_ == 0) {
        return;
    }
    const double pending = 0.5 * pending_dt_, lost = wall_losses();
    particle_pass({{2, pending}, {1, pending}, {0, pending}});
    boundary_energy_ -= wall_losses() - lost;
    pending_dt_ = 0;
}

double SimulationSymplectic::wall_losses() const {
    double lost = 0;
    for (const Species::value_type& entry : species) {
        for (const std::pair<const Face, BoundaryStepEvents>& face : entry.second->step_state.boundary) {
            lost += face.second.lost_energy;
        }
    }
    return lost;
}

void SimulationSymplectic::field_flow() {
    RECORD_TIMER;
#ifdef BEREN_ENABLE_CUDA
    if (device_) {
        device_->field_flow(dt_);
        return;
    }
#endif
    const double half = 0.5 * dt_;
    magnetic_flow(half);
    kick_field_ = electric;
    apply_curl(maxwell.curlE, kick_field_, FieldType::MAGNETIC);
    blas::axpby(-dt_, scratch_, 1.0, magnetic);
    magnetic_flow(half);
}

void SimulationSymplectic::restore_kick_field() {
    RECORD_TIMER;
    // From the end state, E - dt/2 curlB B is the E between the two HB.
    spmv(maxwell.curlB, magnetic, scratch_);
    blas::axpby(1.0, electric, -0.5 * pending_dt_, scratch_);
    if (open_) {
        bc_handler.apply_to_fields(scratch_, FieldType::ELECTRIC, domain);
    }
    kick_field_ = scratch_;
}

void SimulationSymplectic::synchronize() {
    RECORD_TIMER;
    if (pending_dt_ == 0) {
        return;
    }
    complete_pending();
    if (device_) {
        download_device_fields();
        download_device_particles();
    }
}

void SimulationSymplectic::diagnostic_values(Diagnostics& values) const {
    RECORD_TIMER;
    double kinetic_before = 0, kinetic = 0, lost = 0;
    // The device species measure their moments without a particle snapshot.
    std::map<std::string, ParticleMoments> moments;
#ifdef BEREN_ENABLE_CUDA
    for (const Species::value_type& entry : species) {
        const std::vector<ParticlesArray*>::const_iterator resident =
            std::find(device_species_.cbegin(), device_species_.cend(), entry.second.get());
        if (resident == device_species_.cend()) {
            moments[entry.first] = entry.second->diagnostic_moments();
        } else {
            const int index = static_cast<int>(resident - device_species_.cbegin());
            moments[entry.first] = {device_->kinetic_components(index), device_->particle_count(index)};
        }
    }
#endif
    collect_per_species_diagnostics(values, species, kinetic_before, kinetic, lost, device_ ? &moments : nullptr);
    double e = 0, b = 0, divergence = 0;
#ifdef BEREN_ENABLE_CUDA
    if (device_) {
        const symplectic_cuda::FieldValues device_values = device_->field_values();
        e = device_values.electric_energy;
        b = device_values.magnetic_energy;
        divergence = device_values.magnetic_divergence;
    } else
#endif
    {
        e = field_energy(electric);
        b = field_energy(magnetic);
        divergence = symplectic::max_magnetic_divergence(domain, magnetic, &bc_handler);
    }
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
    values.addValue("divB", divergence);
}

void SimulationSymplectic::make_diagnostic(int timestep) {
    RECORD_TIMER;
    if (timestep == 0) {
        timestep = system_config.value("StartTimeStep", 0);
    }
    const Field3d& imposed_B = external_magnetic_.capacity() > 0 ? external_magnetic_ : zero_field_;
    if (!diagnostic_) {
        diagnostic_ = std::make_unique<Diagnostics>(species);
        outputs_ = OutputFactory::create(system_config.value("diagnostics", nlohmann::json::object()), domain, species,
                                         system_config, electric, magnetic, zero_field_, imposed_B);
    }

    // The energies and the Gauss defect cost a pass over the particles each: measure them
    // only for a step whose values are written.
    bool values_read = false, fields_read = false;
    for (const std::unique_ptr<IDiagnosticOutput>& out : outputs_) {
        values_read = values_read || out->reads_values(timestep);
        fields_read = fields_read || out->reads_fields(timestep);
    }
    // "Symplectic": {"synchronous_diagnostics": true}: such a step completes its pending
    // flows, so that the energies and moments belong to one time. The next step then has
    // no pending part, and the run stays the same up to round-off.
    if (synchronous_diagnostics_ && (values_read || fields_read)) {
        complete_pending();
    }
    // The device copies its fields and currents for the outputs that read them, and the
    // particles on request.
    std::function<void()> synchronize_particles;
    if (device_) {
        if (fields_read) {
            download_device_fields();
        }
        synchronize_particles = std::bind_front(&SimulationSymplectic::download_device_particles, this);
    }
    if (values_read) {
        diagnostic_values(*diagnostic_);
    }

    DiagnosticSources sources{domain, species, electric, magnetic, zero_field_, imposed_B, bc_handler, SHAPE};
    sources.pending_dt = pending_dt_;
    write_diagnostics(timestep, *diagnostic_, sources, outputs_, synchronize_particles);
}

void SimulationSymplectic::finalize() {
    RECORD_TIMER;
    for (std::unique_ptr<IDiagnosticOutput>& out : outputs_) {
        out->finalize();
    }
    Simulation::finalize();
}
