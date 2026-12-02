#include "simulation_symplectic.h"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

#include "config/field_config.h"
#include "config/symplectic_config.h"
#include "diagnostics/DensityMeasurements.h"
#include "diagnostics/DiagnosticMeasurements.h"
#include "diagnostics/OutputFactory.h"
#include "io/recovery.h"
#include "runtime/profiler.h"

namespace {
// The kernels index by position without checks: reject bad input once, before stepping.
void validate_initial_state(const Domain& domain, const Species& species, const Field3d& electric,
                            const Field3d& magnetic) {
    RECORD_TIMER;
    if (!electric.data().allFinite() || !magnetic.data().allFinite())
        throw std::runtime_error("non-finite symplectic fields");

    for (const Species::value_type& entry : species) {
        const ParticlesArray& sp = *entry.second;
        for (int cell = 0; cell < sp.size(); ++cell)
            for (const Particle& p : sp(cell)) {
                for (int d = 0; d < 3; ++d)
                    if (!std::isfinite(p.coord[d]) || !std::isfinite(p.velocity[d]))
                        throw std::runtime_error("non-finite symplectic particle");
                if (!domain.contains(p.coord))
                    throw std::runtime_error("symplectic particle outside periodic box");
            }
    }
}
}   // namespace

void SimulationSymplectic::init() {
    RECORD_TIMER;
    validate_symplectic_config(system_config, particles_config);
    Simulation::init();
    validate_initial_state(domain, species, electric, magnetic);

    if (symplectic::max_magnetic_divergence(domain, magnetic) > 1e-12)
        throw std::invalid_argument("symplectic requires divergence-free initial B");

    for (const Species::value_type& entry : species) entry.second->currentOnGrid.setZero();
    // Recovery stores the state between steps, with the last kick and flows pending.
    if (system_config.value("StartFromTime", 0) > 0)
        pending_dt_ = dt_;
    gauss_initial_ = gauss_defect();
    energy_initial_ = field_energy(electric) + field_energy(magnetic);
    for (const Species::value_type& entry : species) energy_initial_ += entry.second->get_kinetic_energy();
}

void SimulationSymplectic::init_fields() {
    RECORD_TIMER;
    // The handler also knows the axes that the configuration omits.
    for (int axis = 0; axis < 3; ++axis)
        if (!bc_handler.is_periodic(axis))
            throw std::invalid_argument("symplectic requires three periodic axes");

    // The periodic Yee operators update every stored image of a node alike,
    // so the fields never need a separate ghost exchange.
    maxwell.init(assemble_maxwell_stencils(domain, bc_handler));

    electric = Field3d::Zero(domain.size(), 3);
    magnetic = Field3d::Zero(domain.size(), 3);
    zero_field_ = Field3d::Zero(domain.size(), 3);
    scratch_ = Field3d::Zero(domain.size(), 3);
    kick_field_ = Field3d::Zero(domain.size(), 3);

    if (system_config.value("StartFromTime", 0) > 0) {
        read_fields_from_recovery(electric, magnetic);
        return;
    }
    const nlohmann::json config = system_config.value("Symplectic", nlohmann::json::object());
    const Vector3R e = initial_symplectic_vector(config, "initial_electric");
    const Vector3R b = initial_symplectic_vector(config, "initial_magnetic");
#pragma omp parallel for schedule(static)
    for (int i = 0; i < electric.capacity(); ++i) {
        electric[i] = e[i % 3];
        magnetic[i] = b[i % 3];
    }
    // Self-consistent perturbation of a fresh run on top of the uniform fields, e.g. a wave.
    if (std::unique_ptr<ElectricFieldConfig> perturbation =
            create_electric_field_config(system_config, "InitialFieldE"))
        perturbation->apply(electric, domain);
    if (std::unique_ptr<MagneticFieldConfig> perturbation =
            create_magnetic_field_config(system_config, "InitialFieldB"))
        perturbation->apply(magnetic, domain);
}

double SimulationSymplectic::field_energy(const Field3d& field) const {
    return 0.5 * dot_product_sum(field, field, bc_handler.active_range(domain.grid));
}

Field3d SimulationSymplectic::gauss_defect() const {
    RECORD_TIMER;
    Field3d defect(domain.size(), 1);
    spmv(maxwell.divE, electric, defect);
    // The Whitney nodal charge is the Linear shape of the shared density deposit.
    defect -= measure_charge_density(species, domain, bc_handler, ShapeType::Linear);
    return defect;
}

void SimulationSymplectic::prepare_step(int) {
    RECORD_TIMER;
    for (const Species::value_type& entry : species) entry.second->currentOnGrid.setZero();
}

void SimulationSymplectic::particle_pass(const std::vector<symplectic::AxisFlow>& flows) {
    RECORD_TIMER;
    const Field3d* kick = nullptr;
    if (pending_dt_ != 0) {
        // E between the two HB(dt/2) of the pending step: B has not changed since.
        spmv(maxwell.curlB, magnetic, kick_field_);
        blas::axpby(1.0, electric, -0.5 * pending_dt_, kick_field_);
        kick = &kick_field_;
    }
    for (const Species::value_type& entry : species) {
        ParticlesArray& sp = *entry.second;
        if (sp.is_neutral())
            continue;
        Field3d& current = scratch_;
        current.setZero();
        if (!symplectic::advance_particles(sp, magnetic, kick, pending_dt_, flows, bc_handler, current)) [[unlikely]] {
            std::cerr << "symplectic: " << sp.name() << " moves more than a cell per axis; reduce Dt" << std::endl;
            std::abort();
        }
        bc_handler.apply_to_fields(current, FieldType::CURRENT, domain);

        // E does not enter the kinetic flows, so the deposits of all particles commute.
        electric -= current;
        blas::axpby(1.0 / dt_, current, 1.0, sp.currentOnGrid);
    }
}

void SimulationSymplectic::magnetic_flow(double dt) {
    RECORD_TIMER;
    spmv(maxwell.curlB, magnetic, scratch_);
    blas::axpby(dt, scratch_, 1.0, electric);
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
    if (pending_dt_ != 0)
        flows = {{2, pending}, {1, pending}};
    flows.insert(flows.end(), {{0, pending + half}, {1, half}, {2, half}});
    particle_pass(flows);
    advance_neutral_particles(dt_);

    magnetic_flow(half);
    spmv(maxwell.curlE, electric, scratch_);
    blas::axpby(-dt_, scratch_, 1.0, magnetic);
    magnetic_flow(half);
    pending_dt_ = dt_;
}

void SimulationSymplectic::synchronize() {
    RECORD_TIMER;
    if (pending_dt_ == 0)
        return;
    const double pending = 0.5 * pending_dt_;
    particle_pass({{2, pending}, {1, pending}, {0, pending}});
    pending_dt_ = 0;
}

void SimulationSymplectic::diagnostic_values(Diagnostics& values) const {
    RECORD_TIMER;
    double energy = 0;
    for (const Species::value_type& entry : species) {
        const double kinetic = entry.second->get_kinetic_energy();
        values.addValue(entry.first, kinetic);
        values.addValue(entry.first + "Particles", static_cast<double>(entry.second->get_total_num_of_particles()));
        energy += kinetic;
    }
    const double e = field_energy(electric), b = field_energy(magnetic);
    energy += e + b;
    values.addValue("energyFieldE", e);
    values.addValue("energyFieldB", b);
    values.addValue("energyTotal", energy);
    values.addValue("energyError", energy - energy_initial_);

    const Field3d defect = gauss_defect();
    values.addValue("gaussError", defect.data().lpNorm<Eigen::Infinity>());
    values.addValue("gaussDrift", (defect - gauss_initial_).data().lpNorm<Eigen::Infinity>());
    values.addValue("divB", symplectic::max_magnetic_divergence(domain, magnetic));
}

void SimulationSymplectic::make_diagnostic(int timestep) {
    RECORD_TIMER;
    if (timestep == 0)
        timestep = system_config.value("StartTimeStep", 0);
    if (!diagnostic_) {
        diagnostic_ = std::make_unique<Diagnostics>(species);
        outputs_ = OutputFactory::create(system_config.value("diagnostics", nlohmann::json::object()), domain, species,
                                         system_config, electric, magnetic, zero_field_, zero_field_);
    }

    // The energies and the Gauss defect cost a pass over the particles each: measure them
    // only for a step whose values are written.
    bool values_read = false;
    for (const std::unique_ptr<IDiagnosticOutput>& out : outputs_)
        values_read = values_read || out->reads_values(timestep);
    if (values_read)
        diagnostic_values(*diagnostic_);

    write_diagnostics(timestep, *diagnostic_,
                      {domain, species, electric, magnetic, zero_field_, zero_field_, bc_handler, SHAPE}, outputs_);
}

void SimulationSymplectic::finalize() {
    RECORD_TIMER;
    for (std::unique_ptr<IDiagnosticOutput>& out : outputs_) out->finalize();
    Simulation::finalize();
}
