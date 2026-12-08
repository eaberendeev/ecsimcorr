#pragma once

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/SparseLU>
#include <algorithm>
#include <amgcl/adapter/eigen.hpp>
#include <amgcl/amg.hpp>
#include <amgcl/backend/builtin.hpp>
#include <amgcl/coarsening/smoothed_aggregation.hpp>
#include <amgcl/make_solver.hpp>
#include <amgcl/relaxation/spai0.hpp>
#include <amgcl/solver/cg.hpp>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <numeric>
#include <utility>
#include <vector>

AMGCL_USE_EIGEN_VECTORS_WITH_BUILTIN_BACKEND();

#include "algorithms_eccapfim.h"
#include "block_jacobi.h"
#include "diagnostics/Diagnostic.h"
#include "diagnostics/IDiagnosticOutput.h"
#include "diagnostics/SpeciesMomentSource.h"
#include "fields/Damping.h"
#include "mass_system.h"
#include "simulation/ecsim/field_system.h"
#include "simulation/simulation.h"

// x^n, v^n, E^n and B^n are integer-time states. Only an accepted nonlinear
// solution changes particles and En/Bn; iteration storage is step-local.
class SimulationEccapfim : public Simulation {
   public:
    // Field momentum sum E x B over the cells, with E and B averaged to the
    // cell centres from their Yee positions (exact for uniform fields).
    Vector3R field_momentum(const Field3d& electric, const Field3d& magnetic) const;
    using Simulation::Simulation;
    ~SimulationEccapfim() override;
    void init() override;
    void init_fields() override;
    void init_operators();

    // The implicit deposit uses the quadratic longitudinal shape.
    ShapeType diagnostic_density_shape() const override {
        return ShapeType::Quadratic;
    }

    void prepare_step(int timestep) override;
    void make_step(int timestep) override;
    void make_diagnostic(int timestep) override;
    void finalize() override;

    // Nodal charge density of the charged species, as deposited by the scheme.
    void collect_charge_density(Field3d& field) const;

    Field3d fieldE;
    Field3d fieldEn;
    Field3d fieldEp;
    Field3d fieldB;
    Field3d fieldBn;
    Field3d fieldBHalf;
    Field3d fieldBInit;
    Field3d fieldE_external;
    Field3d fieldJ;
    double nonlinear_residual = 0;
    int nonlinear_iterations = 0;

   protected:
    using Vector = Eigen::VectorXd;

    // ---- Particles: sources J[E_h, B_h] of one field iterate ---------------
    // The default implementation is the kinetic ECCAPFIM backend;
    // drift-kinetic/hybrid schemes override the hooks and reuse the Maxwell
    // operator and the nonlinear solvers.
    virtual void begin_nonlinear_step();
    virtual void evaluate_current(const Field3d& electric, const Field3d& magnetic);
    virtual void accept_nonlinear_step();

    virtual double extra_kinetic_energy() const {
        return 0.0;
    }

    virtual double extra_previous_kinetic_energy() const {
        return 0.0;
    }

    // Work dt E_external . J of sources not stored in `species`.
    virtual double extra_external_work() const {
        return 0.0;
    }

    // Energy carried out through the walls by species kept outside `species`
    // (absorbed guiding centres) during the accepted step.
    virtual double extra_lost_energy() const {
        return 0.0;
    }

    // Part of the boundary work of prescribed E (er0) that `fieldJ` does not
    // show: the guiding centres gain M . dB = dt M . curl_E E_h, while
    // `fieldJ` carries curl_B M, and the two curls are not adjoint on the
    // prescribed layer. Returns dt (M . curl_E E_h - E_h . curl_B M).
    virtual double extra_dirichlet_work() const {
        return 0.0;
    }

    // Momentum of species kept outside `species` (guiding centres) at the accepted step.
    virtual Vector3R extra_momentum() const {
        return Vector3R(0, 0, 0);
    }

    // Grid moments of species kept outside `species` (guiding centres) for the
    // density, current and pressure outputs; none for the kinetic scheme.
    virtual const MomentSources* extra_moment_sources() const {
        return nullptr;
    }

    virtual void add_extra_diagnostics(Diagnostics&) {
    }

    // Mass matrix of the markers kept outside `species`: flag their storage
    // cells (the rows the response L covers), then add their response to
    // field_system_.L. None for the kinetic scheme.
    virtual void mark_extra_mass_cells(Array3D<int8_t>&) const {
    }

    virtual void add_extra_mass_response(const Field3d&) {
    }

    struct ParticleIteration {
        ParticlesArray* species;   // x^n, v^n: unchanged until accept_particles
        Array3D<std::vector<Particle>> trial;
        Array3D<std::vector<algorithmsECCAPFIM::OrbitBoundaryEvents>> events;
        Field3d current;
        bool warm = false;   // `trial` holds orbits of a previous field iterate
    };

    using ParticleIterations = std::map<std::string, ParticleIteration>;
    // Snapshots live only inside make_step; no iterative state is needed in recovery.
    ParticleIterations save_particles();
    void push_particles_and_deposit_current(ParticleIterations& states, const Field3d& electric,
                                            const Field3d& magnetic);
    void accept_particles(ParticleIterations& states);
    ParticleIterations kinetic_states_;
    std::vector<Field3d> kinetic_thread_current_;   // per-thread kinetic current of one push

    // ---- Reduced field unknowns (independent Yee nodes) ---------------------
    int reduced_dof(int i, int j, int k, int component) const;
    Vector pack(const Field3d& field) const;
    void unpack(const Vector& vector, Field3d& field) const;
    Vector pack6(const Field3d& electric, const Field3d& magnetic) const;
    void unpack6(const Vector& vector, Field3d& electric, Field3d& magnetic) const;
    IndexRange unknown_range_;
    // 1 on free E DOFs, 0 on masked and prescribed (er0) ones, on storage.
    // Residuals and corrections are multiplied by it; iterates get the
    // prescribed values from bc_handler.apply_to_fields.
    Field3d electric_mask_;
    bool has_dirichlet_ = false;
    Vector electric_free_;
    Field3d density_free_;
    EcsimFieldSystem field_system_;
    Eigen::SparseMatrix<double> maxwell_;   // I + dt^2/4 curl_B curl_E on the unknowns

    // ---- E-only solve (B^n in the Lorentz force), eccapfim_coupled_fields.cpp for E+B
    void solve_electric_field();
    Operator maxwell_row_;   // maxwell_ by rows
    Eigen::ConjugateGradient<Eigen::SparseMatrix<double>, Eigen::Lower | Eigen::Upper> maxwell_solver_;
    Eigen::ConjugateGradient<Eigen::SparseMatrix<double>, Eigen::Lower, Eigen::IncompleteCholesky<double>>
        maxwell_ic_solver_;
    using AmgBackend = amgcl::backend::builtin<double>;
    using AmgPreconditioner = amgcl::amg<AmgBackend, amgcl::coarsening::smoothed_aggregation, amgcl::relaxation::spai0>;
    using AmgSolver = amgcl::make_solver<AmgPreconditioner, amgcl::solver::cg<AmgBackend>>;
    std::unique_ptr<AmgSolver> amgcl_solver_;
    using BlockJacobiSolver = Eigen::ConjugateGradient<Eigen::SparseMatrix<double>, Eigen::Lower | Eigen::Upper,
                                                       eccapfim::BlockJacobi<Eigen::SparseMatrix<double>>>;
    BlockJacobiSolver maxwell_block_solver_;
    bool use_ic_ = false;
    bool use_amgcl_ = false;
    bool use_block_jacobi_ = false;
    bool use_ngmres_ = false;
    size_t amgcl_iterations_ = 0;
    double amgcl_error_ = 0;
    double absolute_tolerance_ = 1e-10;
    double relative_tolerance_ = 1e-10;
    double particle_tolerance_ = 1e-12;
    double mixing_ = 0.5;
    int max_iterations_ = 200;
    int history_ = 6;
    int particle_iterations_ = 100;

    // ---- Coupled E_h, B_h solve (eccapfim_coupled_fields.cpp) ---------------
    // Anderson and NGMRES use the mass matrix as nonlinear preconditioner.
    enum class CoupledSolver { Anderson, Ngmres, NewtonKrylov };
    void solve_fields_coupled();
    Vector coupled_residual(const Vector& state);
    // Returns false if not converged in coupled_max_outer iterations; `state`
    // and `residual` are then the last evaluated iterate.
    bool solve_fields_anderson(Vector& state, Vector& residual);
    // Throws with the residual, tolerance and iteration count of the last solve.
    [[noreturn]] void throw_unconverged(const std::string& solver, double tolerance) const;
    // `initial_norm`: |F| of the first iterate of the step, for the relative tolerance.
    // Returns false if not converged; `state` and `residual` are then the last iterate.
    bool solve_fields_ngmres(Vector& state, Vector& residual, double initial_norm, int max_outer);
    // Accepts an unconverged solve within accept_rtol_ (logged and counted), throws otherwise.
    void accept_or_throw(const std::string& solver, double initial_norm);
    void solve_fields_newton_krylov(Vector& state, Vector& residual);
    Vector jacobian_vector(const Vector& state, const Vector& direction, const Vector& base_residual);
    Vector gmres(const Vector& state, const Vector& rhs, int& iterations, bool& ok);
    // y = P^{-1} v, P = [[I + dt/2 M_p, -dt/2 curl_B], [dt/2 curl_E, I]].
    Vector apply_right_preconditioner(const Vector& vector);
    void check_mass_matrix(const Vector& state, const Vector& residual);
    bool coupled_fields_ = false;
    CoupledSolver coupled_solver_ = CoupledSolver::NewtonKrylov;
    double coupled_atol_ = 1e-10;
    double coupled_rtol_ = 1e-10;
    int coupled_max_outer_ = 100;
    // Eccapfim.anderson_stall: Anderson stops after this many iterations
    // without halving its best residual (0: only at coupled_max_outer). A
    // particle that is absorbed at one iterate and kept at the next leaves a
    // residual floor no iteration removes.
    int anderson_stall_ = 10;
    // Eccapfim.fallback_max_outer: NGMRES iterations after a failed Anderson.
    int fallback_max_outer_ = 10;
    int coupled_gmres_restart_ = 20;
    int coupled_gmres_max_ = 60;
    // Eccapfim.accept_rtol: an unconverged step with |F| <= atol + accept_rtol |F_0|
    // is accepted instead of stopping the run (0: never).
    double accept_rtol_ = 0.0;
    long accepted_unconverged_ = 0;   // steps accepted that way since the start
    int coupled_history_ = 30;
    int residual_evaluations_ = 0;   // particle pushes in the last step
    // Inexact orbits (Eccapfim.inexact_orbits = eta_max > 0): the next field
    // evaluation solves the orbits to the relative tolerance
    // min(eta_max, rho^2) |F| / |F_0| (at most 1e-3), with |F| the residual of
    // the latest iterate, |F_0| that of the first one and rho = |F| / |F_prev|
    // the observed contraction (Eisenstat & Walker), or to the configured
    // tolerance if that is looser. Far from the solution the particles stop
    // after one or two iterations; a fast field iteration gets accurate
    // orbits. 0: always the configured tolerances. Default 0.1: the trap
    // step went from 15.7 to 10.6 s at the same iterations and energies.
    double inexact_orbits_ = 0.1;
    double orbit_tolerance_floor_ = 0.0;   // smallest configured orbit tolerance
    double orbit_tolerance_ = 0.0;         // of the next evaluation; 0: configured
    void set_orbit_tolerance(double relative_residual, double contraction);

    // ---- Mass matrix (eccapfim_mass_matrix.cpp) -----------------------------
    // (dt/2) dJ/dE of the Crank-Nicolson point push of the particles at x^n
    // (Angus et al. 2023 freeze the orbits; the matrix is only a
    // preconditioner and is rebuilt every few steps anyway): the ECSIM
    // response L of field_system_, with `magnetic` the full field.
    void assemble_mass_matrix(const Field3d& magnetic);
    // The unknowns of field_system_ as rows of maxwell_: reduced_dof of the
    // stored component, -1 where ECCAPFIM fixes it (walls, er0).
    std::vector<int> response_row_;
    Array3D<int8_t> occupied_cells_;
    // field_system_.L in the rows and columns of maxwell_.
    Operator mapped_response() const;
    void rebuild_mass_matrix(const Field3d& magnetic);
    void ensure_mass_matrix(const Field3d& magnetic);
    Vector solve_mass_system(const Vector& rhs);
    // (dt/2) M_p alone, for checks.
    Eigen::SparseMatrix<double> mass_only_matrix() const;
    eccapfim::MassSystem mass_system_;   // maxwell_ + (dt/2) M_p
    Eigen::SparseMatrix<double> mass_preconditioner_;
    Eigen::SparseLU<Eigen::SparseMatrix<double>> mass_solver_;
    bool use_mass_matrix_ = false;
    bool mass_matrix_ready_ = false;
    bool mass_matrix_every_iteration_ = false;
    int mass_matrix_every_steps_ = 10;   // steps between rebuilds of the mass matrix
    int mass_matrix_step_ = 0;           // step of the last rebuild
    bool mass_matrix_check_ = false;
    double mass_matrix_check_epsilon_ = 1e-7;   // relative difference step of the check
    bool mass_matrix_lu_ = false;               // sparse LU instead of GMRES
    double mass_matrix_tolerance_ = 1e-2;
    // GMRES iteration cap of one preconditioner solve. The mirror runs: 20
    // halves the step time against tolerance-only solves (about 50 iterations),
    // 10 makes Anderson fall back to NGMRES at 16 markers per cell.
    int mass_matrix_max_iterations_ = 20;
    long mass_solve_iterations_ = 0;

    // ---- Diagnostics and run control ----------------------------------------
    std::unique_ptr<Diagnostics> diagnostic_;
    std::vector<std::unique_ptr<IDiagnosticOutput>> outputs_;
    bool failure_dump_ = false;
    bool iteration_log_ = false;
    DampingParameters damping_parameters_;
    double damping_energy_ = 0;   // field energy removed by the layers before this step
    int current_timestep_ = 0;
};
