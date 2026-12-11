// Coupled E+B nonlinear solve: Maxwell residual, mass-matrix preconditioner,
// Anderson, NGMRES and Newton-Krylov iterations.
#include <Eigen/QR>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "algorithms_eccapfim.h"
#include "runtime/logger.h"
#include "runtime/profiler.h"
#include "simulation_eccapfim.h"
#include "utils/blas.h"

namespace {
// Solves min_c ||sum_j c_j cols[j] + rhs||_2 through the m x m scaled Gram
// matrix G_ij = cols[i] . cols[j], keeping all O(N) work in parallel blas.
Eigen::VectorXd solve_scaled_gram(const std::vector<Eigen::VectorXd>& cols, const Eigen::VectorXd& rhs) {
    const int m = static_cast<int>(cols.size());
    Eigen::MatrixXd gram(m, m);
    Eigen::VectorXd projection(m);
    Eigen::VectorXd scale(m);
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j <= i; ++j) gram(i, j) = gram(j, i) = blas::dot(cols[i], cols[j]);
        projection[i] = -blas::dot(cols[i], rhs);
        scale[i] = gram(i, i) > 0.0 ? 1.0 / std::sqrt(gram(i, i)) : 0.0;
    }

    const Eigen::MatrixXd scaled = scale.asDiagonal() * gram * scale.asDiagonal();
    return scale.cwiseProduct(scaled.completeOrthogonalDecomposition().solve(scale.cwiseProduct(projection)));
}
}   // namespace

SimulationEccapfim::Vector SimulationEccapfim::pack6(const Field3d& electric, const Field3d& magnetic) const {
    const Vector3I n = unknown_range_.end - unknown_range_.start;
    RECORD_TIMER_PARAMS(2 * 6 * n.prod() * sizeof(double), timer::MeasureUnit::byte);
    const Vector3I first = unknown_range_.start;
    Vector result(6 * n.prod());
#pragma omp parallel for collapse(3) schedule(static)
    for (int i = 0; i < n.x(); ++i)
        for (int j = 0; j < n.y(); ++j)
            for (int k = 0; k < n.z(); ++k) {
                const int p = 6 * ((i * n.y() + j) * n.z() + k);
                for (int c = 0; c < 3; ++c) result[p + c] = electric(i + first.x(), j + first.y(), k + first.z(), c);
                for (int c = 0; c < 3; ++c)
                    result[p + 3 + c] = magnetic(i + first.x(), j + first.y(), k + first.z(), c);
            }
    return result;
}

void SimulationEccapfim::unpack6(const Vector& vector, Field3d& electric, Field3d& magnetic) const {
    const Vector3I n = unknown_range_.end - unknown_range_.start;
    RECORD_TIMER_PARAMS(2 * 6 * n.prod() * sizeof(double), timer::MeasureUnit::byte);
    const Vector3I first = unknown_range_.start;
#pragma omp parallel for collapse(3) schedule(static)
    for (int i = 0; i < n.x(); ++i)
        for (int j = 0; j < n.y(); ++j)
            for (int k = 0; k < n.z(); ++k) {
                const int p = 6 * ((i * n.y() + j) * n.z() + k);
                for (int c = 0; c < 3; ++c) electric(i + first.x(), j + first.y(), k + first.z(), c) = vector[p + c];
                for (int c = 0; c < 3; ++c)
                    magnetic(i + first.x(), j + first.y(), k + first.z(), c) = vector[p + 3 + c];
            }
    algorithmsECCAPFIM::copy_periodic_nodes(electric, domain, bc_handler);
    algorithmsECCAPFIM::copy_periodic_nodes(magnetic, domain, bc_handler);
    bc_handler.apply_to_fields(electric, FieldType::ELECTRIC, domain);
    bc_handler.apply_to_fields(magnetic, FieldType::MAGNETIC, domain);
}

SimulationEccapfim::Vector SimulationEccapfim::coupled_residual(const Vector& state) {
    RECORD_TIMER;
    if (!blas::allFinite(state))
        throw std::runtime_error("ECCAPFIM: nonfinite coupled field iterate");
    unpack6(state, fieldEp, fieldBHalf);
    const Field3d full_electric = fieldEp + fieldE_external;
    const Field3d full_magnetic = fieldBHalf + fieldBInit;
    ++residual_evaluations_;
    evaluate_current(full_electric, full_magnetic);

    // F_E = E_h - E^n + dt/2 (J - curl_B B_h),
    // F_B = B_h - B^n + dt/2 curl_E E_h.
    // `fieldJ` holds the current of the particle iterate.
    Field3d residual_e = fieldEp - fieldE + (0.5 * dt_) * (fieldJ - (maxwell.curlB * fieldBHalf));
    Field3d residual_b = fieldBHalf - fieldB + (0.5 * dt_) * (maxwell.curlE * fieldEp);
    algorithmsECCAPFIM::copy_periodic_nodes(residual_e, domain, bc_handler);
    algorithmsECCAPFIM::copy_periodic_nodes(residual_b, domain, bc_handler);
    blas::cwise_mul(residual_e, electric_mask_);
    bc_handler.apply_to_fields(residual_b, FieldType::MAGNETIC, domain);
    return pack6(residual_e, residual_b);
}

void SimulationEccapfim::set_orbit_tolerance(double relative_residual, double contraction) {
    constexpr double max_tolerance = 1e-3;
    const double eta = std::min(inexact_orbits_, contraction * contraction);
    const double tolerance = std::min(max_tolerance, eta * relative_residual);
    orbit_tolerance_ = tolerance > orbit_tolerance_floor_ ? tolerance : 0.0;
}

SimulationEccapfim::Vector SimulationEccapfim::jacobian_vector(const Vector& state, const Vector& direction,
                                                               const Vector& base_residual) {
    RECORD_TIMER;
    const double direction_norm = blas::norm(direction);
    if (direction_norm == 0.0) {
        Vector zero(base_residual.size());
        blas::fill(zero, 0.0);
        return zero;
    }

    const double epsilon = 1e-7 * (1.0 + blas::norm(state)) / direction_norm;
    Vector perturbed(state.size());
    blas::sum(1.0, state, epsilon, direction, perturbed);
    Vector result = coupled_residual(perturbed);
    blas::axpby(-1.0, base_residual, 1.0, result);
    blas::scale(result, 1.0 / epsilon);
    return result;
}

SimulationEccapfim::Vector SimulationEccapfim::apply_right_preconditioner(const Vector& vector) {
    RECORD_TIMER;
    if (preconditioner_ != Preconditioner::MassMatrix)
        return vector;

    // fieldBHalf holds the last evaluated iterate: B^n at the first call.
    ensure_mass_matrix(fieldBHalf + fieldBInit);
    Field3d field_e(domain.size(), 3);
    Field3d field_b(domain.size(), 3);
    unpack6(vector, field_e, field_b);

    // A correction is zero on the masked and prescribed E DOFs: the identity
    // rows of the mass system get a zero right-hand side, so curl_E of the
    // E correction does not reach the B correction through the walls.
    blas::cwise_mul(field_e, electric_mask_);
    Field3d rhs_e = field_e + (0.5 * dt_) * (maxwell.curlB * field_b);
    blas::cwise_mul(rhs_e, electric_mask_);

    const Vector rhs_vector = pack(rhs_e);
    const Vector correction_e = solve_mass_system(rhs_vector);
    Field3d correction_e_field(domain.size(), 3);
    unpack(correction_e, correction_e_field);

    Field3d correction_b = field_b - (0.5 * dt_) * (maxwell.curlE * correction_e_field);
    algorithmsECCAPFIM::copy_periodic_nodes(correction_e_field, domain, bc_handler);
    algorithmsECCAPFIM::copy_periodic_nodes(correction_b, domain, bc_handler);
    blas::cwise_mul(correction_e_field, electric_mask_);
    bc_handler.apply_to_fields(correction_b, FieldType::MAGNETIC, domain);
    return pack6(correction_e_field, correction_b);
}

SimulationEccapfim::Vector SimulationEccapfim::gmres(const Vector& state, const Vector& rhs, int& iterations,
                                                     bool& ok) {
    RECORD_TIMER;
    const int n = static_cast<int>(rhs.size());
    iterations = 0;
    ok = true;
    if (n == 0)
        return Vector(0);
    const double beta = blas::norm(rhs);
    if (beta == 0.0) {
        Vector zero(n);
        blas::fill(zero, 0.0);
        return zero;
    }

    const int max_iterations = std::min(coupled_gmres_max_, n);
    std::vector<Vector> basis(max_iterations + 1);
    Eigen::MatrixXd hessenberg = Eigen::MatrixXd::Zero(max_iterations + 1, max_iterations);
    basis[0].resize(n);
    blas::sum(1.0 / beta, rhs, 0.0, rhs, basis[0]);
    Vector base_residual(n);
    blas::sum(-1.0, rhs, 0.0, rhs, base_residual);   // rhs = -F(state).
    Eigen::VectorXd final_coefficients;

    for (int j = 0; j < max_iterations; ++j) {
        const Vector preconditioned = apply_right_preconditioner(basis[j]);
        Vector w = jacobian_vector(state, preconditioned, base_residual);
        for (int i = 0; i <= j; ++i) {
            hessenberg(i, j) = blas::dot(w, basis[i]);
            blas::axpby(-hessenberg(i, j), basis[i], 1.0, w);
        }
        // One reorthogonalization pass keeps the small Krylov basis stable.
        for (int i = 0; i <= j; ++i) {
            const double correction = blas::dot(w, basis[i]);
            hessenberg(i, j) += correction;
            blas::axpby(-correction, basis[i], 1.0, w);
        }

        hessenberg(j + 1, j) = blas::norm(w);
        if (hessenberg(j + 1, j) > 1e-15) {
            basis[j + 1].resize(n);
            blas::sum(1.0 / hessenberg(j + 1, j), w, 0.0, w, basis[j + 1]);
        }

        Eigen::VectorXd rhs_small = Eigen::VectorXd::Zero(j + 2);
        rhs_small[0] = beta;
        const Eigen::VectorXd coefficients =
            hessenberg.topLeftCorner(j + 2, j + 1).colPivHouseholderQr().solve(rhs_small);
        iterations = j + 1;
        if (!coefficients.allFinite()) {
            ok = false;
            break;
        }

        final_coefficients = coefficients;
        const double linear_residual = (rhs_small - hessenberg.topLeftCorner(j + 2, j + 1) * coefficients).norm();
        if (linear_residual <= 1e-10 * beta)
            break;
        if (hessenberg(j + 1, j) <= 1e-15)
            break;
    }

    Vector solution(n);
    blas::fill(solution, 0.0);
    for (int i = 0; i < final_coefficients.size(); ++i) blas::axpby(final_coefficients[i], basis[i], 1.0, solution);
    ok = ok && blas::allFinite(solution);
    return apply_right_preconditioner(solution);
}

// Newton-Krylov: GMRES on finite-difference Jacobian products, each of which
// pushes all particles, with the mass matrix as right linear preconditioner.
void SimulationEccapfim::solve_fields_newton_krylov(Vector& state, Vector& residual) {
    RECORD_TIMER;
    const double initial_norm = blas::norm(residual);
    bool converged = false;
    Vector neg_residual(residual.size());
    Vector trial_state(state.size());
    for (int outer = 0; outer <= coupled_max_outer_; ++outer) {
        nonlinear_iterations = outer;
        nonlinear_residual = blas::norm(residual);
        if (iteration_log_) {
            std::ostringstream msg;
            msg << "ECCAPFIM_COUPLED step=" << current_timestep_ << " newton=" << outer
                << " residual=" << std::setprecision(17) << nonlinear_residual;
            logger::info(msg.str());
        }
        if (!blas::allFinite(residual) || !std::isfinite(nonlinear_residual))
            throw std::runtime_error("ECCAPFIM: nonfinite coupled residual");
        if (nonlinear_residual <= coupled_atol_ + coupled_rtol_ * initial_norm) {
            converged = true;
            break;
        }

        if (outer == coupled_max_outer_)
            break;

        if (mass_matrix_every_iteration_)
            mass_matrix_ready_ = false;
        int linear_iterations = 0;
        bool linear_ok = false;
        blas::sum(-1.0, residual, 0.0, residual, neg_residual);
        const Vector direction = gmres(state, neg_residual, linear_iterations, linear_ok);
        if (!linear_ok || !blas::allFinite(direction))
            throw std::runtime_error("ECCAPFIM: coupled GMRES failed");
        if (iteration_log_) {
            std::ostringstream msg;
            msg << "ECCAPFIM_COUPLED_GMRES step=" << current_timestep_ << " newton=" << outer
                << " iterations=" << linear_iterations;
            logger::info(msg.str());
        }

        double alpha = 1.0;
        Vector trial_residual;
        bool accepted = false;
        for (int line_search = 0; line_search < 10; ++line_search) {
            blas::sum(1.0, state, alpha, direction, trial_state);
            trial_residual = coupled_residual(trial_state);
            if (blas::norm(trial_residual) < (1.0 - 1e-4 * alpha) * nonlinear_residual) {
                accepted = true;
                break;
            }

            alpha *= 0.5;
        }

        if (!accepted)
            throw std::runtime_error("ECCAPFIM: coupled Newton line search failed");
        blas::copy(trial_state, state);
        residual = std::move(trial_residual);
    }

    if (!converged)
        throw_unconverged("coupled field solve", coupled_atol_ + coupled_rtol_ * initial_norm);
}

// Nonlinear GMRES with right nonlinear preconditioning (Oosterlee & Washio
// 2000; PETSc SNESNGMRES as used by xpic). One preconditioned step
// x^M = x - P^{-1} F(x) uses the frozen-response Jacobian
// P = [[I + dt/2 M, -dt/2 curl_B], [dt/2 curl_E, I]]; then x^A minimizes the
// linearized residual over the history of iterates. Every candidate is judged
// by the full nonlinear residual, i.e. by a complete particle push.
bool SimulationEccapfim::solve_fields_ngmres(Vector& state, Vector& residual, double initial_norm, int max_outer) {
    RECORD_TIMER;
    constexpr double gamma_a = 2.0;
    constexpr double epsilon_b = 0.1;
    constexpr double delta_b = 0.9;
    constexpr double gamma_c = 2.0;
    constexpr int restart_after = 2;
    const int history_limit = std::max(1, coupled_history_);
    const double target = coupled_atol_ + coupled_rtol_ * initial_norm;
    double previous_norm = initial_norm;
    bool state_evaluated = true;
    std::vector<Vector> history_x;
    std::vector<Vector> history_f;
    std::vector<double> history_norm;
    Vector diff(state.size());
    int restart_count = 0;
    for (int outer = 0; outer <= max_outer; ++outer) {
        nonlinear_iterations = outer;
        if (mass_matrix_every_iteration_ && !state_evaluated) {
            residual = coupled_residual(state);
            state_evaluated = true;
        }

        nonlinear_residual = blas::norm(residual);
        if (orbit_tolerance_ > 0.0 &&
            (nonlinear_residual <= target || outer == max_outer || restart_count >= restart_after)) {
            orbit_tolerance_ = 0.0;
            residual = coupled_residual(state);
            state_evaluated = true;
            nonlinear_residual = blas::norm(residual);
            restart_count = restart_after;
        }

        if (restart_count >= restart_after) {
            history_x.clear();
            history_f.clear();
            history_norm.clear();
            restart_count = 0;
        }

        if (iteration_log_) {
            std::ostringstream msg;
            msg << "ECCAPFIM_NGMRES step=" << current_timestep_ << " iteration=" << outer
                << " residual=" << std::setprecision(17) << nonlinear_residual;
            logger::info(msg.str());
        }
        if (!blas::allFinite(residual) || !std::isfinite(nonlinear_residual))
            throw std::runtime_error("ECCAPFIM: nonfinite coupled residual");
        if (nonlinear_residual <= target)
            break;
        if (outer == max_outer)
            break;

        history_x.emplace_back(state.size());
        blas::copy(state, history_x.back());
        history_f.emplace_back(residual.size());
        blas::copy(residual, history_f.back());
        history_norm.push_back(nonlinear_residual);
        if (static_cast<int>(history_x.size()) > history_limit) {
            history_x.erase(history_x.begin());
            history_f.erase(history_f.begin());
            history_norm.erase(history_norm.begin());
        }

        // Preconditioned step. fieldBHalf holds B of `state` (last evaluation).
        if (mass_matrix_every_iteration_)
            mass_matrix_ready_ = false;
        if (mass_matrix_check_ && outer == 0)
            check_mass_matrix(state, residual);
        const Vector step = apply_right_preconditioner(residual);
        Vector state_m(state.size());
        blas::sum(1.0, state, -1.0, step, state_m);
        if (orbit_tolerance_ > 0.0)
            set_orbit_tolerance(nonlinear_residual / initial_norm, nonlinear_residual / previous_norm);
        previous_norm = nonlinear_residual;
        Vector residual_m = coupled_residual(state_m);
        const double norm_m = blas::norm(residual_m);

        // Least-squares combination over the history, linearized around x^M.
        const int m = static_cast<int>(history_x.size());
        std::vector<Vector> dF(m);
        for (int j = 0; j < m; ++j) {
            dF[j].resize(residual.size());
            blas::sum(1.0, history_f[j], -1.0, residual_m, dF[j]);
        }
        const Eigen::VectorXd beta = solve_scaled_gram(dF, residual_m);
        const double beta_sum = beta.sum();
        Vector state_a(state.size());
        blas::sum(1.0 - beta_sum, state_m, 0.0, state_m, state_a);
        for (int j = 0; j < m; ++j) blas::axpby(beta[j], history_x[j], 1.0, state_a);

        bool select_a = false;
        bool evaluated_a = false;
        Vector residual_a;
        double norm_a = std::numeric_limits<double>::infinity();
        const double min_norm = *std::min_element(history_norm.begin(), history_norm.end());
        blas::sum(1.0, state_a, -1.0, state_m, diff);
        const double step_a_norm = blas::norm(diff);
        if (blas::allFinite(state_a) && step_a_norm > 0.0) {
            residual_a = coupled_residual(state_a);
            evaluated_a = true;
            norm_a = blas::norm(residual_a);
            if (norm_a * norm_a <= gamma_a * min_norm * min_norm) {
                select_a = true;
            } else {
                double min_distance = std::numeric_limits<double>::infinity();
                for (const Vector& x : history_x) {
                    blas::sum(1.0, state_a, -1.0, x, diff);
                    min_distance = std::min(min_distance, blas::norm(diff));
                }
                select_a = epsilon_b * step_a_norm < min_distance || std::sqrt(norm_a) < delta_b * std::sqrt(min_norm);
            }

            select_a = select_a && std::isfinite(norm_a) && norm_a <= norm_m * 10;
        }
        // Restart the history after repeated growth of the accelerated residual.
        restart_count = (std::isfinite(norm_a) && norm_a > gamma_c * min_norm) ? restart_count + 1 : 0;
        if (select_a) {
            state = std::move(state_a);
            residual = std::move(residual_a);
            state_evaluated = true;
        } else {
            state = std::move(state_m);
            residual = std::move(residual_m);
            state_evaluated = !evaluated_a;
        }
    }
    // Particles and sources must belong to the returned fields.
    if (!state_evaluated) {
        residual = coupled_residual(state);
        nonlinear_residual = blas::norm(residual);
    }

    return nonlinear_residual <= target;
}

// Diagnostic of the frozen-response approximation (xpic
// -npc_mass_matrix_check): compares P v with the finite-difference Jacobian
// product (F(x + eps v) - F(x)) / eps for random E and B directions.
void SimulationEccapfim::check_mass_matrix(const Vector& state, const Vector& residual) {
    RECORD_TIMER;
    orbit_tolerance_ = 0.0;   // finite differences need the configured orbit accuracy
    std::mt19937 rng(12345);
    std::uniform_real_distribution<double> u(-1, 1);
    // Directions: random E, random B, and the preconditioned step P^{-1} F of the solver.
    for (int part = 0; part < 3; ++part) {
        Vector v(state.size());
        blas::fill(v, 0.0);
        if (part == 2)
            v = apply_right_preconditioner(residual);
        else
            for (int i = 0; i < v.size(); ++i)
                if ((i % 6 < 3) == (part == 0))
                    v[i] = u(rng);
        // P v with P = [[maxwell + mass - dt^2/4 curl_B curl_E, -dt/2 curl_B], [dt/2 curl_E, I]].
        ensure_mass_matrix(fieldBHalf + fieldBInit);
        Field3d ve(domain.size(), 3);
        Field3d vb(domain.size(), 3);
        ve.setZero();
        vb.setZero();
        unpack6(v, ve, vb);
        const Eigen::SparseMatrix<double> mass_matrix = mass_only_matrix();
        const Vector packed_ve = pack(ve);
        const Vector pe = packed_ve + mass_matrix * packed_ve;
        Field3d pe_field(domain.size(), 3);
        pe_field.setZero();
        unpack(pe, pe_field);
        const Field3d p_e = pe_field - (0.5 * dt_) * (maxwell.curlB * vb);
        const Field3d p_b = vb + (0.5 * dt_) * (maxwell.curlE * ve);
        const Vector pv = pack6(p_e, p_b);
        // The orbit solves have a finite tolerance: the difference step must
        // stay well above that noise (Eccapfim.mass_matrix_check_epsilon).
        const double eps = mass_matrix_check_epsilon_ * (1.0 + blas::norm(state)) / blas::norm(v);
        Vector perturbed(state.size());
        blas::sum(1.0, state, eps, v, perturbed);
        Vector jv = coupled_residual(perturbed);
        blas::axpby(-1.0, residual, 1.0, jv);
        blas::scale(jv, 1.0 / eps);
        // The particle part alone: (dt/2) dJ v against the mass matrix.
        Field3d mv_field(domain.size(), 3);
        mv_field.setZero();
        unpack(mass_matrix * packed_ve, mv_field);
        Field3d zero(domain.size(), 3);
        zero.setZero();
        const Vector mv = pack6(mv_field, zero);
        Vector response(state.size());
        blas::sum(1.0, jv, -1.0, pv, response);
        blas::axpby(1.0, mv, 1.0, response);
        Vector pv_diff(state.size());
        blas::sum(1.0, pv, -1.0, jv, pv_diff);
        Vector mv_diff(state.size());
        blas::sum(1.0, mv, -1.0, response, mv_diff);
        const double jv_norm = blas::norm(jv);
        const double response_norm = blas::norm(response);
        const char* direction = part == 0 ? "E" : (part == 1 ? "B" : "step");
        std::ostringstream msg;
        msg << "MASS_MATRIX_CHECK step=" << current_timestep_ << " direction=" << direction << " |Jv|=" << jv_norm
            << " |Pv-Jv|/|Jv|=" << blas::norm(pv_diff) / jv_norm << " |dt/2 dJ|=" << response_norm
            << " |Mv - dt/2 dJ|/|dt/2 dJ|=" << blas::norm(mv_diff) / std::max(response_norm, 1e-300);
        logger::info(msg.str());
    }

    coupled_residual(state);   // restore particles and sources of `state`
}

// Anderson acceleration of the preconditioned fixed point
// G(x) = x - P^{-1} F(x) (Walker & Ni 2011): one particle push per
// iteration, against two for NGMRES. With g = G(x) - x and the differences
// dX, dG of consecutive iterates and steps (history m), the update is
// x+ = x + g - (dX + dG) gamma, gamma = argmin |g - dG gamma|. The least
// squares problem is solved through the m x m Gram matrix dG^T dG, which
// gains one row and column per iteration: O(N m) work instead of a QR of the
// N x m matrix. Convergence and acceptance use the full nonlinear residual F,
// and the accepted state is always the last evaluated one.
bool SimulationEccapfim::solve_fields_anderson(Vector& state, Vector& residual) {
    RECORD_TIMER;
    const double initial_norm = blas::norm(residual);
    const double target = coupled_atol_ + coupled_rtol_ * initial_norm;
    constexpr double restart_growth = 10.0;
    constexpr int restart_stall = 2;
    int stalled = 0;
    std::vector<Vector> delta_x;
    std::vector<Vector> delta_g;
    Eigen::MatrixXd gram(0, 0);
    Vector previous_state;
    Vector previous_g;
    double best_norm = std::numeric_limits<double>::infinity();
    double previous_norm = initial_norm;
    // Residual and iteration of the last halving of the best residual.
    double progress_norm = initial_norm;
    int progress_outer = 0;
    for (int outer = 0; outer <= coupled_max_outer_; ++outer) {
        nonlinear_iterations = outer;
        nonlinear_residual = blas::norm(residual);
        // A residual far above the best one means that J[E] jumped (an orbit
        // was split anew), and no new best for several iterations that the
        // history still mixes the old map in: the history is dropped.
        if (nonlinear_residual < best_norm) {
            best_norm = nonlinear_residual;
            stalled = 0;
        } else {
            ++stalled;
        }

        const bool stalled_history = nonlinear_residual > restart_growth * best_norm || stalled >= restart_stall;
        // Confirm the residual and commit the orbits at the configured accuracy.
        // When the adaptive residual stalls, continue with that same accuracy
        // for the rest of the step and discard the old secant pairs.
        const bool tighten_orbits =
            orbit_tolerance_ > 0.0 && (stalled_history || nonlinear_residual <= target || outer == coupled_max_outer_);
        if (tighten_orbits) {
            orbit_tolerance_ = 0.0;
            residual = coupled_residual(state);
            nonlinear_residual = blas::norm(residual);
        }

        if (stalled_history || tighten_orbits) {
            stalled = 0;
            delta_x.clear();
            delta_g.clear();
            gram.resize(0, 0);
            previous_g.resize(0);
            best_norm = nonlinear_residual;
            previous_norm = nonlinear_residual;
        }

        if (iteration_log_) {
            std::ostringstream msg;
            msg << "ECCAPFIM_ANDERSON step=" << current_timestep_ << " iteration=" << outer
                << " residual=" << std::setprecision(17) << nonlinear_residual;
            logger::info(msg.str());
        }
        if (!std::isfinite(nonlinear_residual))
            throw std::runtime_error("ECCAPFIM: nonfinite coupled residual");
        if (nonlinear_residual <= target)
            return true;
        if (nonlinear_residual <= 0.5 * progress_norm) {
            progress_norm = nonlinear_residual;
            progress_outer = outer;
        }

        if (outer == coupled_max_outer_ || (anderson_stall_ > 0 && outer - progress_outer >= anderson_stall_))
            break;
        if (mass_matrix_every_iteration_)
            mass_matrix_ready_ = false;
        if (mass_matrix_check_ && outer == 0)
            check_mass_matrix(state, residual);
        Vector g = apply_right_preconditioner(residual);
        blas::scale(g, -1.0);
        if (coupled_history_ > 0 && previous_g.size() > 0) {
            if (static_cast<int>(delta_g.size()) == coupled_history_) {
                delta_x.erase(delta_x.begin());
                delta_g.erase(delta_g.begin());
                const int kept = static_cast<int>(delta_g.size());
                if (kept == 0) {
                    gram.resize(0, 0);
                } else {
                    Eigen::MatrixXd trimmed = gram.bottomRightCorner(kept, kept);
                    gram = std::move(trimmed);
                }
            }

            delta_x.emplace_back(state.size());
            delta_g.emplace_back(g.size());
            blas::sum(1.0, state, -1.0, previous_state, delta_x.back());
            blas::sum(1.0, g, -1.0, previous_g, delta_g.back());
            const int m = static_cast<int>(delta_g.size());
            gram.conservativeResize(m, m);
            for (int j = 0; j < m; ++j) gram(m - 1, j) = gram(j, m - 1) = blas::dot(delta_g[j], delta_g.back());
        }

        previous_state.resize(state.size());
        blas::copy(state, previous_state);
        previous_g.resize(g.size());
        blas::copy(g, previous_g);
        blas::axpby(1.0, g, 1.0, state);
        const int m = static_cast<int>(delta_g.size());
        if (m > 0) {
            // The differences shrink with the residual over many orders: the
            // Gram matrix is scaled to a unit diagonal before the solve.
            Eigen::VectorXd projection(m);
            Eigen::VectorXd scale(m);
            for (int j = 0; j < m; ++j) {
                projection[j] = blas::dot(delta_g[j], g);
                scale[j] = gram(j, j) > 0 ? 1.0 / std::sqrt(gram(j, j)) : 0.0;
            }

            const Eigen::MatrixXd scaled = scale.asDiagonal() * gram * scale.asDiagonal();
            const Eigen::VectorXd gamma =
                scale.cwiseProduct(scaled.completeOrthogonalDecomposition().solve(scale.cwiseProduct(projection)));
            if (gamma.allFinite())
                for (int j = 0; j < m; ++j) {
                    blas::axpby(-gamma[j], delta_x[j], 1.0, state);
                    blas::axpby(-gamma[j], delta_g[j], 1.0, state);
                }
        }

        if (orbit_tolerance_ > 0.0)
            set_orbit_tolerance(nonlinear_residual / initial_norm, nonlinear_residual / previous_norm);
        previous_norm = nonlinear_residual;
        residual = coupled_residual(state);
    }

    return false;
}

// A solve that stops above the tolerance is accepted with the last evaluated
// iterate (its particles and current are the current state) when the residual
// is within Eccapfim.accept_rtol of the first one; otherwise the run stops.
void SimulationEccapfim::accept_or_throw(const std::string& solver, double initial_norm) {
    const double tolerance = coupled_atol_ + coupled_rtol_ * initial_norm;
    if (!(nonlinear_residual <= coupled_atol_ + accept_rtol_ * initial_norm))
        throw_unconverged(solver, tolerance);
    ++accepted_unconverged_;
    std::ostringstream msg;
    msg << "ECCAPFIM_ACCEPTED_UNCONVERGED step=" << current_timestep_ << " residual=" << nonlinear_residual
        << " relative=" << nonlinear_residual / initial_norm << " tolerance=" << tolerance;
    logger::warn(msg.str());
}

void SimulationEccapfim::solve_fields_coupled() {
    RECORD_TIMER;
    Vector state = pack6(fieldE, fieldB);
    // Finite differences need the configured orbit accuracy from the first residual.
    const bool fixed_orbits = coupled_solver_ == CoupledSolver::NewtonKrylov || mass_matrix_check_;
    set_orbit_tolerance(fixed_orbits ? 0.0 : 1.0, 1.0);
    Vector residual = coupled_residual(state);
    const double initial_norm = blas::norm(residual);
    if (coupled_solver_ == CoupledSolver::Anderson) {
        // A late orbit split can leave Anderson stalled; NGMRES, which judges
        // every candidate by the full residual, continues from the last iterate.
        if (!solve_fields_anderson(state, residual)) {
            std::ostringstream msg;
            msg << "ECCAPFIM: Anderson did not converge at step " << current_timestep_ << ", residual "
                << nonlinear_residual << "; continuing with NGMRES";
            logger::warn(msg.str());
            const int anderson_iterations = nonlinear_iterations;
            const bool converged = solve_fields_ngmres(state, residual, initial_norm, fallback_max_outer_);
            nonlinear_iterations += anderson_iterations;
            if (!converged)
                accept_or_throw("coupled field solve", initial_norm);
        }
    } else if (coupled_solver_ == CoupledSolver::Ngmres) {
        if (!solve_fields_ngmres(state, residual, initial_norm, coupled_max_outer_))
            accept_or_throw("coupled NGMRES field solve", initial_norm);
    } else {
        solve_fields_newton_krylov(state, residual);
    }

    orbit_tolerance_ = 0.0;
    // B_h is the midpoint field; promote both fields to integer time levels.
    unpack6(state, fieldEp, fieldBHalf);
    fieldEn = 2.0 * fieldEp - fieldE;
    fieldBn = 2.0 * fieldBHalf - fieldB;
    algorithmsECCAPFIM::copy_periodic_nodes(fieldEn, domain, bc_handler);
    bc_handler.apply_to_fields(fieldEn, FieldType::ELECTRIC, domain);
    algorithmsECCAPFIM::copy_periodic_nodes(fieldBn, domain, bc_handler);
    bc_handler.apply_to_fields(fieldBn, FieldType::MAGNETIC, domain);
}
