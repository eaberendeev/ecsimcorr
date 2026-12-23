# ECSIM-Corr

[Berendeev, Timofeev and Kurshakov, CPC (2024)](https://doi.org/10.1016/j.cpc.2023.109020)
describe the energy and charge conserving model. **TODO: clarify** the published equation
numbers for the final E solve and velocity scaling against the full text. The following
scaling is derived from the implementation. The predictor uses [ECSIM (14)–(16)](ecsim.md).

## One step

Follow SimulationEcsimCorr::make_step in simulation/ecsim_corr/simulation_ecsim_corr.cpp.

1. Drift to the midpoint and deposit the first half-path. Assemble the linear response.
2. Solve the predictor. With quadratic charge, gather_quadratic_electric in the push
   uses a shifted linear weight along the edge and quadratic weights transverse to it.
   This matches the short-path current. Finite paths can still have a work mismatch.
3. Optional QuadraticPointPredictor updates a trial point-current residual.
   CorrectorPasses instead uses trial trajectories to refine the field. A trial must
   leave particle state unchanged. These refinements are local implementation choices.
4. Commit the push and second half-path. Solve E with the summed trajectory current,
   rescale velocities, apply saved wall outcomes and advance B. Wall birth current
   adds a separate field impulse. Keep it distinct from the particle current fieldJe.

## Two independent balances

[Esirkepov, arXiv:physics/9901047v1, Eqs. (19)–(20), p. 5](https://arxiv.org/pdf/physics/9901047v1#page=5)
relate directional current differences to the endpoint charge difference.
See coupling/esirkepov.h, decompose_esirkepov_current. Both endpoint shapes need one
common support. The implementation uses nodal charge and edge currents with a translated
index origin. Test the full discrete divergence including seams and reflected segments.
A four-node stencil cannot represent arbitrary long displacements. Verify support for
each segment and neighboring-bin motion before interpreting a run.

In algorithms_ecsim_corr.cpp, rescale_velocities_for_energy_balance computes per charged species

    λ² = 1 + Δt (P_corr − P_pred) / K′
    P_corr = ⟨(Eⁿ + Eⁿ⁺¹)/2 + E_ext, J_path⟩

K′ is the predicted kinetic energy before saved wall fates. P_pred is the particle
power from the predictor push. Rescaling all velocities by λ multiplies K′ by λ².
This restores the species work balance, without enforcing particle-by-particle work.
The routine skips nonpositive K′ and rejects nonfinite or nonpositive λ. Near zero
energy the factor is ill-conditioned. Account separately for open-boundary fluxes.

Run corrector_passes, reflected_current, wall_scenarios and physics_scenarios.
Check dispersion as well as conservation in the [wave cases](../../tests/integration/wave_cases/README.md).
