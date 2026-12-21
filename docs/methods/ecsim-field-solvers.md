# ECSIM field solves

In code units (c = 1), let C map electric edges to magnetic faces by the
Yee curl and D map magnetic faces back to electric edges. Eliminating the
magnetic field from the midpoint Maxwell update gives the Maxwell block

    I − M = I + (Δt/2)² D C.

Here M is the variable in EcsimFieldSystem::init. The particle response in
[Lapenta (16), p. 4](https://arxiv.org/pdf/2301.08985v1#page=4) contributes
to L in the predictor (I − M + L) E′. A magnetized response can be nonsymmetric.
In the ECSIM-Corr endpoint equation the trajectory current is already known,
so only I − M multiplies Eⁿ⁺¹. See SimulationEcsimCorr::endpoint_rhs.

On a uniform periodic mesh with each owner counted once, D = Cᵀ. Then
xᵀ(I − M)x = ‖x‖² + (Δt/2)² ‖Cx‖² is positive for nonzero x. Conjugate gradients
would be valid for this endpoint system. Pinning electric rows alone can break
symmetry, as the open/er0 case in corrector_solver demonstrates.

## Convergence and storage

Both systems use BiCGSTAB. With USE_MIXED_PRECISION=1, float corrections
can spend at most half the 300 iterations. If progress stalls, double
BiCGSTAB uses the remaining budget. USE_MIXED_PRECISION=0 runs entirely
in double precision. For nonzero b the acceptance criterion is
‖Ax − b‖₂ ≤ 10⁻¹⁰ ‖b‖₂ on the original double CSR matrix. A zero right-hand
side produces the zero solution.

Prepare the predictor after each assembly. Its matrix stays fixed through
the trial passes of that step. A change in the response pattern invalidates
the packing plan. Regular blocks pack 16 adjacent z nodes for float products.
A periodic axis with fewer than five cells aliases offsets in the response
stencil, so the solver distributes CSR rows by cumulative nonzero count.
The endpoint solver prepares its fixed coefficients once per field
initialization. Both solvers borrow their matrices from the field system.

The ordinary BicgstabSolver interface accepts arbitrary compressed operators
and an optional diagonal preconditioner. It has no grid or packing requirement.
The field_solve and corrector_solver tests check the prepared operators and
the true residual in both precision modes. solver_invariants also exercises
breakdown, an exhausted iteration budget and a matrix singular in float.
