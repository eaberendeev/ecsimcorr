# ECSIM

Equation numbers follow [Lapenta, arXiv:2301.08985v1, pp. 3–4](https://arxiv.org/pdf/2301.08985v1#page=3)
([publication](https://doi.org/10.3390/physics5010007)). Start in simulation/ecsim/.

| Equations | Implementation | Check |
| --- | --- | --- |
| (2)–(3), field interpolation | simulation_ecsim.cpp, SimulationEcsim::advance_particle_velocities and algorithmsECSIM::predict_velocity | stencil_gather, particle_motion |
| (14)–(15), affine current and mass matrix | simulation_ecsim_base.cpp, SimulationEcsimBase::assembleLmat2 and response/response_kernels.cpp, update_Lmat2 | lmat2_assembly |
| (16), coupled Maxwell update | SimulationEcsim::make_step calls predict_electric_field and advances the endpoint fields | field_solve, simulation_invariants |

Drift from x at n−½ to n+½ with v at n. Regroup by cell before assembling the
predicted current and response. The electric field at the intermediate time
changes the mean particle velocity linearly at fixed B. The two shape factors
in (15) arise from gathering E and scattering the resulting current. Compare
the matrix action as well as individual coefficients.

The implementation uses component-specific Yee shifts and [density weights](normalization.md).
The paper's grid indices and explicit volume and Gaussian-unit factors therefore cannot
be copied literally. The linear predictor uses the midpoint field for energy balance.
Solver residuals, imposed fields and open boundaries affect that balance.
The endpoint point-current diagnostic does not establish local trajectory continuity.
Use [Corr](ecsim-corr.md) when testing that property.
