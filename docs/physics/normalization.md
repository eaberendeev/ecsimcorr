# Units, weights and time levels

The wave cases use electron plasma units. See `tests/integration/wave_cases/langmuir.py`
and `configs/perf/generic_config.py::generate_config` for the conversion to phys.par.
For reference density n₀ in cm⁻³, ωₚₑ² = 4π n₀ e² / mₑ in Gaussian units.
The generator records ωₚₑ and its reciprocal. Use that run's n₀ when converting results.

| Quantity | Unit or convention |
| --- | --- |
| Time, length, velocity | 1/ωₚₑ, c/ωₚₑ, c |
| Mass, charge, density | mₑ, positive elementary charge e, n₀ |
| E and B in the normalized Lorentz force | mₑ c ωₚₑ / e |
| Temperature in wave inputs | keV. Check the generator before passing a thermal velocity. |

In `config/particle_config.cpp` the density weight `mpw = density / particles_per_cell`
is returned by `ParticlesArray::mpw()`. Charge deposition sums q·mpw·S at a node.
Do not divide by cell volume again. For the uniform mesh multiply both the field and
particle energy sums by Δx Δy Δz to integrate over volume. Count each periodic node
once. See particles/particle_moments.cpp and the active range in the energy diagnostics.

Use logical nodes for charge. E and J lie on edges shifted half a cell in the
component direction. B lies on faces shifted half a cell in the two transverse
directions. See grid/yee.h and Domain::get_node_position. A halo offset is a storage
translation. It never changes these physical positions.

For a closed periodic case check the change in kinetic plus field energy, total
charge and the local residual (ρⁿ⁺¹ − ρⁿ)/Δt + div J where a trajectory current exists.
A small global charge error alone cannot bound that residual. Separate initial
divergence errors from drift. Account for work and boundary fluxes in open systems.
