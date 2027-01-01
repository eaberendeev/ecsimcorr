# Split local correction in ECSIM-Corr

Set `"EnergyCorrection": "split_local"` in system_config.json to enable this
experimental CPU full-orbit mode. The default is `"global"`.
`LocalCorrectionBlockSize` is a positive integer in cells, default 4.
Use a divisor of each periodic extent and leave at least two blocks along
each direction where locality matters. A periodic extent N has max(1, floor(N/b))
blocks. The last absorbs extra cells. Open axes can have thin edge blocks.
The shift advances by one cell per step modulo b on subdivided axes.

## Work identity

T. Zh. Esirkepov, *Comput. Phys. Commun.* **135** (2001) 144–153
([arXiv:physics/9901047v1, Eqs. (19)–(20), p. 5](https://arxiv.org/pdf/physics/9901047v1#page=5))
relates directional current differences to endpoint charge. The split below is
an implementation choice in `split_local_correction.h`. It changes velocities
after deposition and leaves the trajectory current and endpoint positions fixed.

Let J be the raw average of the two half-path currents of one particle,
including charge q and macro weight w. Let C apply the current boundaries
and R select the active nodes. Write E* for the final predictor and Ebar
for the average of endpoint fields, both including the external electric
field. Velocities and fields are in code units. For an ordinary trajectory
the required energy change after Boris is

    D = dt ( <R Ebar, R C J> - qw v_mid · gather(E*) )
      = dt ( <E*, J> - qw v_mid · gather(E*) )                 (1)
      + dt <Cᵀ Rᵀ R Ebar - E*, J>.                             (2)

The brackets sum edge products on the Yee grid. The first term uses the
unmasked predictor consistently with the actual push. In (2) zero periodic
aliases before applying the symmetric masks and sum-and-copy operations in
reverse order. This also gives the work of a first-half absorbed particle
using its half-path and dt/2. That work goes to the hit face's lost energy.
First-half reflections whose reconstructed start lies outside the domain
beyond a `1e-11` cell-size roundoff guard skip the individual work calculation
(wall-born secondaries within 1–2 ULPs of `box_min` or `box_max` are clamped
back into the domain rather than pooled). Missing reflected-path work enters
the species balance, and reflected particles still participate in block moments.

Trial passes only update the predictor. Inverse Boris uses the last committed
push's midpoint gather and magnetic field. A change to this push requires
the same change in reconstruction. The charge deposit uses the same path
segments as the work calculation, including the cylindrical absorption tail.

For a short interior path the compatible quadratic gather matches the leading
current weights. This cancels the leading mismatch in (1). At fixed J, (2)
is **linear** in the field difference. If both the block current and the
field mismatch are first order in perturbation amplitude, their product is
second order in that amplitude. Background currents, masks and incomplete
predictor convergence require separate analysis. This estimate alone proves
neither linear stability nor the absence of artificial heating.

## Redistribution and limits

1. Apply (1) radially up to ±25% of particle kinetic energy. Split the
   unapplied fraction of its work tensor and (2) on the midpoint sorting
   cells. A particle can finish the step in a different cell.
2. Use the direction of the particle-averaged B in each block. For each
   current component d, interpolate transverse E components to its edge
   by averaging the four surrounding Yee edges. For the work tensor W
   use bᵀWb parallel to the unit direction b and trace(W) − bᵀWb across it.
   The trace uses unmodified collocated products. Near a cusp the average
   direction can represent individual particles poorly. Check sensitivity
   to block size there.
3. Redistribute signed excess above 10% of directional thermal capacity
   to up to six face neighbors, weighted by capacity, for up to three
   passes. Parallel and perpendicular channels diffuse scalarly (and isotropic
   excess from unmagnetized or cold blocks enters `d_par`), which can mix
   directional channels where `b` rotates sharply near a cusp or weak-field
   region. The threshold is a redistribution trigger. Overload can remain.
4. Scaling deviations from the block mean preserves its momentum.
   Use isotropic thermal scaling for weak mean fields (≤ 1e-12) or when
   directional scaling is unavailable. Cold beams (thermal fraction
   ≤ 1e-10), singletons and excessive thermal corrections can use radial
   scaling. Local stage-two changes are bounded to ±75% of the energy
   being scaled. Radial changes can alter momentum.
5. The remaining signed work is shared across the species by scaling
   velocities by sqrt(1 + remainder / K_after) when K_after is positive.
   This global operation can change momentum and exceed local limits.
   A nonpositive or nonfinite factor fails the step. With zero kinetic
   energy, scaling cannot supply a nonzero remainder.

## Reading the diagnostics

The per-step values sum over charged species in the same normalized energy
units as sum(0.5 m w |v|²). Multiply by cell volume for the integral.
`corrTarget` equals `corrPathLocal` (including absorbed work) plus
`corrBlockLocal` plus `corrRemainder` up to summation error.
`corrPooled` counts skipped paths. The verbose per-species log prints
`path` and `absorbed` separately so `path + absorbed + block + rem` equals
`target`.
Track both the cumulative signed remainder and sum(|rem|)/sum(|target|)
per species. The latter is undefined for zero total absolute target.
Check deltaKinetic + totalLostEnergy against JeCorrWork + JeExWork in
source-free tests. On driven plates the full field residual is a separate
quantity. A small remainder alone cannot establish total energy conservation.

On 32³ magnetized workloads (`ppc = 16`, 8 threads), reconstructing trajectories
and evaluating the full work tensor adds roughly 20–22% step wall time relative
to `"global"` (and ~1–4% on solver- or particle-heavy large runs such as Weibel
or loss-cone). OpenMP scheduling and reductions can change summation order. Compare
within physical and roundoff tolerances. The restart test checks completed
steps. Half-step event buffers are transient and the shift follows the
resumed step number. This mode retains the existing trajectory support limits.
