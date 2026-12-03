# Symplectic Vlasov–Maxwell PIC

`Scheme: "symplectic"` implements the symmetric second-order Hamiltonian
splitting of Xiao, Qin, Liu, He, Zhang and Sun, *Physics of Plasmas* **22**,
112504 (2015), [DOI](https://doi.org/10.1063/1.4935904),
[author manuscript](https://arxiv.org/abs/1510.06972).
The local library contains the published paper as `sympl_PIC.Id_10093.pdf`.
The implementation uses the **lowest-order cubical Whitney forms** described
in the appendix; it does not implement the paper's higher-order spatial shapes.

## Discretization and time levels

The evolved state is `(E_n, B_n, x_n, v_n)`. Positions and velocities are
synchronous, unlike the staggered particle positions in ECSIM. All coefficients
use the existing normalization `c=1`; velocities are nonrelativistic.
The Yee locations are exactly `Domain::get_node_position`: charge at nodes,
`E_d` on edges shifted by half a cell in `d`, `B_d` on faces shifted by half a
cell in the transverse directions. Storage holds the `num_cells` unique
periodic nodes and their images in the endpoint and ghost layers. The shared
periodic Yee operators (`MaxwellOperators`) and the periodic fold of deposits
update every image alike, so particle kernels index storage directly, without
wrapping. Field energies sum one physical copy (`active_range`).

Let `lambda_i(u)` be the piecewise linear nodal hat and `chi_i(u)` the
piecewise constant indicator of cell `[i,i+1)`. The reconstruction is

- charge: `lambda_i(x) lambda_j(y) lambda_k(z)`;
- `E_x`: `chi_i(x) lambda_j(y) lambda_k(z)`;
- `B_x`: `lambda_i(x) chi_j(y) chi_k(z)`;
- the other components follow cyclic permutation.

Here coordinates in each factor are scaled by that axis's cell size through
`Domain::to_cell_coordinates`. These reconstructions commute with discrete
curl. Ordinary CIC interpolation centered at every Yee component does not
provide this property. Faraday uses forward differences; Ampère uses their
transpose, equivalently backward differences on the periodic mesh.

`ParticlesArray::mpw()` is `density / NumPartPerCell`. Thus nodal charge is
`sum(q*mpw*shape)`, and integrated edge current is `sum(q*mpw*integral(dx*shape))`.
There is no extra division by cell volume. Energies, as elsewhere in Beren,
are sums of normalized energy density contributions: multiply **both** field
and particle sums by `cell_volume` to obtain the volume integral.

## Exact flows

The Hamiltonian is split into electric energy, magnetic energy and the three
Cartesian particle kinetic energies, Eqs. (26)–(29). Each stage is an exact
solution of its subsystem:

- `H_E`: `B -= dt curl E`, `v += dt (q/m) gather_E(E,x)`; E and x are fixed.
- `H_B`: `E += dt curl^T B`; B, x and v are fixed.
- `H_a`: move only `x_a` by `dt*v_a`, update transverse velocities by
  `(q/m) integral(dx_a e_a cross B(x))`, and subtract the integrated edge
  current from E. B and `v_a` are fixed.

A full step follows Eq. (55):

```
Hx(dt/2), Hy(dt/2), Hz(dt/2), HB(dt/2), HE(dt),
HB(dt/2), Hz(dt/2), Hy(dt/2), Hx(dt/2)
```

Each axis trajectory is split at the grid plane it crosses. On each piece the
required transverse B and edge-current shapes are constant along the direction
of motion, so the line integrals are exact.

### One particle pass per step

B is fixed from HE to the first HB of the next step, the second HB(dt/2)
changes only E, and E does not enter the kinetic flows. So the particle part of
HE and the last flows `Hz Hy Hx(dt/2)` of a step are left **pending** and done in
the pass of the next step, which is

```
kick v += dt (q/m) E*(x),  Hz(dt/2) Hy(dt/2) Hx(dt) Hy(dt/2) Hz(dt/2)
```

with `Hx(dt/2) Hx(dt/2) = Hx(dt)` and `E* = E - dt/2 curl^T B`, the field
between the two HB of the pending step. The first step has no pending part.
`SimulationSymplectic::synchronize()` does the pending part alone. The result
equals the unfused composition up to round-off (`fused_steps` test).

Between steps E, B and neutrals belong to time n; charged particles lack the
pending kick and flows. Their charge matches E, so Gauss's law and continuity
hold exactly in this state, but kinetic energy and particle moments lag by up to
half a step, and `energyError` shows this lag as an O(dt) oscillation.
`currentOnGrid` is the current of one pass: one step shifted by half a step.

A flow must end in its starting cell or a neighbor, and a pass must keep the
particle within one cell of its bucket, hence `abs(dt/2 * v_a) <= cell_size(a)`
for each flow and in practice `abs(dt * v_a) <= cell_size(a)`; a violation stops
the run with a request to reduce Dt. One bucket thus works on a 4x4x4 node patch:
B and E are copied into it once, current is accumulated in it and flushed once.
At the end of the pass the kernel wraps the particles that crossed the periodic
seam and moves those that left their cell into thread-local lists, which
`ParticlesArray::insert_moves` appends to their buckets; no separate wrap or
rebin pass is needed.

`currentOnGrid` accumulates `integral J dt / Dt` over both halves and is the
step-averaged current. The nodal Whitney charge is the Linear shape of the
shared `coupling::deposit_density`; no separate density kernel exists.
Neutrals drift and retain number density but contribute no charge/current.
A kinetic flow deposits one species into one scratch field: bucket patches are
flushed with atomic updates, the periodic condition folds the ghost deposits,
then E and the species current are updated. This is valid because B is fixed
and E does not enter the particle motion within H_axis. The order of atomic
updates and of particles inside a bucket depends on the thread schedule, so
repeated multi-threaded runs agree to round-off, not bitwise.
No RNG is used in the time advance.

## Supported model and constraints

Each box axis is periodic or open at both ends; an open `CYLINDER` wall may
replace the X and Y walls and must fit inside them. Open walls absorb: a
particle is erased at its first wall hit inside a flow, its loss is recorded,
and its current is continued beyond the wall so that no charge is left on the
solved nodes (the same tail as in ECSIM). Within one pass a particle stays
within one cell of its bucket, so only the buckets whose neighborhood touches a
wall take this clipped path; the others keep the batched one. Particle sources
inject at the start of a step; an injected particle receives the pending kick
and flows of the others, so it enters half a step early. Collisions, damping
layers and prescribed `ExternalFieldE` are not supported. Unsupported
configurations fail during initialization. Uniform initial
E and B are set via

```json
"Symplectic": {
  "initial_electric": [0.01, 0, 0],
  "initial_magnetic": [0, 0, 0.1]
}
```

B is the evolved self-consistent field, including the initial uniform magnetic
flux. A static `ExternalFieldB` (for example coils) is kept apart: it is added
to B in the particle patches only and stays out of the Maxwell flows and the
field energy. The initial vectors
are ignored on recovery. Recovery stores synchronous E, B, x and v with the
existing output factory and file format, in the state between steps: a restart
starts with the kick and flows of its last step pending. Checkpoints of the
version before 2026-12-02 stored the synchronous state and are not compatible.
Only restart from this scheme with
the same grid/species/normalization is valid; ECSIM checkpoints have different
time levels. Diagnostic reference energy and Gauss defect are reset on restart.

A conservative Maxwell bound is enforced:
`Dt * sqrt(1/Dx^2 + 1/Dy^2 + 1/Dz^2) < 1`.
This bound follows from the vacuum Maxwell part of the implemented splitting;
it is not a quoted general stability theorem from the paper. In the published
paper the Bernstein-wave example uses `Dt = Dl/(2c)`, Eq. (62).

The exactness of each split flow for arbitrary dt does not imply stability of
the composed step. For a homogeneous cold electron plasma, with immobile ions
and `omega_pe=1`, the `(E,v)` map is

```
[ E_new ]   [ 1-dt^2/2   dt*(1-dt^2/4) ] [ E ]
[ v_new ] = [   -dt         1-dt^2/2   ] [ v ]
```

Its determinant is one and its trace is `2-dt^2`. It is linearly stable for
`0 < omega_pe*dt < 2`; the endpoint 2 is marginal and generally has a growing
Jordan mode. The numerical oscillation frequency in the stable range is
`omega_num = 2/dt * asin(omega_pe*dt/2)`. Thus `omega_pe*dt=1.5` is stable in
this test but gives about 13.1% frequency error. A step greater than the plasma
period `2*pi/omega_pe` is outside this stability interval. The unit test checks
bounded energy at 1.5 and 1.9 and exponential numerical growth at 2.1, using a
coarse grid that satisfies Maxwell CFL in all three cases. These are tests of
the homogeneous cold limit, not sufficient conditions for a general PIC run.

This does not guarantee stability at an unresolved plasma or gyrofrequency.
Unlike the implicit ECSIM schemes, the explicit scheme requires temporal
resolution of those scales as well. Symplecticity does not imply exact energy
conservation: bounded oscillatory energy error is expected for resolved motion.

The method preserves the **initial** Gauss defect `div E - rho`. It does not
solve Poisson's equation or repair inconsistent initial data. A physical
initial state must satisfy Gauss's law, including any specified immobile
neutralizing background; the code does not insert such a background. In
particular, uniform E requires pointwise charge neutrality. The example uses
co-located equal-weight opposite species. Initial B must be divergence-free.

## Diagnostics and reproducible checks

Existing `diagnostics.outputs` controls files; absent outputs write no diagnostic
files, and the values below are measured only at the steps an output writes them. `energy_balance` includes per-species energies, `energyFieldE`,
`energyFieldB`, `energyTotal`, signed `energyError` relative to initialization,
`gaussError` (maximum magnitude of `div E-rho`),
`gaussDrift` (maximum change of `div E-rho`), and `divB` (maximum magnitude).
`energyError` is a total change since initialization, not a per-step ECSIM
work residual. Initial Gauss error may be nonzero even when `gaussDrift=0`.
The console summary uses this signed total change for its `dE` column.
Generic probes/pressure outputs use their existing interpolation/moment rules,
not the Whitney gather used by the advance. Field dumps and slices store the
actual Yee coefficients.

Build and run independent numerical assertions:

```bash
cmake -S srcBeren -B /tmp/beren-symplectic -DBUILD_TESTS=ON -DCMAKE_BUILD_TYPE=Debug -DUSE_TIMERS=ON
cmake --build /tmp/beren-symplectic -j 4
cmake --build /tmp/beren-symplectic --target run_symplectic_invariants
cmake --build /tmp/beren-symplectic --target run_tests
```

The new unit target compares the bucket kernel with an independent
single-particle reference and checks local continuity for positive/negative,
zero and one-cell paths, plane starts and periodic seams on anisotropic grids,
including axes shorter than the halo; exact uniform-B
Lorentz integrals; commuting curl reconstruction; `div curl=0`; reversal of the
full particle-field map; preservation of the full noncanonical Poisson tensor
by a finite-difference Jacobian; second-order error against analytical cold
plasma oscillations and a semidiscrete vacuum Maxwell mode; the cold-plasma
energy envelope over 20,000 steps; factory selection, neutral drift, complete
step continuity/Gauss preservation, particle rebinning, invalid configurations,
actual energy output, repeated finalize and continuation through disk recovery.

A small runnable electron–positron experiment (creates a **new** directory):

```bash
python3 examples/symplectic_config.py /tmp/beren-symplectic-example --steps 200
cd /tmp/beren-symplectic-example
OMP_NUM_THREADS=2 /tmp/beren-symplectic/beren3d
```

This experiment exercises the production executable and outputs, but does not
replace the quantitative assertions. Landau damping and Bernstein dispersion
from the paper remain larger physical validations; they are not claimed here.
The old history (`7efb974`, `4de0c69`) was inspected but not restored: its last
version injects a hardcoded test particle, prints debug arrays and exits after
two steps. The new implementation directly follows the exact flows above.

### Verification on 2026-10-28

GCC Debug with timers: all 17 tests labelled `unit` passed. The new invariant
executable also passed separately with `OMP_NUM_THREADS=1` (CTest uses 2).
Its Poisson-map maximum defect was `1.32443e-10`; halving dt gave error ratios
`4.00291` for cold plasma and `4.0062` for the vacuum mode. The cold-plasma
relative energy envelope was `0.000625` over 20,000 steps at dt=0.05.
The 200-step production example wrote 201 energy rows; maximum absolute Gauss
error and drift were `1.60e-15`, maximum div B `2.16e-16`, and maximum energy
change divided by initial electric energy `1.22e-3`. All table values were finite.
Heavy validation targets, full integrations, Landau damping and Bernstein-wave
benchmarks were not run.

## Weibel experiments

See [the two Weibel validations](../../tests/integration/Weibel_symplectic/README.md).
The quiet-start 1D3V mode test passed a kinetic growth-rate comparison, half-dt
repeat, doubled-grid repeat and an equal-second-moment stable control. The
original ECSIM-sized 30x30x5, 500-particles/cell fixture is configured separately
with a durable supervisor; completion and pass/fail are recorded in the run's
`status.json`.


## Particle-kernel optimization

The original tensor-product gather and kinetic-flow kernels remain in the unit
tests as `gather_reference` and `kinetic_flow_reference`; they address unique
nodes through modular indices and split a path at every plane. The production
kernel omits identically zero weights, reconstructs only the transverse B
components needed by an axis flow and keeps the transverse stencil fixed during
that flow. The time composition, particle shapes and energy definition are
unchanged.

`step_timing` measures prepare+advance separately from diagnostics, excluding
initialization and two warm-up steps. It emits every sample to `step_timing.csv`
and coarse stage profiling to `step_profile.json`. Run from a directory with
the experiment's two JSON files, for example:

```bash
cmake --build /tmp/beren-symplectic-opt --target step_timing -j 4
OMP_NUM_THREADS=4 /tmp/beren-symplectic-opt/tests/step_timing/step_timing 2 10
```

On 2026-10-28, Release with timers, the ECSIM-sized Weibel population
(2,250,000 particles) gave these seconds per prepare+advance step:

| Implementation | Threads | Mean seconds per step, 10 measured steps |
|---|---|---|
| Original symplectic | 4 (serial deposits) | 4.721 |
| Optimized symplectic | 4 | 0.394; repeat under build load 0.509 |
| Optimized symplectic | 1 | 1.242 |
| ECSIM | 4 | 0.848; repeat under build load 0.972 |

The original profile spent about 70% in kinetic flows and 22% in the electric
particle kick; diagnostics were below 1%. The optimized method is faster **per
step** here, while it still needs eight times as many steps as ECSIM at
Dt=1.2 versus 0.15. These timings do not imply it is faster per unit physical
time or that the two methods have the same error at their respective Dt.

Checks of that version included optimized/reference comparisons on anisotropic grids, exact
plane starts and multi-period trajectories; the unchanged Poisson-map,
continuity, reversal, convergence, energy-envelope and recovery tests; and a
25,000-particle mixed charged/neutral test comparing serial with 4->2->4
threads, including neutral multi-period rebinning. All 17 Debug unit tests
passed. The repeated 1D3V Weibel test measured gamma=0.052505981684798,
matching the pre-optimization 0.052505981684793 to round-off. Full-size
12-step energy/constraint diagnostics also agreed to round-off. The full
nonlinear ECSIM-sized optimized Weibel validation is supervised separately.

The original and optimized full-size runs were also compared through step 732
(t=109.8): maximum differences in the printed electric/magnetic energies were
1.01e-14 and in signed Hamiltonian error 1.24e-14. This checks optimization
agreement over many cell crossings; physical acceptance of the full nonlinear
run remains a separate pending validation.

### Shared-infrastructure version, 2026-11-10

The scheme now uses the periodic Yee operators, the periodic deposit fold, the
shared density deposit, particle wrapping and `update_cells` instead of private
copies, and bucket-local patches instead of one current field per thread.
Release, 8 threads, prepare+advance seconds per step (`step_timing 2 10`),
two species, Dt=0.1, unit cells:

| Case | Before | After |
|---|---|---|
| 48^3 cells, 16 particles per cell and species | 0.423 | 0.236 |
| 96^3 cells, 8192 particles per species | 0.228 | 0.108 |

Peak memory of the same runs changed from 345 to 365 MiB and from 438 to
742 MiB: the three sparse Yee operators cost about 360 bytes per stored node,
more than the per-thread current fields they replace on a nearly empty grid.

In the dense case the kinetic kernel takes about half of the step and the two
wrap/rebin passes per step about 30%. The control 1D3V Weibel run reproduces
gamma=0.0525059817 and max |dH/H|=1.19e-05; max Gauss error is 6.2e-15 and max
div B 2.4e-17 (the sparse operators are not exactly cancelling in round-off).

### Fused particle pass, 2026-12-02

One pass per step does the pending kick and flows of the last step and the
first flows of this one, and wraps and rebins only the particles that left
their cell (see "One particle pass per step"). Release with timers, Xeon
E5-2630 v3, 8 threads, `configs/perf/generic_config.py -type dense -scheme
symplectic -cells 48 48 48 -ppc 32` (7.1 million particles, dt=0.25, dx=0.5),
steps 2-12, milliseconds per step:

| Part | Before | After |
|---|---|---|
| Kinetic flows | 140 | 128, with kick and rebin |
| Electric kick | 47 | in the pass |
| Periodic wrap (`apply_to_particles`) | 45 | in the pass |
| `update_cells` | 57 | 1.6 (`insert_moves`) |
| Fields | 5 | 8 |
| `make_step` | 298 | 136 |

`make_diagnostic` measured energies and the Gauss defect every step, 50 ms,
even without outputs. Now it measures them only at a step whose values an
output reads (`IDiagnosticOutput::reads_values`: tables at their interval, the
console every step); the step with diagnostics went from 186 to 136 ms.
All 39 unit tests pass; the Poisson-map defect is 2.5e-10, convergence ratios
4.003 (plasma) and 4.006 (vacuum), and the cold-plasma energy envelope 0.000625.

### Implicit midpoint fields (tried and removed), 2026-12-03

The implicit midpoint rule of the `H_E + H_B` flow at fixed x,
`(I + dt^2/4 curlB curlE) E_mid = E + dt/2 curlB B`, `B' = B - dt curlE E_mid`,
`E' = E + dt/2 curlB (B + B')`, kick with `E_mid`, is the exact flow of a
modified quadratic field energy in the same bracket, so the step stays a Poisson
map without the Maxwell CFL bound. It was solved by FFT in the periodic box
(per mode `(I + a F F^H)/(1 + a|F|^2)`, `a = dt^2/4`) and removed again: the step
is limited by the accuracy of the explicit particle-field coupling (below), and
the FFT solve does not apply to the open walls of production runs (commits
709bf74, 2627d9b hold the code).

Same box with midpoint fields at dt = 1.0, four times the explicit CFL
step: 149 ms per step, of which 6 ms is the FFT solve and 137 ms the particle
pass. Per unit of physical time this is 3.65 times faster than explicit fields
at dt = 0.25 (136 ms per step), and about 8 times faster than the version before
the fused pass (298 ms per step at dt = 0.25). A first version solved the system
by conjugate gradients on the ECSIM I-M matrix: 50 iterations to 1e-13 at
`dt^2 sum(1/h^2) = 12`, 155 ms; starting from the last solution did not help,
the change of the field is particle noise. Tests: FFT solve against the sparse
curls on anisotropic grids with one- and two-cell axes, Poisson map at dt=0.8
beyond the CFL step (defect 2.0e-10, explicit 2.5e-10), fused against
synchronous steps, second-order vacuum wave, 200 vacuum steps at four times the
CFL step with field energy kept to 1e-15, restart.

ECSIM-sized Weibel fixture (30x30x5, dx=0.3, 2.25M electrons, t=750, 8 threads,
console and energy table every step), analyzed by `check_weibel.py`:

| Field flow, Dt | Wall time | Gamma(1,1) | W_B saturation | max abs(H-H0)/H0 | W_E late/early | Checks |
|---|---|---|---|---|---|---|
| explicit, 0.15 | 223 s | 0.0209 | 0.438 | 5.9e-4 | 1.98 | 12/12 |
| midpoint, 0.15 | 226 s | 0.0211 | 0.437 | 6.9e-4 | 2.00 | 12/12 |
| midpoint, 0.3 | 116 s | 0.0215 | 0.437 | 2.6e-3 | 3.64 | 12/12 |
| midpoint, 0.6 | 63 s | 0.0210 | 0.442 | 1.0e-2 | 8.31 | 10/12 |

The explicit step is limited to 0.17 by the Maxwell CFL bound. At equal Dt the
midpoint fields reproduce the explicit run. The energy error grows as Dt^2 and
is gained in the nonlinear stage (t=150..300), then stays at a plateau; the
half-step lag of the diagnostics oscillates by about 1e-4. At Dt=0.6 the
electrostatic noise level and the energy error exceed the fixture limits
(4 and 0.005), so the step is limited by accuracy, not by stability. The
analysis expects slices `PlaneZ_003`; since 5d4a31b the planes are written as
`PlaneZ_004` and were linked under the old name for this comparison.

The same fixture on a coarser grid (15x15x3, dx=dy=0.6, dz=0.5, 337,500
electrons; explicit CFL step 0.32) separates the step from the field flow:

| Field flow, Dt | max abs(H-H0)/H0 | W_E late/early | W_B peak |
|---|---|---|---|
| explicit, 0.15 | 5.9e-4 | 1.74 | 0.0707 |
| explicit, 0.3 | 2.2e-3 | 2.37 | 0.0710 |
| midpoint, 0.3 | 2.2e-3 | 2.59 | 0.0712 |
| midpoint, 0.6 | 8.6e-3 | 5.34 | 0.0712 |

At equal Dt the explicit and midpoint errors coincide: the Dt^2 energy error
belongs to the splitting of the particle-field coupling, which is explicit in
both. Midpoint fields only remove the Maxwell CFL bound; the step remains limited
by the accuracy of that coupling.

### Open walls, 2026-12-03

Scaled Canon trap (30x30x100 cells, dx=0.5, dt=0.25, open cylinder R=7.5 and
Z ends, two coils, electron and ion injection, energy table every step, 800
steps, 8 threads, `USE_TIMERS=OFF`), the unfused version of the stark run
(f001b56) against this one:

| Particles at step 800 | f001b56 | Fused pass |
|---|---|---|
| 9.4e3 per species | 11.8 s | 9.3 s |
| 9.4e5 per species | 58.3 s | 26.4 s |

The populations agree (942854 ions in both, 942369 and 942368 electrons). The
energy error now subtracts the injected energy and adds the energy lost at the
walls: 3.8e-6 of 0.276 at step 800 (before, the injected energy itself).

### Resident CUDA, 2026-12-03

`BEREN_SYMPLECTIC_CUDA=1` (build with `ENABLE_CUDA=ON`) keeps the fields and the
charged species on the device (`simulation/symplectic/cuda/cuda_symplectic.cu`). The
particles are coordinate planes sorted by storage cell; one block advances one
occupied bucket with its B, E and current patches in shared memory, as the host pass. Near
open walls a thread follows its particle flow by flow with the same clipping and
absorption tail. A counting sort after each pass drops the absorbed particles,
rebuckets the rest and lists the occupied cells for the next pass. The field flow uses the storage Yee curls of the resident ECSIM
with the wall masks of the host conditions. The host keeps the neutrals and the
injection (uploaded each step). The energies, div B, and div E and the nodal charge
of the Gauss defect are measured on the device. Fields and species currents are
copied to the host only for a step at which an output reads them
(`IDiagnosticOutput::reads_fields`), particles only when an output asks for a snapshot.

`tests/unit/cuda/symplectic_cuda.cpp` runs the same steps on host and device: a periodic
two-species plasma and the open cylinder with coils and injection (98 wall losses).
Fields agree to 1e-15 of their scale; particles, currents, the Gauss defect and the
diagnostic values to 1e-11.

The trap above with the energy table every step, annenkov (Ryzen 3800X, 8 threads,
against GTX 1660 Ti, whose FP64 rate is 1/32 of FP32):

| 800 steps, 9.4e5 per species | Host | Device |
|---|---|---|
| Energy table every 50 steps, console summary every step | 33.1 s | 17.8 s |
| Energy table every 50 steps | 24.9 s | 14.0 s |

Both runs end with the same populations and energy error (3.764e-6). Copying the
fields at every diagnostic call and one block per storage cell, empty or not, cost
20.7 s and 16.3 s. The console summary still costs about 5 ms per step on the device:
the Gauss defect finishes on the host (density conditions, wall mask, norms).
