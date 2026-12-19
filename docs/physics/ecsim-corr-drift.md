# Experimental guiding centers in ECSIM-Corr

Set these entries in system_config.json for a collisionless periodic box without damping.

```json
{
  "Scheme": "ecsim_corr",
  "DriftKinetic": ["Electrons"],
  "Dt": 2.0,
  "CorrectorPasses": 1,
  "ExternalFieldB": [{"uniform_field": {"value": [0, 0, 50]}}]
}
```

The default is off. A nonempty array selects charged species by exact name.
The selected species follow guiding centers in the total magnetic field and
contribute magnetization. Other charged species use the two ordinary Corr
half paths and the Boris velocity update. In the example, use the name
`Electrons` in particles_config.json and include a positive ion species.
The boolean `true` retains the earlier prescribed-field experiment for all
charged species with no magnetic feedback or magnetization current.

For each reduced species use a smooth nonvanishing guide, a small
gyroradius relative to the field scale and
slow electric fields. Resolve parallel transport, bounce motion and drifts.
Keep the guiding-center displacement below one cell in each direction.
The example gives |q|B dt/m = 100 for electrons. Check the ordering for
ions separately. A large electron value alone says nothing about the ions.

For a selected species input positions are guiding centers. Input velocities encode parallel speed
u and perpendicular energy mu B in the local guide frame. The direction of
the perpendicular component is arbitrary. It cannot be used for gyrophase,
flow or gyrophase-resolved diagnostics. Use the deposited current for transport.
Distances are in c/omega_pe, time in 1/omega_pe, speeds in c, masses in m_e,
charges in positive e and fields in m_e c omega_pe/e. mu = m v_perp²/(2 B)
excludes the density weight mpw.

## Equations and comparisons

[Glinskiy, Timofeev and Berendeev (2024)](https://doi.org/10.1016/j.cpc.2024.109318)
introduced the 1D semi-implicit model. Numbering here follows
[Glinskiy, Timofeev and Prikhodko, arXiv:2602.00552v1](https://arxiv.org/pdf/2602.00552v1),
section II A, equations (1)–(3), (6)–(16). Their axial electric and mirror
forces conserve mu. The CUDA implementation in code_cuda-master uses
Particle::finalpush and finalpush_boundary_conditions in Particles/Particles.cu,
then Fields/correction.cu adds sum_magnetic_delta and scales v1.

In 3D, corr_drift::push uses the same static-field equations as xpic
3ce0663 src/algorithms/drift_kinetic_push.cpp and Beren3D 42a909e5
simulation/drift_kinetic/drift_kinetic_push.h. Define b = B/|B| and evaluate
at the midpoint in position and u.

    F = q E - mu grad |B|
    B* = B + (m u/q) curl b
    dR/dt = (u B* + F cross b/q) / (b dot B*)
    du/dt = F dot B* / (m b dot B*)

This retains electric, grad-B and curvature drift. A fixed-point iteration
solves only the slow motion. Failure to converge or a singular effective
field stops the step. The drift-Lorentz experiment at 6e881204 keeps a
rotating velocity and adjusts the split path and sampled mirror fraction.

## Field coupling

SimulationEcsimCorr::advance_guiding_centers uses linear Yee gathers of
edge E and face B. Centered differences across one cell give grad |B| and
curl b. A single straight Esirkepov path joins the endpoints, with periodic
folding. Starting at E^n, one plus CorrectorPasses trial currents refine
the midpoint electric field. The ordinary ECSIM matrix at the guiding-center
start positions and kinetic half-step positions is an approximate Jacobian.
Its Boris point current is discarded. Each refinement evaluates both trial
currents from the same field without committing the particle updates.

In array mode both pushers use the lagged B_external + B^n throughout
the field passes. The accepted Maxwell solve advances the perturbation.
The final guiding-center energy and velocity use B_external + B^{n+1}.
This is a time-lagged approximation for slowly varying magnetic fields.
It omits polarization and terms involving the time derivative of b.

### Magnetization and work

At each trial and final evaluation deposit the intrinsic magnetic dipoles
at the path midpoint using the transpose of the linear face gather.
This follows the negative dipole sign in Beren3D 42a909e5
`YeeCoupling::deposit_magnetization`. That implementation averages two
quadratic endpoint shapes and uses both field levels. Here the spatial
midpoint and lagged unit direction are available before the field solve.

    M = -sum_p mpw mu b S_B
    J = J_path + curl_B M
    dt <E_mid, curl_B M> = dt <curl_E E_mid, M> = -<B^{n+1} - B^n, M>

The last identity follows from periodic Yee adjointness and Faraday's law
for the evolved fields. Fold M before taking its curl. The curl contributes
zero discrete divergence. External electric work enters the particle
balance separately through the total E in W. Adding another magnetic
work term would count the induced electric work twice.

For each reduced species, use one copy of the periodic mesh and compute

    W = dt sum_grid J dot ((E^n + E^{n+1})/2 + E_external)
    delta K = sum_p mpw [m (u'² - u_n²)/2 + mu (B_end - B_start)]
    lambda² = 1 + (W - delta K) / sum_p mpw m u'²/2

Here B in the energy is the local strength at each endpoint. Scaling only u' preserves mu.
This work form accounts for the mirror defect of (14)–(16) with a different
predictor and 3D current. The correction is global per species and becomes
ill-conditioned for cold parallel motion. Nonpositive factors fail the step.

## Limits and checks

This experiment assumes weak, slowly changing magnetic perturbations.
It has no adaptive switching, subcycling, walls or collisions. Only the
full-orbit species resolve gyromotion, subject to timestep accuracy. The
periodic mirror can test reflection and passage through a throat. It
cannot determine escape rates through open ends.

OpenMP distributes occupied cells across threads. Each cell accumulates
ordinary paths in one buffer. Rebased segments use their own stencil and
atomic scatter. The per-species endpoint buffers survive across steps.
Offsets are rebuilt after rebinning, and previous trial endpoints serve as
initial guesses only within a single step. The stopping tolerance is unchanged.

Run `ctest --test-dir _build_cpu -V -R '^corrector_passes$'` for uniform drift,
grad-B, an axial quadratic mirror, periodic transport and balances. The first mirror
check uses analytic fields on axis. It does not validate a 3D coil geometry.

The grid_mirror test adds two divergence-free Fourier modes on a 32 × 2 × 32
mesh. On x = 4 their axial strength is 100 − 20 cos(k z), k = pi/4. Two
oppositely charged markers have identical axial motion, so their transport
currents cancel. Starting at z = 0 with u = 0.05 and v_perp = 0.2 gives
mu = 0.00025. The continuous turning point follows from mu times the change
in field strength equaling the initial parallel energy. The first turning time
is K(sin(k z_turn/2)) / (k sqrt(20 mu)), where K uses the elliptic modulus.
This tests mirror force, interpolation and the magnetic term in the work
correction together. It does not test the magnetic response of the plasma.


The hybrid loss-cone test uses the same mirror with a dilute electron
and an ion of mass 1836. Initial parallel speeds 0.05 and 0.17 lie on
opposite sides of the loss threshold sqrt(0.02). The hybrid work test also
checks an independent scalar path deposit, the sign and amplitude of the
periodic curl, magnetic work, ion rotation and the accepted electron mu.

Run the thermal periodic mirror with the following command from the root.

```bash
python3 tests/integration/hybrid_mirror.py --binary _build_cpu/beren3d --threads 4 --steps 40
```

This creates a fresh directory with inputs and diagnostics. The box has
16 × 4 × 16 cells, eight particles per cell per species and dt = 1.
The prescribed field varies between 80 and 120 in normalized units.

### Comparing short trajectories across threads and revisions

```bash
python3 tests/integration/check_mirror_state.py --binary _build_cpu/beren3d --threads 4
```

This runs six steps on one and four threads, checks energy and continuity
at each step, then reads the final recovery files. Both runs must preserve
particle counts. For the prescribed guide (ion mass 2), compare fields,
positions, parallel speeds and magnetic moments. The two modes give
Bx = 20 sin(kx) sin(kz) and Bz = 100 + 20 cos(kx) cos(kz), k = pi/4.
Interpolate their samples on x and z faces before projecting velocities.
The transverse direction can change between implementations.

Add `--fixed-reference /path/to/old/beren3d` to use an earlier build
(e.g. 8bb72a57) for the serial prescribed-guide run. The hybrid runs
(ion mass 1836) always use the current build and compare every stored
field and particle component, including the transverse encoding.
The absolute tolerance of 1e-10 in normalized units allows for repeated
orbit solves (stopping scale 1e-13) and different reduction orders.
This short comparison assumes distinct sorted positions and no changes
in periodic image between runs. It checks reproducibility, not convergence
in time or accuracy over a full bounce.
