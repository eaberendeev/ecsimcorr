# Experimental guiding centers in ECSIM-Corr

**Experimental configuration only.** A single corrector pass can amplify
even a spatially uniform transverse perturbation. See the [large-step
checks](#large-steps-and-the-single-corrector-pass) before using this input.
A cold parallel population or a single reflected particle can exhaust
the energy available for correction. Extra passes do not guarantee stability.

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
Restrict this approximation to frequencies well below the electron gyrofrequency,
weak perturbations and negligible electron polarization relative to the ion
response. The lagged magnetic direction retains only the linear part of
the change in field strength. At fixed position the missing term starts at
|delta B_perp|²/(2|B|), which can affect the parallel work correction.
Use a curl-free imposed electric field with a static imposed magnetic field.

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

## Large steps and the single corrector pass

The hybrid path at 7b68f03d is unstable in the FMS cases below with
`CorrectorPasses=1`. Reproduce the failure on the standard Beren wave grid
with the first command. The second isolates the linear response. It checks
agreement with the current algorithm, including its unstable modes.

```bash
python3 tests/integration/hybrid_fms.py --binary _build_cpu/beren3d --field 0.2 --dt 50 --passes 1
python3 tests/integration/check_hybrid_response.py --binary _build_cpu/beren3d
```

### Uniform transverse mode

Use one periodic cell with B along z, unit densities, electron and ion
charges −1 and +1, masses 1 and 100. Start with zero perpendicular
velocities, finite parallel temperatures and a uniform Ex of 1e-6.
Gradients, the curl of magnetization and magnetic induction vanish.
Rescaling changes the parallel energy at second order in the perturbation.
The ion velocity scale also differs from unity only at second order.

Write each transverse vector as x − i y, so crossing with z acts as i.
Let h = dt/2, a = h B and V be the ion velocity at n. For trial field P
the mean ion velocity from Boris is U = R (V + h P/100). The linear
coefficients below include h from Ampere's law.

    R = 1/(1 − i a/100)
    L_i = h² R/100
    L_e = h²/(1 + i a)
    D_e = −i h/B

Here L_e comes from the full-orbit response in assembleLmat2, whereas
D_e comes from electron charge times the E cross B drift in deposit_paths.
The resulting fixed point P* and error factor G for refine_predicted_field are

    P* = (E − h R V)/(1 + D_e + L_i)
    G = (L_e − D_e)/(1 + L_e + L_i).

Starting at E, the pass numbered −1 supplies the predictor, followed by
N = CorrectorPasses field refinements. The committed orbit and Maxwell
solve give the linear map on (E, V)

    P = P* + G^(N+1) (E − P*)
    E_new = E − 2 (D_e P + h U)
    V_new = 2 U − V.

| B | dt | abs(G) | Spectral radius of full step, N=1 |
|---:|---:|---:|---:|
| 0.2 | 2 | 2.4751 | 60.082 |
| 0.2 | 5 | 1.7049 | 72.506 |
| 0.2 | 10 | 0.9514 | 45.275 |
| 0.2 | 50 | 0.1979 | 9.884 |
| 1 | 10 | 0.1857 | 1.124 |

The inner iteration can contract while repeated time steps amplify the
field. At B = 0.2, dt = 50 and N = 1 the measured amplitude after three
steps is 965.12 times the seed. The relative complex field error against
the linear map stays below 4.1e-8. Replacing L_e by D_e in this algebra
makes G zero. This argument covers only the uniform mode and does not
establish stability for a spatially varying plasma.

### Fast magnetosonic wave

The setup follows xPIC 3ce0663 hybrid_drift_kinetic_ex2_fms and the
Beren wave_cases kinetic root. Use 32 × 1 × 1 cells of side 10, 64 markers
per cell per species, Te = Ti = 1 keV, ion mass 100, dBz/B = 0.05 cos(kx).
The full-orbit control uses `--full-orbit`. The xPIC transverse size is available with `--transverse 4`. Its adaptive
electron substeps and field iteration differ from this method.
The checker requires two periods, frequency error below 2%, relative
energy balance below 1e-8 and continuity below 1e-10. As a guard against
unphysical growth in this small standing wave, peak electric energy must
stay below the initial magnetic perturbation energy.

| B | dt | N | Last completed step / target | Outcome |
|---:|---:|---:|---:|---|
| 0.2 | 50 | 1 | 3 / 614 | Displacement reaches one cell |
| 0.2 | 50 | 16 | 574 / 614 | Same stop after ion energy fell 23% |
| 0.2 | 50 | 20 | 273 / 614 | Linear solver failure |
| 1 | 5 | 1 | 19 / 1340 | Invalid parallel energy correction |
| 1 | 10 | 1 | 33 / 670 | Same stop |
| 1 | 20 | 1 | 27 / 335 | Same stop |
| 2 | 5 | 1 | 137 / 680 | Same stop |
| 1 | 5 | 8 | 1340 / 1340 | Frequency error 0.513% |
| 1 | 10 | 4 | 670 / 670 | Frequency error 0.514% |
| 1 | 20 | 4 | 335 / 335 | Frequency error 0.517% |
| 2 | 5 | 4 | 680 / 680 | Frequency error 0.486% |

Extra passes were diagnostic. At B = 1 and dt = 5 even N = 4 stops after
1243 steps. With N = 1 and no initial wave the hybrid still fails at
B = 1, dt = 10 and B = 0.2, dt = 50. Full-orbit Corr at N = 1 completes
the B = 1, dt = 10 wave with 0.095% frequency error but fails the
B = 0.2, dt = 50 wave after 159 steps. On the 32 × 4 × 4 hybrid grid
at B = 0.2, dt = 50, N = 1 the field solve reaches 300 iterations on the
first step. The uniform mode analysis above cannot explain every failure.

### Mirror and other orbit checks

```bash
ctest --test-dir _build_cpu -V -R '^corrector_passes$'
OMP_NUM_THREADS=2 _build_cpu/tests/unit/corrector_passes --bounce-scan
OMP_NUM_THREADS=2 _build_cpu/tests/unit/corrector_passes --bounce 64 0.5
```

The last command reproduces a failure. The dilute hybrid pair from the
loss-cone test starts at z = 0 with electron u = 0.05. Measure the next
upward crossing by linear interpolation across the periodic seam.
The continuum period is 116.945. Runs to t = 128 on 32 × 2 × 32 cells
with N = 1 give periods 118.115, 117.738, 117.605, 117.510 and 117.508
at dt = 4, 2, 1, 0.5 and 0.25. At dt = 0.5 the 16-cell period is 122.776.
On 64 cells the parallel correction fails at t = 87.5 near the second
reflection (3T/4 = 87.709). At dt = 1 and 2 the periods are 116.635 and
116.872. These data do not establish an order for the coupled scheme.

The smooth quadratic mirror isolates the orbit solver and checks the
midpoint phase at every step. Halving dt from 4 to 0.25 reduces the
relative frequency error from 1.30% to 0.00521%. The aligned nonlinear
grad-B test uses xPIC ex9 geometry with an analytic guiding-center
reference. Relative drift errors at 16, 32, 64 and 128 cells are 2.21%,
0.567%, 0.141% and 0.0353%. The parallel acceleration check follows xPIC
ex11 through reversal at t = 100 and verifies work up to t = 300.
These prescribed-field tests exclude self-consistent field errors.

### Isolating the second reflection

A scalar zero-density calculation reproduces the failure at t = 87.5
without a Maxwell solve, corrector iterations or ion dynamics. On the axis
let d = 8/N, k = pi/4 and interpolate the samples
B_j = 100 − 20 cos(k d/2) cos(k j d) linearly in z. The first cosine factor
is the x interpolation between two Yee faces. Start with u = 0.05, z = 0
and mu = 0.02/B(0). For step length dt iterate the first three equations
to the midpoint fixed point, then apply the scalar work correction.

    z_mid = z + dt (u + v)/4
    g = [B(z_mid + d/2) − B(z_mid − d/2)] / d
    v = u − dt mu g
    z_new = z + dt (u + v)/2
    K_target = u²/2 − mu [B(z_new) − B(z)]
    u_new = sign(v) sqrt(2 K_target)

At N = 64 and dt = 0.5 the step from t = 87 starts with z = −0.919037765
and u = −0.001300265. The centered gradient is −10.35773 while the slope
over the actual displacement is −10.53189. The particle has 8.45345e-7
of parallel energy and needs 8.59541e-7 to reach the proposed endpoint.
The target is −1.41961e-8. No real rescaling of the parallel velocity
can pay this difference. This local work defect is independent of the
uniform transverse instability. For the successful 32-cell runs this
scalar calculation reproduces all five periods to the displayed precision.
