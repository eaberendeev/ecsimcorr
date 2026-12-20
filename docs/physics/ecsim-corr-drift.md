# Experimental guiding centers in ECSIM-Corr

**Experimental configuration only.** In array mode, a single corrector pass
(`CorrectorPasses = 1`) uses a linearized drift-kinetic/Boris response matrix,
Faraday-centered trial magnetic fields, endpoint-averaged quadratic
magnetization and a symmetric Itoh-Abe discrete gradient for the mirror force.
It omits electron polarization drift and terms proportional to $\partial_t \mathbf{b}$;
restrict use to frequencies well below the electron gyrofrequency, weak
perturbations and negligible electron polarization relative to ions.
The global parallel velocity rescaling still requires finite parallel kinetic
energy whenever an electric work defect remains.

Set these entries in system_config.json for a collisionless domain without damping
(periodic box, open absorbing walls, `er0` electrodes in `overwrite` or `solv` mode,
or `CylinderDomain`).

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

This retains electric, grad-B and curvature drift. A fixed-point Picard
iteration solves the midpoint system and falls back to damped 4×4
finite-difference Newton if Picard stalls. Failure to converge or a singular
effective field stops the step. The drift-Lorentz experiment at 6e881204 keeps
a rotating velocity and adjusts the split path and sampled mirror fraction.

## Field coupling

SimulationEcsimCorr::advance_guiding_centers uses $C^1$ quadratic B-spline
($S_2$) Yee-face gathers for $\mathbf{B}$. Exact analytical $S_2$ derivatives
give $\nabla \times \mathbf{b}$ without finite-difference steps. For the mirror
force along a displacement $\Delta \mathbf{R} = \mathbf{R}^{n+1} - \mathbf{R}^n$,
`corr_drift::Guide::sample_step` builds a symmetric Itoh-Abe discrete gradient
$\mathbf{G}_B$ from cancellation-free piecewise-quadratic secants along each
coordinate axis:

    G_B dot (R^{n+1} - R^n) = delta|B|_spatial
    delta|B|_spatial = 1/2 [ (|B^n(R^{n+1})| - |B^n(R^n)|)
                           + (|B'_{end}(R^{n+1})| - |B'_{end}(R^n)|) ].

This satisfies the discrete chain rule to machine precision with zero
cross-axis leakage and a $C^0$ continuous limit as any displacement component
vanishes, eliminating turning-point mirror energy defects. A single straight
Esirkepov path joins the guiding-center endpoints, with periodic folding. Both
pushers gather each E component with linear weights along the edge and
quadratic weights transverse to it. These are the infinitesimal transport
current weights. Finite path deposition still integrates the path, so the
midpoint gather is only approximately adjoint.

For h = dt/2, freeze B and the support at the initial guiding center or
the kinetic half-step position. In the units above let w = mpw, e be
a Cartesian basis vector and t = h q B/m. The corresponding column of
the local response h dJ/dE in corr_drift::response_column is

    guiding center     w h q [e cross B + (t dot e) B] / |B|²
    full orbit         w h² q² [e + e cross t + (t dot e) t] / [m (1 + |t|²)].

The first follows by differentiating the uniform-guide drift and midpoint
parallel impulse above. The second follows by solving the Boris midpoint
equation. With G the edge gather, sum G^T (h dJ/dE) G into L. This
approximation omits changes of support, guide gradients, curvature and
the magnetization derivative. Trial currents include the actual paths
and, in array mode, curl M.

Start the predictor from `fieldE0` (zero when no electrode is present, or the
prescribed `er0` ring field) to evaluate the intercept $J(E_0)$, including
imposed `ExternalFieldE`. The Maxwell right side still includes $E^n$.
One predictor and `CorrectorPasses` refinements use the same $I - M + L$,
filtered by `bc_handler.apply_to_operator` on open, `er0` and cylinder walls.
Restarted GMRES (`srcBeren/fields/gmres.h`) with diagonal
right preconditioning (`Eigen::DiagonalPreconditioner`) handles the skew-symmetric
staggered Hall response and verifies the true unpreconditioned residual. Only the
final commit pass updates particles and captures `ParticleBoundaryEvents`.

In array mode, after the initial $J(E_0)$ intercept pass (`pass = -1`), every
trial and commit pass updates the magnetic field from the trial midpoint
electric field via Faraday's law:

    B'_{end} = B^n - dt curl_E E'
    B'_{mid} = B_external + 1/2 (B^n + B'_{end}).

Both pushers evaluate orbits in the time-centered field $\mathbf{B}'_{\text{mid}}$,
while start-of-step guiding-center projection ($u, \mu$) always uses
$\mathbf{B}_{\text{external}} + \mathbf{B}^n$ to match the accepted frame of the
previous step. Using a lagged $\mathbf{B}^n$ instead of $\mathbf{B}'_{\text{mid}}$
turns the $\nabla B$ and curvature drift currents into a high-$k$ anti-diffusive
instability ($+\frac{1}{2}\beta_e \frac{\Delta t}{2} k^2 \mathbf{E}$ in
Ampere's law) that drains parallel electron energy into Nyquist modes.
The model still omits electron polarization drift and terms involving
$\partial_t \mathbf{b}$. Restrict it to frequencies well below the electron
gyrofrequency, weak perturbations and negligible electron polarization relative
to the ion response. Use a curl-free imposed electric field with a static
imposed magnetic field.

### Magnetization and work

At each trial and final evaluation deposit the intrinsic magnetic dipoles at
both endpoints of the guiding-center step using the exact transpose of the
quadratic ($S_2$) Yee-face gather and the exact betatron direction
$\hat{\mathbf{b}} = (\mathbf{B}^n_{\text{full}} + \mathbf{B}'_{\text{end,full}}) / (|\mathbf{B}^n_{\text{full}}| + |\mathbf{B}'_{\text{end,full}}|)$:

    M = -1/2 sum_p mpw mu [ b_hat(R^n) S2_B(R^n) + b_hat(R^{n+1}) S2_B(R^{n+1}) ]
    J = J_path + curl_B M
    dt <E_mid, curl_B M> = dt <curl_E E_mid, M> = -<B^{n+1} - B^n, M>
                         = sum_p mpw mu * 1/2 [ (|B^{n+1}(R^n)| - |B^n(R^n)|)
                                              + (|B^{n+1}(R^{n+1})| - |B^n(R^{n+1})|) ].

This follows the negative dipole sign and endpoint quadratic averaging in
Beren3D 42a909e5 `YeeCoupling::deposit_magnetization`. Because
$\hat{\mathbf{b}} \cdot (\mathbf{B}_1 - \mathbf{B}_0) = |\mathbf{B}_1| - |\mathbf{B}_0|$
identically to all orders in $\Delta \mathbf{B}$, the temporal betatron work
and the spatial discrete-gradient work sum identically to
$\mu (|\mathbf{B}^{n+1}(\mathbf{R}^{n+1})| - |\mathbf{B}^n(\mathbf{R}^n)|)$
when $\mathbf{E}' = \mathbf{E}_{\text{mid}}$ (zero $O(|\Delta \mathbf{B}_\perp|^2/(2|B|))$
defect). Fold M before taking its curl. The curl contributes zero discrete
divergence. External electric work enters the particle balance separately
through the total E in W. Adding another magnetic work term would count the
induced electric work twice.

For each reduced species, use one copy of the periodic mesh and compute

    W = dt sum_grid J dot ((E^n + E^{n+1})/2 + E_external)
    delta K = sum_p mpw [m (u'² - u_n²)/2 + mu (B_end - B_start)]
    lambda² = 1 + (W - delta K) / sum_p mpw m u'²/2

Here B in the energy is the local quadratic strength at each endpoint. Scaling
only u' preserves mu. Re-orthogonalizing the transverse axis with a relative
guard preserves both u and mu even when $\mathbf{v}$ is nearly aligned with
$\mathbf{b}$. The zero-parallel-energy defect guard scales with the species
kinetic energy. This work form accounts for the remaining finite-path electric
work defect while exact mirror and betatron balances keep $\lambda - 1$ small.

## Boundaries and walls

`DriftKinetic` supports:
- Periodic axes (`periodic`) and mixed periodic/open boxes (`open` absorbing walls).
- Radial electrodes (`er0`) in both `"overwrite"` and `"solv"` modes, preserving the
  prescribed Dirichlet ring field in both `fieldEp` and `fieldEn`.
- Cylindrical walls (`CylinderDomain` with `open` on `Face::CYLINDER`), depositing
  absorption tails via `visit_current_path` so charge continuity holds to rounding
  on every interior node whose six surrounding `E` edges are solved.

Reflecting wall conditions (`electron_reflection`, `bphi`), `Collider`, collisions
and field damping remain rejected explicitly in `SimulationEcsimCorr::init_fields()`.

For non-periodic walls:
- `corr_drift::Guide` wraps only periodic axes, clamps non-periodic magnetic reads
  beyond storage (only reachable for wall-crossing endpoints since every interior
  point in `[0, N]` fits its full $S_2$ Yee-face stencil inside `GHOST_CELLS = 1`),
  and zeroes out-of-storage electric samples safely.
- `corr_drift::deposit_paths` records wall-crossing `ParticleBoundaryEvents` on the
  commit pass against the stored particle address before `finish_paths` applies the
  energy correction and `bc_handler.apply_to_particles` removes absorbed particles
  and credits their kinetic energy to `totalLostEnergy`.
- Magnetization deposits go to periodic owners. `copy_periodic_nodes` fills their aliases. The code zeroes
  outside magnetic faces (`apply_to_fields(..., FieldType::MAGNETIC)`), takes
  `curl_B M`, and masks only non-periodic walls (`apply_nonperiodic_to_fields`) so
  periodic axes are never double-folded and discrete work adjointness holds at open
  and cylindrical walls.

## Limits and checks

This experiment assumes weak, slowly changing magnetic perturbations.
It has no adaptive switching, subcycling, reflecting walls, damping or collisions.
Only the full-orbit species resolve gyromotion, subject to timestep accuracy.
Wall tests cover absorption with no secondary emission. The shared wall handler
accepts `second_emission`, but guiding-center birth velocities and energy accounting
have not been validated for that combination. Leave it disabled for these cases.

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

Add `--fixed-reference /path/to/old/beren3d` to use a build with
the same gather and predictor for the serial prescribed-guide run. The hybrid runs
(ion mass 1836) always use the current build and compare every stored
field and particle component, including the transverse encoding.
The absolute tolerance of 1e-10 in normalized units allows for repeated
orbit solves (stopping scale 1e-13) and different reduction orders.
This short comparison assumes distinct sorted positions and no changes
in periodic image between runs. It checks reproducibility, not convergence
in time or accuracy over a full bounce.

## Large steps and the single corrector pass

The first command checks the standing wave. The second compares the
uniform response to an independent coupled implicit midpoint solution.
For one pass it follows 20 steps at each of seven (B, dt) pairs.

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
The current predictor uses D_e below in place of the old L_e. Thus G
vanishes and the uniform linearized step is the midpoint map for
dE/dt = i E/B − V and dV/dt = (E + i B V)/100. Its spectral radius is one.

#### Historical control at a3724a3b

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

With one corrector pass (`CorrectorPasses = 1`), the drift-kinetic response,
Faraday-centered $\mathbf{B}'_{\text{mid}}$, endpoint-averaged quadratic
magnetization and Itoh-Abe discrete gradient pass all seven 1D FMS cases:

| B | dt | Completed / target | Frequency error | Peak E / wave B0 | Max energy balance |
|---:|---:|---:|---:|---:|---:|
| 0.2 | 50 | 614 / 614 | 0.875% | 0.0397 | 1.52e-15 |
| 0.2 | 25 | 1228 / 1228 | 0.918% | 0.0581 | 6.69e-15 |
| 0.2 | 10 | 3070 / 3070 | 0.913% | 0.0336 | 3.33e-15 |
| 1 | 5 | 1340 / 1340 | 0.577% | 0.0144 | 3.65e-14 |
| 1 | 10 | 670 / 670 | 0.577% | 0.0148 | 1.80e-13 |
| 1 | 20 | 335 / 335 | 0.580% | 0.0143 | 1.73e-13 |
| 2 | 5 | 680 / 680 | 0.557% | 0.0493 | 1.49e-12 |

All seven cases keep charge continuity $L_\infty \le 2.2 \times 10^{-16}$.
With the lagged $\mathbf{B}^n$ field before centering, the `B = 0.2` runs
amplified the Nyquist $(E_y, B_z)$ mode through the lagged $\nabla B$ drift
(`B = 0.2, dt = 25` stopped at step 990 with peak E / wave B0 = 25.7;
`B = 0.2, dt = 10` stopped at step 1723 with peak E / wave B0 = 28.2;
`B = 0.2, dt = 50` finished 614 steps with peak E / wave B0 = 0.420; and on
`32 × 4 × 4` cells it stopped at step 182 after peak E exceeded the initial
wave energy). Centering $\mathbf{B}'_{\text{mid}}$ eliminates that Nyquist
instability; on `8 × 4 × 4` at `B = 0.2, dt = 50` the hybrid run stays 12×
quieter in electric energy than the full-orbit control (`peak E / B0 = 0.30`
versus `3.63`), limited by 3D parallel thermal particle noise at 64 ppc.

#### Historical wave control at a3724a3b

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
OMP_NUM_THREADS=4 _build_cpu/tests/unit/corrector_passes --bounce-scan
OMP_NUM_THREADS=4 _build_cpu/tests/unit/corrector_passes --bounce 64 0.5
```

All three commands pass. The dilute hybrid pair from the loss-cone test starts
at z = 0 with electron u = 0.05. Measure the next upward crossing by linear
interpolation across the periodic seam. The continuum period is 116.945. Runs
to t = 128 on 32 × 2 × 32 cells with N = 1 give periods 118.086, 117.776,
117.699, 117.680 and 117.675 at dt = 4, 2, 1, 0.5 and 0.25 (clean second-order
convergence in dt). On 64 × 2 × 64 cells at dt = 0.5 the run now completes both
reflections with period 117.141 (0.17% error, second-order spatial convergence
relative to 32 cells).

The smooth quadratic mirror isolates the orbit solver and checks the
midpoint phase at every step. Halving dt from 4 to 0.25 reduces the
relative frequency error from 1.30% to 0.00521%. The aligned nonlinear
grad-B test uses xPIC ex9 geometry with an analytic guiding-center
reference. Relative drift errors at 16, 32, 64 and 128 cells are 2.13%,
0.549%, 0.136% and 0.0341%. The parallel acceleration check follows xPIC
ex11 through reversal at t = 100 and verifies work up to t = 300.
These prescribed-field tests exclude self-consistent field errors.

### Historical note: isolating the second reflection (before discrete gradient)

Before introducing the $C^1$ quadratic magnetic gather and symmetric Itoh-Abe
discrete gradient, a scalar zero-density calculation reproduced the turning-point
failure at t = 87.5 on 64 cells without a Maxwell solve, corrector iterations
or ion dynamics. On the axis let d = 8/N, k = pi/4 and interpolate the samples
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

At N = 64 and dt = 0.5 the step from t = 87 started with z = −0.919037765
and u = −0.001300265. The centered gradient was −10.35773 while the slope
over the actual displacement was −10.53189. The particle had 8.45345e-7
of parallel energy and needed 8.59541e-7 to reach the proposed endpoint,
leaving a negative target −1.41961e-8. With the discrete gradient
$\mathbf{G}_B \cdot \Delta \mathbf{R} = |\mathbf{B}(\mathbf{R}^{n+1})| - |\mathbf{B}(\mathbf{R}^n)|$,
the mirror work defect vanishes identically at every step, eliminating the
overshoot and enabling the 64-cell run above to pass.
