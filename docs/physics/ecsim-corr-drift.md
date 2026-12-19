# Experimental guiding centers in ECSIM-Corr

Set these entries in system_config.json for a collisionless periodic box without damping.

```json
{
  "Scheme": "ecsim_corr",
  "DriftKinetic": true,
  "Dt": 2.0,
  "CorrectorPasses": 1,
  "ExternalFieldB": [{"uniform_field": {"value": [0, 0, 50]}}]
}
```

All charged species must be magnetized. The default is off. Use a smooth
stationary guide field, small gyroradius relative to the field scale and
slow electric fields. Resolve parallel transport, bounce motion and drifts.
Keep the guiding-center displacement below one cell in each direction.
The example gives |q|B dt/m = 100 for electrons. Check the ordering for
ions separately. A large electron value alone says nothing about the ions.

Input positions are guiding centers. Input velocities encode parallel speed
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

## Coupling and limits

SimulationEcsimCorr::advance_guiding_centers uses linear Yee gathers of
edge E and face B. Centered differences across one cell give grad |B| and
curl b. A single straight Esirkepov path joins the endpoints, with periodic
folding. Starting at E^n, one plus CorrectorPasses trial currents refine
the midpoint field using the ordinary ECSIM matrix assembled at R^n as
an approximate Jacobian. Its Boris point current is discarded. The final
path current drives the existing Corr endpoint Maxwell solve.

For each species, use one copy of the periodic mesh and compute

    W = dt sum_grid J_path dot ((E^n + E^{n+1})/2 + E_external)
    delta K = sum_p mpw [m (u'² - u_n²)/2 + mu (B_end - B_start)]
    lambda² = 1 + (W - delta K) / sum_p mpw m u'²/2

Here B in the energy is the guide strength. Scaling only u' preserves mu.
This work form accounts for the mirror defect of (14)–(16) with a different
predictor and 3D current. The correction is global per species and becomes
ill-conditioned for cold parallel motion. Nonpositive factors fail the step.

Only prescribed B enters particle dynamics. Maxwell evolves the perturbation
but there is no magnetic feedback, polarization or magnetization current.
This limits the experiment to weak magnetic perturbations. It does not
describe diamagnetic equilibrium or resolve cyclotron resonances. There is
no adaptive switching, subcycling, wall model or collision operator here.
The orbit loop is serial. No speedup is assumed.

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
