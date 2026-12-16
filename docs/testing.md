# Testing

## Selection and acceptance

Run the [build](../AGENTS.md#first-run-from-the-repository-root) first.
Measured on a Xeon E5-2630 v3, GCC 13.3 Release, timers off. Times are indicative.
CTest commands below run inside _build_cpu with --output-on-failure. A zero test
count is a failure. Labels overlap. In particular unit includes integration smoke.

| Change or purpose | Command | Measured | Pass criterion |
| --- | --- | --- | --- |
| Every C++ change | `ctest -L unit` | 39 in 14.5 s | All assertions pass |
| Numerics, particles, walls or solver | `ctest -L invariant` | 12 in 4.8 s | Independent algebra, conservation and boundary checks pass |
| Restart, diagnostics or field response | `ctest -L regression` | 7 in 2.3 s | State, output and assembly comparisons pass |
| Periodic physics | `ctest -R '^physics_scenarios$'` | about 1 s | All nine scheme/case combinations pass |
| Particle storage or collision validation | `ctest -L validation` | 2 in 225 s | Particle stress case and bounded relaxation pass |
| Longitudinal wave | Langmuir commands below | 126 s | Frequency within 2%, damping within 20%, Corr balance within 1e-6 |
| Hot path | [Paired benchmark](performance.md) | about 5 s for six pairs | Complete matched runs, compare spread and verify physics |

Run unit, invariant and regression for a physics or hot-path change, plus the
affected physical scenario and a benchmark for hot code. A numerical change
without its relevant check is incomplete. Include independent references and
explain tolerances from truncation, solver error or measured sampling noise.

Smoke checks particle counts and finite output. ECSIM and Corr relative energy
balance must be within 1e-8. Corr continuity uses an infinity norm of 1e-10.
Symplectic limits are 1e-3 relative energy error, 1e-10 Gauss drift and 1e-12
magnetic divergence. See tests/integration/validate_physics.py.

### Langmuir wave

Run from the root with NumPy and SciPy installed. Use fresh output for each run.

```bash
mkdir -p .work
wave=$(mktemp -d .work/langmuir.XXXXXX)
(cd "$wave" && \
 python3 ../../tests/integration/langmuir_ecsim_corr/gen_config.py && \
 OMP_NUM_THREADS=6 ../../_build_cpu/beren3d > run.log && \
 python3 ../../tests/integration/langmuir_ecsim_corr/check_langmuir.py .)
```

For magnetized dispersion choose [FMS](../tests/integration/wave_cases/README.md).
For instabilities see [Weibel](../tests/integration/Weibel_symplectic/README.md).
For mirror losses see [loss cone](../tests/integration/mirror_cases/README.md).
The full run_integration.py wrapper uses --rerun. Use a disposable worktree.

### Calibrated regression

From the repository root compare separate builds at equal thread counts. Generate
the reference from the accepted base only. Review the manifest and retain the input.
Do not recalibrate a failing candidate to pass.

```bash
mkdir -p .work
ref=$(mktemp -d .work/reference.XXXXXX)
python3 tests/integration/validate_physics.py --binary ../beren-base/_build_cpu/beren3d --threads 2 --save-reference "$ref/base"
python3 tests/integration/validate_physics.py --binary _build_cpu/beren3d --threads 2 --reference "$ref/base"
```

A six-thread run with GCC 13.3 at d26fba68 gave frequency error 0.573%,
damping-rate error 7.35% and maximum relative energy balance 9.41e-15.
The thresholds above come from the wave checker and predate this measurement.

## Existing targets

The fast suite includes geometry and Yee indexing, boundary conditions,
wall-hit scenarios, diagnostic files and averaging, particle motion in constant
fields, charge continuity, Lmat2 assembly, sparse operators, field solving and
collision invariants. A 5×5×5 periodic plasma experiment checks energy, each
species' charge and the stored density at every step for ECSIM and ECSIM-Corr.

CTest runs current build targets in isolated working directories with two
OpenMP threads and time limits. After building, run
`ctest --test-dir <build-dir> -L unit --output-on-failure` without an install step.

`run_collisions` groups Coulomb conservation, neutral reaction statistics and
the bounded Coulomb temperature-relaxation test. The latter compares measured
temperature curves with theory and checks energy drift and complete output.
Each bounded calculation runs in a fresh directory, so old CSV files cannot
mask missing output. The checker writes `collision_report.json` and returns
failure when a criterion is violated.
The full `run_coulomb` experiment applies the same numerical checks to its CSV data.

`run_validation` includes bounded Coulomb relaxation and the separate
`particles_array` stress regression. The particle fixtures contain millions of
particles and can require substantial time and memory. `run_sparse` is an
explicit large benchmark, outside the automatic correctness suite.

Independent regression tests check Boris invariants, Yee interpolation,
charge continuity (including stencil crossings and reflections), current/mass
matrix consistency, field work, sparse algebra, Maxwell operators, damping
energy, solver breakdown/convergence, neutral transport, and collision
energy/momentum. Plot-producing collision experiments do not replace these
assertions.

To measure executable-line coverage with GCC, without modifying a normal build:

```bash
cmake -S srcBeren -B /tmp/beren-coverage -DBUILD_TESTS=ON -DENABLE_COVERAGE=ON -DUSE_TIMERS=OFF
cmake --build /tmp/beren-coverage --target run_tests -j 3
python3 tests/coverage_summary.py --build-dir /tmp/beren-coverage
```

The resulting JSON excludes third-party libraries and test sources. Coverage
percentages describe this build's executed lines; they do not establish
physical correctness of every model or cover every branch.

Run a specific test:
```bash
./run.sh --tests --test domain             # geometry and Yee indexing
./run.sh --tests --test wall_scenarios     # wall-hit fate and charge/energy bookkeeping
./run.sh --tests --test field_solve        # field assembly/solve checks
./run.sh --tests --test particle_motion    # analytic constant-field trajectories
./run.sh --tests --test collisions         # Coulomb + neutral quantitative checks
./run.sh --tests --test neutral_collision_invariants  # neutral reactions only
./run.sh --tests --test coulomb_relaxation # bounded temperature relaxation
./run.sh --tests --test coulomb            # full relaxation, numerical checks and plots
```

When `--tests` is passed, the build runs the requested tests — simulation config/workdir generation is skipped.
`--test all` (the default) means the fast unit suite only; the heavier
`run_validation` tests (`particles_array`, `coulomb_relaxation`) are separate.

Selected tests include the following cases.

- `domain` — unit tests for `Vector3`, `Grid`, `Geometry`, `Domain` (Yee grid, node positions, cylinder geometry, reflections, boundary conditions)
- `field_configuration` — analytic cylinder/coil fields, composition, damping profiles and removed field energy.
- `domain_config` — domain JSON and box/cylinder geometry, linked with configuration alone, without the simulation runtime.
- `wall_scenarios` — particle fate (absorption/reflection) at a wall and matching macroparticle charge/energy bookkeeping.
- `field_solve` — assembly and solution of the field system against independent residuals/known solutions.
- `neutral_collision_invariants` — reaction frequency, binomial reaction counts,
  charge exchange and electron-impact ionization energy.
- `coulomb` — Takizuka-Abe relaxation experiments: single-species temperature
  isotropization (vs NRL/Trubnikov rate) and two-species temperature equilibration
  (vs Glinskiy Eq.17). `check_relaxation.py` checks energy drift, temperature
  curves and calculation completion, writes `collision_report.json` and fails
  on an invalid result. Plotting scripts then generate supplementary figures.
  Fast conservation/scattering checks run in `coulomb_invariants`.

### Coulomb test output

The `coulomb` test writes all of its artifacts (CSV data, `*_params.json`, and the
comparison PNGs) to a dedicated, gitignored folder `test_results/coulomb/` — the
source tree is never polluted. The analysis/plot scripts live in
`srcBeren/tests/coulomb/` and are run with `test_results/coulomb/` as their working
directory by `build.py`, so the figures land alongside the data.

To regenerate the plots manually after a run, from the results folder:
```bash
cd test_results/coulomb
python3 ../../srcBeren/tests/coulomb/compare_theory.py   # theory vs simulation
python3 ../../srcBeren/tests/coulomb/plot_coulomb.py     # raw diagnostics
```
