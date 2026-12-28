# Configuration

For short performance runs (dense, sparse, mixed, cylindrical,
collisions and ionization; desktop to 128-core node), see
[performance workloads](../configs/perf/README.md).

Use a copy of `gen_config.py` for a new case and pass its path with --config. The default grid is large. Start with the README example. These generator variables and JSON keys control the run.

| Parameter | Description |
|---|---|
| `NumCellsX/Y/Z`, `Dx`, `Dy`, `Dz` | Grid dimensions and cell size |
| `Dt`, `MaxTime`, `Tau` | Time step, duration, injection timescale |
| `Scheme_name` | `"ecsim"`, `"ecsim_corr"` or `"symplectic"` |
| `CorrectorPasses` | `ecsim_corr` only: extra velocity pushes per step (default `0`). In the FMS benchmark use `1` when `Omega_e * Dt > 0.3`; see [the wave tests](../tests/integration/wave_cases/README.md) |
| `QuadraticPointPredictor` | `ecsim_corr` only: refine the predicted field with the current of a trial push on the quadratic force stencil (default `false`). One extra solve with the predictor matrix and no extra particle state. The point current approximates the trajectory current of a pass: in the wave and Weibel tests it matched one pass at `Omega_e * Dt` 0.4, which is not shown in general (moves near a cell, walls) |
| `BoundaryConditions` → `Boundary_conditions` | Open, periodic, reflecting, secondary emission |
| `ExternalFieldB` | Uniform B-field + coil configuration |
| `Cyl` → `CylinderDomain` | Optional cylindrical boundary in XY |
| `diag_outputs` | Array of diagnostic output descriptors |
| `DirName` | Work directory prefix |

After running `build.py`, the script generates three configuration files:
- `system_config.json` – main simulation parameters
- `particles_config.json` – particle species definitions
- `phys.par` – physical constants (`w_p`, `1/w_p`)

**Note:** These JSON files are generated artifacts — edit `gen_config.py`, not the JSON files directly.

### Secondary electron emission (`second_emission`)

Secondary emission is configured per face and is **not** a consuming condition:
it fires for particles *removed* on that face by another condition (`open`,
`bphi`, `electron_reflection`), so a consuming condition must be configured on
the same face (validated at load). The `product` species must exist in
`particles_config.json` (validated after particle initialization).

```json
"Boundary_conditions": [
  {"open": {"face": "ZMAX"}},
  {"second_emission": {"face": "ZMAX", "product": "Electrons", "sources": [
      {"species": "Ions",      "yield": 0.3, "energy": {"type": "fixed",       "kev": 2.0}},
      {"species": "Electrons", "yield": 0.1, "energy": {"type": "temperature", "temperature_kev": [1.0, 1.0, 1.0], "mean": [0.0, 0.0, 0.0]}},
      {"species": "Ions2",     "yield": 0.5, "energy": {"type": "fraction",    "fraction": 0.5}}
  ]}}
]
```

- `yield` — mean number of secondaries per **physical** incident particle
  (fractional yields are sampled stochastically; differing macro-particle
  weights of source and product species are handled). Three forms are
  supported:
  - a number (e.g. `0.3`): constant yield per incident particle
    (validated to be `>= 0`);
  - `{"type": "threshold", "yield": 2.0, "threshold_kev": 0.05}`:
    constant yield, applied only when the incident particle's kinetic
    energy is at least `threshold_kev` (keV);
  - `{"type": "vaughan", "delta_max": 2.0, "energy_max_kev": 0.3,
    "threshold_kev": 0.05}`: Vaughan secondary-electron-yield curve
    δ(E) = δ_max·(w·exp(1−w))^k with k = 0.62 for w ≤ 1 and k = 0.25 for
    w > 1, where w = E/E_max (E_max = `energy_max_kev`); emission is zero
    below `threshold_kev` (optional, defaults to 0).
  Guard rails (checked at config load): a constant yield `>= 1` where the
  source species equals the product species is **rejected** — it would be
  self-amplifying and run away; a Vaughan rule with `delta_max > 1` on the
  product species itself only **warns**, since net amplification depends on
  the incident energy spectrum near `energy_max_kev`.
- Energy types: `fixed` — monoenergetic (`kev`); `temperature` — per-component
  temperature `temperature_kev` in keV, converted as σ_v = sqrt(kT/(mc²)),
  with optional drift `mean` in code velocity units (same convention as the
  `gaussian` injection distribution); `fraction` — fraction (0..1) of the
  incident particle's kinetic energy transferred to each secondary.
- Secondaries are emitted with a Lambertian (cosine-law) angular distribution
  into the domain. Emitted energy is accumulated in `totalEmitEnergy` and
  included in the `energyConserve` balance.
- Boundary particle handling is two-phase and lock-free: conditions classify
  particles in parallel (per-thread buffers), secondary emission runs
  sequentially in canonical cell order — results are deterministic and
  independent of the OpenMP thread count.

## Prescribed fields and absorbing layers

`config/field_config.*` groups prescribed fields and absorbing-layer settings. It reads
`ExternalFieldE/B`; `fields/external_fieldsE/B.*` apply the parsed contributions.
Coils carry numerical `z`, `R`, `I` parameters rather than JSON into the field quadrature.
Array composition order, uniform-field defaults and existing Yee placement are preserved.
An incomplete coil is rejected before applying its field.

The same configuration module reads `DampingType`, `DampingCoeff` and `DampCellsX/Y/Z_glob`
once in `SimulationEcsimBase::init_fields()`. The resulting parameters belong to that simulation,
remain fixed while stepping and are reconstructed from configuration on restart.
`fields/Damping.*` applies the existing quadratic profiles and returns the energy removed
from the dynamic E/B endpoints before they become the next step's initial fields.
Unknown damping types are rejected during initialization. The circular layer retains its
existing X-spacing convention and uses the larger of the two X widths.

## Collision processes

`collisions/` owns Coulomb and neutral processes and the ordered `CollisionManager`.
`config/collision_config.*` parses their JSON once during `Simulation::init()`;
`collision_step()` then applies one ordered list after the scheme step and before diagnostics.
The numerical processes receive species and `dt`, without a domain argument, JSON or field operators.
Neutral cross sections and reactions live in `collisions/neutral/`.

Accepted `Collisions` entries run in array order. A missing or empty list disables collisions.
Non-array lists, unknown types and entries without required names retain their warning/skip behavior;
JSON field type errors throw. Settings are fixed after initialization.

The legacy `Collider` selector and its numerical implementations have been removed. Any `Collider`
key, including `"Collider": "None"`, is rejected with a migration message. Remove it from old inputs.
Replace `"Collider": "Coulomb"` with one explicit channel to retain the old selection of species:

```json
{"Collisions": [{"type": "coulomb", "species1": "Electrons", "species2": "Ions", "coulomb_log": 15}]}
```

Same-species channels must be requested separately. Migration does not reproduce legacy trajectories:
the retained Coulomb implementation uses `N*mpw` density, rejects unequal interspecies macro weights,
uses channel/cell/apply RNG streams, and handles both signs of axial relative velocity correctly.

`CoulombCollisionOperator` performs a Takizuka–Abe rotation of relative velocity. In code units,
with reduced mass `mu = m1*m2/(m1+m2)`, its small-angle variance is

```text
variance = f * (wp(n0)^3 / (c^3*n0)) * (lnL*q1^2*q2^2*n*dt / (8*pi*mu^2*|v1-v2|^3))
```

Here `n = N*mpw` for one species and `min(N1*mpw1, N2*mpw2)` for two species;
`mpw = density/particles_per_cell`, without an additional cell-volume factor.
Even populations form random pairs; an odd population first uses three pairs of three particles
with `f = 1/2`, then ordinary pairs with `f = 1`. Different species use the existing shuffled
large/small-population mapping. Each rotation conserves pair momentum and kinetic energy;
interspecies collisions reject unequal macro weights before changing velocities.
The zero-relative-speed guard and the large-variance sampling branch remain in `coulomb.cpp`.

Neutral channels select partners in the same cell, apply ionization or charge exchange,
insert the configured products and remove ionized neutrals. They do not move particles or redistribute
cells. ECSIM transports neutrals in its ordinary drift; ECSIM-Corr calls `advance_neutral_particles(dt)`.
Each scheme transports each neutral once per step, with its normal boundaries and cell update, before
collisions. Adding channels therefore adds no drift. This fixes the previous extra neutral displacement
after each channel; runs with neutral collisions intentionally change their particle trajectories.
Channel order still matters when earlier reactions change the particles available to later channels.
The neutral density passed to the reaction kernel remains `N_neutral/particles_per_cell`.
Cross sections convert normalized speed to physical collision rates using `n0` and `c/wp`.
The reaction kernel supports electron and proton projectiles in hydrogen only. Mass is in units of
`m_e`; the legacy `mass < 2` switch selects electron cross sections within that model. It cannot
identify positrons or other species from mass alone; those projectiles are outside its scope.

Collision state lives for the simulation, without a per-step reset. Coulomb channels retain
an ordered-species seed and an `apply_index` incremented by each positive-time `collide_*` call;
cell streams depend on channel, apply index and cell, independently of OpenMP thread count.
Neutral channels retain their base Lehmer engine (seed 77), with per-cell jump stride `2^16`,
and advance the engine after application. Reaction acceptance and channel selection share the collider
object's `mt19937_64`, seeded from the clock; no engine is constructed per reaction. Scattering still
uses a shared `random_device`-seeded engine; neutral thread-count reproducibility is not guaranteed.
A reproducible restart would need these engine states and Coulomb apply indices, in addition
to the input settings and particle state. Current recovery does not save them; this refactoring
does not change that contract or repair the neutral RNG behavior.
