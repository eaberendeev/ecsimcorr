# Diagnostics

All diagnostic output is configured via the `diag_outputs` list in `gen_config.py`. Each entry is a dict with:

```python
{
    "type":     str,      # one of the types below
    "interval": int,      # output every N timesteps (must be > 0)
    "average_steps": int, # optional 2D averaging window (0/absent = off)
    "species":  ...,      # "all" or ["Electrons", "Ions", ...]
    "fields":   [...],    # ["E", "B", "En", "Bn", "E_ex", "B_init"]
    "planes":   {...},    # {"x": [...], "y": [...], "z": [...]}
    "timesteps": [...],   # [0, 100, 1000] for fields_3d / full3d_all
    "points":   [...],    # [[x1,y1,z1],...] for probes
}
```

`interval` must be a positive integer; zero or negative values are rejected at
startup. For `fields_2d`, `density_2d`, `current_2d` and `pressure_2d`, the
two output modes are enabled independently and only by explicit options:

| Options on a 2D output entry | Files written |
|---|---|
| `"interval": 10` | Ordinary snapshots every 10 timesteps |
| `"average_steps": 10` | Averaged snapshots only |
| `"interval": 10, "average_steps": 20` | Both ordinary and averaged snapshots |
| Neither option, or only `"average_steps": 0` | No snapshots |

Omitting an output type from `diagnostics.outputs` disables that output.
An absent or empty `outputs` list enables no diagnostic outputs.
`average_steps` controls per-output averaging: `0` or absent disables it, while
`N > 0` accumulates the field on every `output()` call (i.e. every timestep,
independently of `interval`) and writes the arithmetic mean every `N` calls as
`..._avg<NNNN>`. A residual partial window is written at the end of the run, so
the last averaged file always reflects the remaining steps. The initial
diagnostic at timestep 0 is included as a sample. Pressure averaging includes
all six tensor components. Average indices count windows, not timesteps.

`planes` are physical coordinates; each selects the nearest grid node, so
`"z": [0]` is the lower wall plane. 2D files are named
`<Base>_Plane<A>_<III>_<NNNN>`: `III` is the storage index of that node, i.e.
the node index plus `GHOST_CELLS` (1), so `z = 0` gives `_PlaneZ_001_`;
`NNNN` is `step / interval`, or the window number after `avg`. Each file holds
two float32 sizes followed by three components of the plane including the
ghost layer. `bplot info` lists the planes with their coordinates.

`energy.txt` and `boundary.txt` start with the `Step` and `Time` columns. Values
have 12 significant digits (`std::setprecision(12)`), since the
energy-conservation values are often ~1e-13 and would lose all meaningful digits
at the default 6; particle and event counts below 10^12 stay exact. The console
prints time with the decimal places of `Dt`.

**Available output types:**

| type | Description |
|---|---|
| `energy_balance` | `energy.txt` — per-step energy balance |
| `charge_continuity` | ECSIM-Corr: `continuity.txt`, full-grid L2/Linf norms of the charge continuity residual |
| `boundary_stats` | `boundary.txt` — per-face particle statistics |
| `console_summary` | Per-step terminal output |
| `recovery` | Checkpoint / restart |
| `fields_2d` | 2D slices of E/B fields at configured planes |
| `density_2d` | 2D slices of particle density per species |
| `current_2d` | 2D slices of particle current per species |
| `pressure_2d` | 2D slices of pressure tensor (6 components) — **expensive** |
| `energy_spectrum` | Energy spectrum text file per species |
| `fields_3d` | Full 3D field dump at specific timesteps |
| `charge_density_2d` | 2D slice of total charge density (all species) |
| `total_current_2d` | 2D slice of total current (all species) |
| `full3d_all` | Full 3D dump of all fields + per-species density/current |
| `probes` | Point probes: all fields at given (x,y,z) coordinates → `probes.txt` |

Density is deposited only when requested by density slices, charged-species totals, species probes or
`full3d_all`; recovery stores particles and fields without density grids. Density averages request every
sample in their window, including step 0. Charged-species density is charge density; neutral density is
particle number density. Outputs sample the particle state at diagnostic time, including particles
created by emission or reactions after transport.

Charge continuity is optional: add `{"type": "charge_continuity", "interval": 10}` for ECSIM-Corr.
Without that entry no continuity densities or residual are computed. A selected completed step samples
both of its own endpoints, after injection and before secondary emission is flushed, and uses its
trajectory current: `(rho_after - rho_before)/dt + div J`. It does not use the previous diagnostic snapshot.
`continuity.txt` contains `Time L2 Linf`, including ghosts as in the former logged norm. Step 0 has no
completed transport interval and produces no row. ECSIM point current cannot supply this discrete
trajectory check, so that scheme rejects the entry. After restart, endpoints are measured afresh.

**Default config** (matches original hardcoded behavior):

```python
_default_planes = {
    "x": sliceFieldsPlaneX,
    "y": sliceFieldsPlaneY,
    "z": sliceFieldsPlaneZ,
}
diag_outputs = [
    {"type": "energy_balance",    "interval": 1},
    {"type": "boundary_stats",    "interval": 1},
    {"type": "console_summary"},
    {"type": "recovery",          "interval": RecoveryInterval},
    {"type": "fields_2d",         "fields": ["E", "B"],
     "planes": _default_planes,   "interval": TimeStepDelayDiag2D},
    {"type": "density_2d",        "species": "all",
     "planes": _default_planes,   "interval": TimeStepDelayDiag2D},
    {"type": "current_2d",        "species": "all",
     "planes": _default_planes,   "interval": TimeStepDelayDiag2D},
    {"type": "pressure_2d",       "species": "all",
     "planes": _default_planes,   "interval": TimeStepDelayDiag2D},
    {"type": "energy_spectrum",   "species": "all",
     "interval": TimeStepDelayDiag2D},
]
```

**Optimization:** energy spectra scan the particle population. Pressure slices visit nearby cells. Set higher `interval` or remove the entry to skip them entirely. See `gen_config_examples.py` for complete examples with all options.

**Adding a new output type in C++:**

1. Implement `IDiagnosticOutput` from `srcBeren/diagnostics/IDiagnosticOutput.h` with
   `output(int timestep, const Diagnostics&, const DiagnosticMeasurements&)` and an idempotent `finalize()`
   when flushing is needed. Override `request_measurements()` for derived quantities.
2. Add the implementation to the matching group in `srcBeren/diagnostics/outputs/`;
   prepare its directories in the output constructor with `ensure_directory()` and report file-open failures.
3. Register it in `OutputFactory::create_from_list()` in `OutputFactory.cpp`, parse and validate JSON there,
   then pass ordinary settings to the output. `AveragedField2D.*` stores only the selected averaging planes.

Outputs read prepared diagnostics, fields and particles without changing them.
`Simulation` prepares scheme-specific currents and calls the read-only energy measurements in
`EnergyMeasurements.*`. After collisions, `write_diagnostics()` collects the active outputs' requests
through `request_measurements()`, calculates one `DiagnosticMeasurements` frame, then calls the writers.
Densities, pressure moments, spectra, charged-species totals and probe interpolation belong to this measurement phase;
writers only serialize samples and accumulate output windows. Duplicate requests share results.
A frame lives for one diagnostic call and is never saved in recovery. Pressure uses one reusable scalar
3D scratch buffer and retains only the union of requested planes; totals also retain only planes.
ECSIM prepares a point current, while ECSIM-Corr preserves the trajectory current deposited by its step.
The legacy `pressure_2d` files contain the raw second moment `sum(m*mpw*S*v_a*v_b)`,
including bulk flow; mean velocity is not subtracted.

Output implementations are grouped as `TableOutputs` (tables/console), `SliceOutputs` (2D fields and moments),
`StateOutputs` (3D snapshots/recovery), `ProbeOutput` and `EnergySpectrumOutput`.
`SliceFiles.*` owns the 2D binary format; generic 3D field serialization remains in `io/field_io.*`.
Configuration rejects unknown species/field names, malformed probe points and invalid numeric settings
when creating the corresponding output. `fields_3d` supports E, B, En, Bn and E_ex;
`fields_2d` also supports B_init. Probes require a valid linear interpolation stencil, including ghosts;
points on physical walls remain supported. Representable out-of-range slice planes retain the skip behavior.

## Plotting

`bplot` draws what a run has written. Run it from the work directory, or give the
directory as the first argument (`python3 bplot ../Res_Test maps Ez`). Pictures go
to `RUN/Plots/` unless `--out` is given.

```bash
python3 bplot info                                # planes, steps, columns, probes, spectra
python3 bplot maps Ez Bz n                        # one PNG per output step, all species densities
python3 bplot maps Er Ephi n@Ions --profile r     # each map with its azimuthal mean underneath
python3 bplot maps Ez=0.03 Bz=0.17:0.23 --avg     # fixed colour limits, time-averaged slices
python3 bplot maps n --plane x --time 100:400 --every 5 --movie
python3 bplot profiles n Ephi --profile r         # profiles of all steps + space-time diagram
python3 bplot series 'energyField*' '*Particles' --split --smooth 20
python3 bplot series Bz@p0 --rel                  # probe columns are NAME@pK
python3 bplot spectra Electrons --every 4 --rebin 10
```

- Quantities: `E B En Bn Eext Binit J` with a component `x y z r phi` (no component =
  magnitude), `rho`, species `n` and `Prr Ppp Pzz Prp Prz Pzp`. `@Species` picks one
  species (default: all), `Jz@total` is the total current. Vector components are
  interpolated from the Yee positions to the nodes; `r`/`phi` use the cylinder axis.
- `--time A:B` selects by time, one value picks the nearest step, `last` the last one;
  `--every K` keeps every K-th selected step.
- Colour limits are shared by all frames (`--scale frame` for per-frame); limits
  symmetric about zero use the diverging map, others the sequential one.
- Frames are drawn in parallel (`-j`); `--movie` joins them with ffmpeg.
