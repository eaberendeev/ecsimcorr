# Running a calculation

Use the [isolated example](../README.md#first-run) first. The executable reads
system_config.json and particles_config.json in its working directory. Keep both inputs,
phys.par, the executable revision, compiler flags, thread settings and outputs together.
Use a fresh directory for each run. The log is overwritten at initialization.

## Existing work directory wrapper

From the repository root inspect `python3 build.py --help` and the selected generator.
The wrapper requires numactl and a host that permits memory interleaving.

```bash
./run.sh --jobs 4 --config "configs/perf/generic_config.py -type dense -scheme ecsim_corr -cells 8 8 8 -ppc 8 -steps 4 -threads 2"
```

build.py configures, builds and installs in _build_release, _build_debug or _build_debug_O2.
It generates inputs in the checkout, creates the generator's result directory, copies
the executable, inputs, scripts and bplot, and writes workdir.tmp. Debug also prepares a
run directory. Use `--copy_sources 1` for srcBeren and legacy PlotScripts. Avoid concurrent
wrapper runs in one checkout because they share inputs and workdir.tmp.
`--rebuild` removes the selected build tree. **--rerun deletes the previous result directory.**
Preserve unique results before using either option.

run.sh reads the run directory and NumProcs (fallback 4) and launches the binary with
OpenMP core binding. The SGE directives are site-specific. Inspect queue, time and slot
requests before submission. Set NumProcs to match allocated cores. The wrapper does
not infer the thread count from scheduler slots. For direct execution set OMP_NUM_THREADS.

## Recovery

See [diagnostics](diagnostics.md) for checkpoints. Keep the matching inputs.
The simulation_restart regression covers deterministic continuation of ECSIM and Corr.
Its coverage excludes sources, collisions, secondary emission and temporal averaging.
