# CPU performance

## Compare two revisions

Use an idle single node. Record CPU, affinity, compiler, flags, input, thread count
and both full SHAs. Use matching Release builds with timers off. Keep the same
solver settings, diagnostics and memory policy. From a clean candidate checkout
use the appropriate PR base in place of master if needed.

```bash
git worktree add --detach ../beren-base "$(git merge-base master HEAD)"
git -C ../beren-base rev-parse HEAD
git rev-parse HEAD
lscpu
g++ --version
cmake -S ../beren-base/srcBeren -B ../beren-base/_build_cpu -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON
cmake --build ../beren-base/_build_cpu --target beren3d --parallel 4
python3 scripts/benchmark.py ../beren-base/_build_cpu/beren3d _build_cpu/beren3d --repeats 6
```

Build the candidate as in [AGENTS.md](../AGENTS.md). The script generates one input,
runs the two binaries in separate temporary directories in alternating order and prints
input and executable hashes. It discards step one of each run, takes the median of
the remaining step times, then the median across repeats. A positive delta is slower.
Inspect the individual medians. Recheck a small difference on an idle host.

### Local baseline

Xeon E5-2630 v3, GCC 13.3, Release, -march=native, timers off, two OpenMP threads,
core binding, dense ECSIM-Corr, 8³ cells, 32 markers per cell per species, nine steps.
Six alternating pairs on this workstation took about five seconds. The base eccc15cd
measured **43.576 ms/step** (42.470–44.451). The workflow build at d26fba68 measured
**42.234 ms/step** (41.886–44.862). The ranges overlap and production kernels are
unchanged. This is a repeatability check, with no speedup claimed.

Use a representative [workload](../configs/perf/README.md) for a performance claim.
The small dense case cannot assess sparse response support, wall handling or collisions.
Choose an appropriate --type and grid or use the generator directly for collision inputs.
Verify the [physical checks](testing.md) independently before interpreting performance.

### What to profile first

The response pass combines predicted current and matrix contributions (e9a608e6).
Occupied response rows limit work in sparse plasma (3bc3e46f). Mixed precision
refinement reduces solve cost on suitable systems (e09e95f0).
Density and pressure slices visit nearby cells (5fdb132c and 4f919df4). Profile the
affected region and the whole step. Keep failed ideas in [findings](findings/).

## Profiling

`USE_TIMERS=ON` enables the detailed flat/tree profiler in `runtime/profiler.*`.
The former `diagnostics/Timer` and its `Performance/globalFunctions.time` output
have been removed; existing `RECORD_TIMER` measurements cover the step and kernels.
`USE_TIMERS=OFF` compiles those detailed measurements out.

With `VerboseStep=true`, each production step reports `Step wall time: <seconds> s`
through `LOG_STEP`, on the console and in `beren3d.log`, regardless of `USE_TIMERS`.
With `VerboseStep=false`, this message is suppressed with the other step details.
The monotonic wall time includes preparation, particle/field updates, collisions
and diagnostics, including their I/O. Initialization, step-zero diagnostics,
profile serialization and the timing log message itself are excluded. The log
uses actual resumed step numbers and is overwritten when logging is initialized.
Only two clock reads are needed per step; no detailed events are stored when
profiling is off.

Detailed profiling can be restricted without rebuilding:

```bash
TIMER_START_STEP=101 TIMER_END_STEP=120 TIMERED_SIM_STEPS=10 ./beren3d
```

The inclusive window enables collection before each step; outside it, instrumented
scopes skip clock reads and event/tree collection. The tree root is still restarted
by `clearTree()` at the first step of each profiled group. The flag is changed only in serial
orchestration and read by OpenMP workers. Initialization is collected and retained
with step-zero diagnostics when the window includes zero; otherwise the initial
events are cleared before step zero. Standalone kernels and benchmarks keep
profiling enabled by default.
`TIMERED_SIM_STEPS` controls batch writes, not step sampling: the example writes
`profile_it_110.json` and `profile_it_120.json`. The end of the window or of the run
flushes an incomplete batch. The timer tree of each batch goes to
`profile_tree_<step>.txt` next to its trace. Defaults are every 20 steps and an unrestricted window;
`TIMERED_SIM_STEPS=0` rewrites an accumulating `profile.json` each profiled step.
Step wall-time logging is independent of this window.

Long runs can sample the profile periodically inside the window:

```bash
TIMER_PERIOD_STEPS=200 TIMER_PERIOD_LENGTH=4 ./beren3d
```

profiles steps 1-4, 201-204, ... and writes one `profile_it_<step>.json` at the last
step of each group; the other steps run with collection disabled. The timer tree of
each group goes to `profile_tree_<step>.txt` at the same step. In this mode
`TIMERED_SIM_STEPS` is not used for batching. `TIMER_PERIOD_STEPS=0` (default) keeps
the contiguous window.
