---
name: benchmark
description: Compare a hot-path change with its base on the same host and physical input.
---
1. Choose the workload that exercises the edited loop. Record two clean SHAs and machine details.
2. Build both Release executables in separate worktrees following docs/performance.md.
3. Run unit, invariant and affected physical cases. Compare to an independent reference.
4. Run `python3 scripts/benchmark.py ../beren-base/_build_cpu/beren3d _build_cpu/beren3d --repeats 6`.
   Inspect spread and step profiles. Repeat on an idle host if differences are within noise.
5. Put commands, input, timings, correctness and limitations in the handoff and PR.
   Record a reusable negative result under docs/findings.
