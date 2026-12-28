---
name: build-test
description: Build the single-node CPU code and choose checks for a Beren3D change.
---
1. From the root follow the first-run commands in AGENTS.md. Confirm Python detection.
2. Inspect `(cd _build_cpu && ctest -N)`. Run unit and select extra checks using docs/testing.md.
3. For a failure run `(cd _build_cpu && ctest -V -R '^simulation_restart$')` with the failing name.
   Inspect its test_results directory. Keep the failing input before running it again.
4. Record SHA, build flags, counts, elapsed times and missing checks in .work/handoff.md.
