# Beren3D · single-node electromagnetic PIC

## Start here

- Reviewers read .work/handoff.md immediately after this file, before any commands.
  Check the recorded SHA locally. Skip tracker queries and network access during file-only review.
- Authors read .work/current.md if it matches this branch. Use GitHub and Git for live status.
  Run `git status -sb`, `git log -5 --oneline`, `git branch -vv`, `gh pr list` and `gh issue list`.
- Read the relevant row below. Use `python3 scripts/work.py start` only for a new task.
- Work on a topic branch in your own worktree. Never push directly to master or main.
- Preserve unrelated work, simulation outputs and local notes. Do not use --rerun on existing data.

## First run from the repository root

Use Linux, GCC with C++20, CMake 3.18+, OpenMP and Python 3 (3.10+ recommended).
Eigen and JSON headers are vendored. Use a fresh build directory per worktree.
Run these commands in Bash. The subshell keeps the example inputs and outputs isolated.

```bash
cmake -S srcBeren -B _build_cpu -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON
cmake --build _build_cpu --parallel 4
(cd _build_cpu && ctest -L unit --output-on-failure)
python3 tests/check_architecture.py --source-dir srcBeren
python3 tests/integration/validate_physics.py --binary _build_cpu/beren3d --profile smoke --threads 2
(mkdir -p .work && cd "$(mktemp -d .work/example.XXXXXX)" && \
 python3 ../../configs/perf/generic_config.py -type dense -scheme ecsim_corr -cells 8 8 8 -ppc 8 -steps 4 -threads 2 && \
 OMP_NUM_THREADS=2 ../../_build_cpu/beren3d)
```

Check that CMake found Python and that CTest ran physics_scenarios and architecture_dependencies.
An empty selection is a failure. For longer checks use the same build and the labels below.

```bash
(cd _build_cpu && ctest -L invariant --output-on-failure && ctest -L regression --output-on-failure)
python3 scripts/benchmark.py _build_cpu/beren3d
python3 scripts/format.py --check
```

## Where to look

All C++ paths below are under srcBeren. Start at app/main.cpp and simulation/simulation.cpp.
- core, grid and utils define indices, Yee geometry and storage. config and io own input and recovery.
- particles owns per-cell particle vectors. coupling gathers fields and deposits charge and current.
- fields owns Maxwell operators and solvers. simulation/{ecsim,ecsim_corr,symplectic} advance time.
- collisions, diagnostics and runtime own reactions, output and profiling. Leave 3rd_party alone.
- srcBeren/tests contains C++ checks. Root tests contains Python checks and integration cases.

| Task | Read |
| --- | --- |
| Build, run, choose tests | .agents/skills/build-test/SKILL.md · docs/testing.md |
| Check a formula or normalization | .agents/skills/verify-physics/SKILL.md · docs/physics/README.md |
| Optimize or compare revisions | .agents/skills/benchmark/SKILL.md · docs/performance.md |
| Review independently | .agents/skills/review/SKILL.md · docs/workflow.md |
| Place code or choose names | docs/architecture.md · docs/conventions.md · GLOSSARY.md |
| Configure, run or interpret output | docs/configuration.md · docs/running.md · docs/diagnostics.md |
| Hand off or prepare a PR | docs/workflow.md · .github/pull_request_template.md |
| Record a decision or result | docs/decisions/README.md · docs/findings/README.md |

## Constraints

- Ask the owner before changing a numerical scheme, output format, build, dependencies or global state,
  or touching a hot path without before/after measurements. No MPI work is planned.
- Tie numerical changes to the paper, equation, code and tests. Explain deviations and limits.
  State units where quantities enter. Keep formulas recognizable to a physicist.
- Spell out C++ variable, parameter and return types, including loops and structured bindings.
  Use auto for local lambdas (never substitute std::function), iterators and long std::chrono types only.
- Share grid, index and vector operations across schemes. Keep independent numerical references in tests.
- Declare one variable per statement. Avoid shadowing names. Pass small values directly and
  required nontrivial objects by reference. Use const references for read-only access and
  pointers when absence or reseating matters. Introduce a struct only when its members form
  a meaningful unit or share an invariant.
- Prefer concrete code. Avoid speculative interfaces and mutable globals. Keep allocations, string keys,
  maps and virtual dispatch out of hot loops. Explain any less readable optimization in the code.
- For particle, current, field or solver changes, compare a simple independent implementation,
  verify invariants and run matched before/after benchmarks. Run the relevant physical case.
- Use the local PIC library, its skill or CLI only on the user's explicit request.
- Format edited C++ files with python3 scripts/format.py PATH. Do not reformat unrelated code.

## Finish

- Authors run `python3 scripts/work.py handoff` at the tested commit, then fill .work/handoff.md
  with exact commands, results and limitations.
  Update .work/current.md before leaving. Overwrite local notes, never commit them or review replies.
- Use a different tool and model for review. Exchange files only. Reviewer tests the recorded SHA
  independently and writes .work/reviews/<encoded-branch>.md without editing the author's code.
- Answer every finding. After two rounds let the owner decide unresolved points.
- Promote lasting decisions and findings to docs. Keep progress and TODO lists out of Git.
- Inspect git diff --check and git status -sb. Prepare one focused PR with the template.
