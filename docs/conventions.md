# C++ and scientific conventions

[AGENTS.md](../AGENTS.md) holds the shared rules and approval boundaries.
Use English for documentation and follow the surrounding convention in code comments.

## From equation to code

- Give the cited paper version, equation and function in docs/physics. Distinguish E at n,
  the predicted midpoint E and corrected E at n+1. Define units at input and time levels
  at the update. Keep a derivation next to a non-obvious sign or scale factor.
- Use explicit types for variables, parameters and returns. Avoid deduced structured
  bindings in new code. Name the pair type and use its fields. For a local lambda use
  `auto` with typed arguments and an explicit return type. Other exceptions are iterators
  and long std::chrono types. Never replace a local lambda with std::function.
- Use Grid and Domain for coordinate changes, Axis for components, Stencil3D for weights
  and the existing vector operators for algebra. Keep physical and storage indices distinct.
- Start with a simple correct algorithm. Retain the independent implementation under
  srcBeren/tests or tests. Test analytic limits and compare operators on the same inputs.
  An optimized function called by both paths cannot validate itself.

## Inside a step

Reuse [cell vectors and interleaved field storage](architecture.md#data-in-memory).
Select species, parse keys and resolve configuration before particle loops. Pass typed
values, views and reusable scratch to kernels. Look for allocations in field arithmetic,
container growth, temporary vectors and implicit copies. Hoist invariant work only
after checking lifetime, aliasing and thread ownership. Explain a non-obvious tiling
or reduction order in terms of its measured benefit and physical constraints.

Default to concrete functions and types. Introduce a new interface only for real
interchangeable implementations. Keep dispatch outside inner loops. Existing string
lookups in species management, global profiler state, legacy auto declarations and
the reference helper in coupling/esirkepov.h are existing debt. Do not propagate
these patterns or refactor them incidentally in a physics change.

## Buffers and file I/O

For reusable heap buffers of trivial types, prefer the aligned SmartPtr from utils/memory.h
when each element is written before use. Allocate outside hot loops. Keep small fixed arrays
on the stack. SmartPtr depends on the profiler, so keep it out of core and grid.

In new or modified I/O code, use std::filesystem::path for paths and report bytes transferred
with timer::MeasureUnit::byte. Process particle records in batches. Validate existing headers
and expected payload sizes before updating live state. Format changes require owner approval.
Leave legacy string paths, pointer parameters and single-record reads alone in unrelated work.

## Checks

From the repository root run `python3 scripts/format.py PATH` then
`python3 scripts/format.py --check --base "$(git merge-base master HEAD)"`.
Install clang-format 21.1.8 for C++ edits. The script looks for `clang-format-21`
first, then `clang-format`, and checks the exact version before formatting.
`./clang-format.sh` forwards all arguments to the same script.
With no paths the script selects tracked
differences from the base plus untracked project C++ files. It excludes vendor code.
It formats whole files, so inspect the diff for unrelated edits beforehand.

Claude Code, Codex and Antigravity pass edit events to the same script. [opencode.json](../opencode.json)
disables OpenCode's built-in C++ formatter and passes the edited path to
the project script so the same version check applies. Hooks require project trust and may miss shell edits.
Use the command above before review. No global installation of hooks is required.

Run `python3 tests/check_architecture.py --source-dir srcBeren`. Keep -Wall and
-Wextra enabled. Investigate new warnings in the affected build. The checker
covers includes and selected CMake patterns. Numerical correctness, a useful name,
and the cost of a new abstraction still require independent review.
