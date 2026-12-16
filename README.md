# Beren3D

Beren3D is a three-dimensional electromagnetic particle-in-cell code for plasma simulations on one OpenMP node.
Macro-particles represent kinetic species. Their charge and current couple particle motion to Maxwell's equations on a staggered Yee grid.
ECSIM uses a semi-implicit field solve with a particle response matrix.
ECSIM-Corr deposits trajectory current and corrects particle energy after the field solve.
The explicit symplectic scheme uses Hamiltonian splitting in periodic, collisionless boxes.
The choice of method determines the time levels, boundary support and conservation checks.
See [methods and limits](docs/physics/README.md) before choosing a scheme.

## First run

Use Linux with GCC supporting C++20, OpenMP, CMake 3.18+ and Python 3 (3.10+ recommended).
Eigen and JSON headers are included. Run from a fresh directory.

```bash
git clone https://github.com/eaberendeev/ecsimcorr.git
cd ecsimcorr
cmake -S srcBeren -B _build_cpu -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON
cmake --build _build_cpu --parallel 4
(cd _build_cpu && ctest -L unit --output-on-failure)
```

Check that CMake detected Python and that CTest ran the physics and architecture checks.
Run a four-step ECSIM-Corr example in a new directory. No scheduler or installation is required.

```bash
mkdir -p .work
example=$(mktemp -d .work/example.XXXXXX)
(cd "$example" && \
 python3 ../../configs/perf/generic_config.py -type dense -scheme ecsim_corr -cells 8 8 8 -ppc 8 -steps 4 -threads 2 && \
 OMP_NUM_THREADS=2 ../../_build_cpu/beren3d)
tail "$example/beren3d.log"
```

Look for the step 4 wall time. This checks execution. For a numerical check run
`python3 tests/integration/validate_physics.py --binary _build_cpu/beren3d --profile smoke --threads 2`.

## Where to go next

- [Choose inputs](docs/configuration.md), [run a calculation](docs/running.md) and [interpret output](docs/diagnostics.md).
- [Follow a time step](docs/architecture.md), [check units](docs/physics/normalization.md) or [look up a term](GLOSSARY.md).
- [Test a change](docs/testing.md), [measure performance](docs/performance.md) or [review a PR](docs/workflow.md).
- [Shared contributor instructions](AGENTS.md), [C++ conventions](docs/conventions.md), [decisions](docs/decisions/) and [findings](docs/findings/).
