# Architecture

Paths are relative to srcBeren. Follow one step from app/main.cpp to simulation/simulation.cpp.
The simulation owns the domain and species. Configuration constructs the initial state.
The selected scheme advances it. Diagnostics consume fields, particles and step accounts
before the next step resets them. See [units and staggering](physics/normalization.md).

## Data in memory

- particles/particle_array.h stores an Array3D of per-cell vectors of Particle records.
  Grouping by cell lets particles share a stencil neighborhood. Rebinning can invalidate
  references to particles. Keep references within a pass and update bins before assembly.
- utils/containers.h stores scalar arrays with z fastest. Field3d interleaves components
  at each node, with offset `d + nd*(k + Nz*(j + Ny*i))`. Adjacent components share
  an index in storage and have different physical locations on the Yee grid.
- simulation/ecsim/field_system.cpp owns the sparse field system. EcsimFieldSystem::build_response
  accumulates species contributions. response/response_kernels.cpp implements update_Lmat2.
  Follow response/response.cpp for the coupling footprint. The independent assembly check
  lives in tests/lmat2_assembly. The response is rebuilt from the particles after restart.

## ECSIM family: shared predictor and separate temporal steps

`Simulation` owns the domain, particles, sources and collision processes and runs
`prepare_step -> make_step -> collisions -> diagnostics`. `SimulationEcsimBase` is
an abstract shared implementation of field initialization, damping, electric prediction
and output. It owns the E/B levels and field operators; output references remain bound
to those same field objects for the lifetime of the calculation.

`SimulationEcsim` and `SimulationEcsimCorr` are sibling temporal schemes:

- ECSIM drifts `x^(n-1/2) -> x^(n+1/2)`, solves the electric predictor, pushes velocities,
  and advances the endpoint fields. Its endpoint diagnostics deposit a point current.
- Corr deposits the first half-path `x^n -> x^(n+1/2)`, solves the same predictor,
  then pushes velocities and deposits the second half-path. It solves the corrected E,
  rescales velocities, applies the saved wall decisions, redistributes particles and
  advances B. Its diagnostics retain the path current. `fieldJe` and continuity data
  belong only to Corr; wall snapshots remain local to the half-step that consumes them.

Thus the correction reuses the ECSIM predictor, rather than invoking a complete ordinary
ECSIM step. Trace boundary handling at the half-step that consumes the wall decision.

With quadratic charge, Corr's Boris push gathers each electric component with
half-shifted linear weights along the Yee edge and quadratic weights across it.
These are the short-path weights of the Esirkepov current, so grid work and
particle work agree in the small-step limit. Both schemes use the linear predictor.
At finite steps Corr balances the remaining difference in work with its velocity
energy correction.

`simulation_restart` compares four continuous steps
with two steps followed by checkpoint/restart for both schemes, including E/B and every
particle at the restored endpoint and each continued step. It excludes collisions, sources,
emission and averaging, whose complete runtime state is not currently checkpointed.

### Runtime and file I/O

`app/main.cpp` reads the two JSON files and runs the simulation lifecycle.
`config/` decodes physical settings; `io/` owns text input, 3D field files and
checkpoint serialization. The checkpoint format and restart paths are unchanged.
`runtime/` holds logging, environment options, RNG primitives and profiling.
Includes use explicit `io/` and `runtime/` paths; forwarding headers are absent.

## Dependency checks

The build uses target-scoped include paths, OpenMP and third-party requirements.
Common compiler flags, profiling definitions and coverage settings are set once
in the top-level CMake file before adding any project subdirectories.
Cross-directory project includes spell their paths
from `srcBeren`; local sibling includes remain valid. Executables list their
compiled providers explicitly rather than inheriting an aggregate `LIBRARIES`
list. The existing OBJECT/STATIC library types and numerical compiler options
are preserved. All project targets inherit the common build settings;
the root CMake file sets C++20 and `beren_core` exports the headers.
Numerical unit tests share the full runtime link set. Only `domain` and
`domain_config` keep minimal link sets to check their standalone API.

A dependency is `PUBLIC` when a public header needs its includes, definitions
or compiler options, and `PRIVATE` when only implementation files need them.
For example, configuration and neutral-collision headers contain inline
OpenMP regions, so their libraries export OpenMP. ECSIM and ECSIM-Corr use
`BicgstabSolver` with mixed-precision iterative refinement: the residual is formed with the double matrix
and each correction is a float BiCGSTAB solve to 1e-2 of it, normalised to a unit right-hand side; corrections
get at most half of the iteration budget, one that does not halve the residual hands the rest to double BiCGSTAB
(`USE_MIXED_PRECISION=0` solves in double only and builds no float matrix);
AMGCL and MPI are absent from the build configuration and project includes.

Configuration construction still refers to particles, collisions, fields and
the shared boundary API. These existing source dependencies are not a claim of
an acyclic architecture: executable link lists supply the required object files
when resolving the configuration archive. Geometry configuration remains usable
without the numerical runtime, as checked by `domain_config`.

With `BUILD_TESTS=ON`, `architecture_dependencies` checks project include paths,
the established lower-module boundaries, and forbids directory-scoped CMake
commands such as global `include_directories` and `link_libraries`. Common
compile and link settings are allowed in the top-level CMake file only.
It permits only the documented exact
configuration/boundary include exceptions and rejects lower-layer dependencies
on concrete simulation steps. Third-party sources are excluded. This is a
static source-level check: it does not prove that the complete dependency graph
is acyclic and does not inspect effective compiler flags for each target.
`architecture_checker` creates small examples with valid dependencies and deliberate
errors, then checks that the source checker accepts or rejects them as expected.
Run the source check directly with:

```bash
python3 tests/check_architecture.py --source-dir srcBeren
```

## Grid and geometry interfaces

`srcBeren/grid/domain.h` combines the fixed `Grid` layout and physical `Geometry`.
`grid.h` owns cell coordinates, ghost offsets and stored node positions; `yee.h` defines
component shifts. `core/vector3.h` and `core/indexing.h` provide the shared vectors and
row-major scalar/vector indexing used by both Grid and Mesh. These headers require
neither JSON nor Eigen, particle storage or field solvers.

`config/domain_config.*` reads the grid dimensions and physical geometry from JSON before
particles and operators are constructed. `config/boundary_config.*` separately creates field
constraints, particle wall laws and secondary-emission models for that domain.
`config/json_settings.h` holds the shared checked settings readers. Simulation owns the domain;
each species borrows it through a const reference.
The domain must outlive its species and its grid layout must remain fixed. Constructing a
species from a temporary domain is rejected at compile time. Recovery reconstructs the domain
from configuration; it does not serialize references or introduce another grid copy.

CMake exports `beren_core` and `beren_grid` interface targets and the `configuration` library.
Clients include the thematic grid/core/config headers directly. Current components share the
electric-field Yee edges: each component is shifted by half a cell along its own axis.
Coordinate conversion and boundary membership use this same placement. Current gather/deposition
stencils are unchanged; the geometry helpers now agree with them.

`Grid` distinguishes physical coordinates, logical cell/node indices and storage
indices. Logical `(0,0,0)` is the unshifted node at the physical origin; storage
`(g,g,g)` denotes that node for `g` ghost layers. `to_cell_coordinates` divides
physical coordinates by the cell sizes. `to_storage_index` / `to_node_index`
translate integer indices; `storage_cell_index` selects `floor(coord/cell_size)`
before adding the halo. `Domain::to_storage_cell_coordinates` is the explicit
conversion to dimensionless floating storage coordinates. Grid initialization
checks positive finite geometry and representable scalar/vector storage sizes;
checked_floor_index relies on assertions for finite, representable inputs. Validate external data before Release kernels.

`node_position` / `field_node_index` use logical Yee nodes. Their explicitly named
storage counterparts are `storage_node_position` / `storage_field_node_index`.
`Axis` selects spatial components without repeated integer casts; `Axis::Comp`
is valid only when decoding the component coordinate of a flattened vector
index. Raw `Field3d` / `Array3D` access, flattened `sind/vind` indices and the
row-major layout remain storage operations.

`GridNodeView<Storage>` is a non-owning reference with the compile-time
`GHOST_CELLS` offset. It stores no `Grid` and performs
no wrapping, clipping, allocation or atomic updates. Its implicit constructor
accepts lvalue storage; storage must outlive it. Const storage gives const access.
Class-level constraints reject unsupported storage; Debug component and raw
container bounds checks apply. Gather functions accept the default view and
fields are passed directly. Production particle kernels validate matching field
sizes and three components once before OpenMP loops; diagnostic probes
validate every integer/half-integer node they will read.
Runtime-offset views are deliberately not part of this API.

`Stencil3D<N>` is the common tensor-product weight container, with logical
`origin`, `node(local, axis)` and weight access `(local, axis)`. The point factory
selects Linear support with `floor(coord-shift)` and Quadratic support with
`floor(coord-shift+0.5)-1`. The explicit-origin factory evaluates weights on the
requested nodes. Both work in cell units and subtract the Yee shift exactly
once. Respect representable coordinate and support bounds in Release too.

Gather, predicted/instantaneous current, density, raw second moments, diagnostic
samples and ECSIM response all use these logical stencils. E/B share integer
and half-cell weights. Linear gather retains its factored eight-corner kernel;
independent raw reference kernels live only in `tests/unit/raw_gather_reference.h`.
ECSIM response remains Linear: scalar, reference and batched Lmat2 use the same
logical point factory as gather, including negative halo positions. Floating
weights now follow that common factory rather than historical storage-coordinate
truncation; matrix formulas and summation order remain unchanged. Independent
response tests check affine-field reproduction, component-integrated response,
all eight support buckets, batch tails and half-cell boundaries.

Esirkepov trajectory current evaluates both segment endpoints on one common
four-node stencil using the explicit-origin factory. Point stencils must not
select its support. Ordinary short paths use the cell buffer; paths leaving its
support use a rebased buffer. Reflected legs keep the full timestep normalization.
Scatter translates the logical buffer origin with `to_storage_index`; the
complete footprint selects fast atomic scatter or checked scatter. Point current
uses that same mechanism. Checked trajectory scatter retains wall clipping;
it does not replace the caller's boundary handling. Both optimized density and
trajectory loops include populated lower halo bins.

Density overwrites its destination and deposits `q*mpw` for charged particles or
`mpw` for neutrals, with no cell-volume factor. Raw second moments overwrite
`m*mpw*sum(v1*v2*S)` and include bulk flow; they are not thermal pressure. Zero
padding beyond storage is skipped, while nonzero density/moment support beyond
the allocated halo is rejected. Particle insertion, sources and rebinning check
storage bounds before access. Rebinning still requires neighboring-bin motion;
particle wall fates must be handled first.

Periodic folding identifies aliases modulo the physical cell count, including
the duplicated endpoint. Disjoint halo bands retain the fast pair path. When
bands overlap, all original aliases are summed once onto owners and copied back;
response rows and columns are folded consistently with their action on periodic
fields. Maxwell neighbor offsets remain the physical forward/backward Yee
finite differences, rather than ghost-coordinate conversions.

External cylinder and coil fields use physical Yee-node positions and the box
center, independently of halo width. Bphi selects physical nodes in
`[startz,endz)`, comparing node positions directly to preserve exact endpoints.
Coil radial components vanish on the axis. The electric cylinder follows its
analytic inner `Er=value*r/2` and outer `Er=value*R^2/(2*r)` profiles at every
stored node; the former array-size-dependent radial cutoff has been removed.

`GHOST_CELLS` is a single compile-time storage halo width for the entire simulation.
Configure it with `cmake -S srcBeren -B build -DBEREN_GHOST_CELLS=1` (the default).
`Grid`, `Domain`, index conversions and node views share this value; there is no
runtime halo parameter. Stencil sizes and origins belong to each numerical
algorithm and do not depend on the storage halo width.

Tests exercise the configured halo, clipping, negative coordinates, wall
continuity and periodic aliases. To check two layers, configure a separate build
with `-DBUILD_TESTS=ON -DBEREN_GHOST_CELLS=2`, build it, and run
`ctest --test-dir build-ghost2 --output-on-failure -L unit` (use
`-B build-ghost2` when configuring that build).
