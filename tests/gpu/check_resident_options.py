"""Compare resident CUDA options and their diagnostics with CPU runs."""

import argparse
import copy
import math
import os
from pathlib import Path
import struct
import sys
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "integration"))
from validate_physics import (
    PROFILES, check_continuity, component_errors, configuration, execute, parse_energy_file, read_field, state_arrays,
)


def energy_rows(directory, steps):
    rows, error = parse_energy_file(directory)
    if error or len(rows) != steps + 1:
        raise ValueError(error or f"Incomplete energy diagnostics in {directory}")
    return rows


def continuity_rows(directory):
    lines = (directory / "continuity.txt").read_text().splitlines()
    if not lines or lines[0].split() != ["Time", "L2", "Linf"]:
        raise ValueError(f"Missing continuity columns in {directory}")
    return [tuple(map(float, line.split())) for line in lines[1:]]


def compare_particle_grids(output, timesteps, particles):
    for step in timesteps:
        for species in particles["particles"]:
            name = species["Name"]
            for quantity, components in (("Density", 1), ("Current", 3)):
                relative_path = Path("Full3D/Particles") / name / f"{quantity}_{step}.3d"
                cpu_shape, cpu_values = read_field(output / "cpu" / relative_path, components)
                gpu_shape, gpu_values = read_field(output / "cuda" / relative_path, components)
                if cpu_shape != gpu_shape or max(component_errors(gpu_values, cpu_values, components)) > 1e-9:
                    raise ValueError(f"{relative_path}: CPU and GPU particle grids differ")


def compare_runs(binary, output, system, particles, mixed):
    for backend, resident in (("cpu", "0"), ("cuda", "1")):
        with patch.dict(os.environ, {"BEREN_ECSIM_CUDA": "0", "BEREN_ECSIM_RESIDENT": resident}):
            execute(binary, output / backend, system, particles, 2, 120, mixed)

    cpu_rows = energy_rows(output / "cpu", system["LastTimestep"])
    gpu_rows = energy_rows(output / "cuda", system["LastTimestep"])
    for cpu_row, gpu_row in zip(cpu_rows, gpu_rows):
        if cpu_row.keys() != gpu_row.keys():
            raise ValueError("Energy diagnostic columns differ")
        for key, value in cpu_row.items():
            if not math.isclose(value, gpu_row[key], rel_tol=1e-8, abs_tol=1e-10):
                raise ValueError(f"{key}: CPU {value}, GPU {gpu_row[key]}")
    cpu_state = state_arrays(output / "cpu", particles)
    gpu_state = state_arrays(output / "cuda", particles)
    for name, reference in cpu_state.items():
        actual = gpu_state[name]
        if reference["shape"] != actual["shape"]:
            raise ValueError(f"{name} shape differs")
        errors = component_errors(actual["values"], reference["values"], reference["components"])
        if max(errors) > 1e-9:
            raise ValueError(f"{name}: max absolute state differences {errors}")
    for entry in system["diagnostics"]["outputs"]:
        if entry["type"] == "full3d_all":
            compare_particle_grids(output, entry["timesteps"], particles)
    for continuity in (entry for entry in system["diagnostics"]["outputs"] if entry["type"] == "charge_continuity"):
        cpu_continuity = continuity_rows(output / "cpu")
        gpu_continuity = continuity_rows(output / "cuda")
        interval = continuity["interval"]
        expected_times = [step * system["Dt"] for step in range(interval, system["LastTimestep"] + 1, interval)]
        if len(cpu_continuity) != len(expected_times) or len(gpu_continuity) != len(expected_times):
            raise ValueError("Incomplete continuity diagnostics")
        for time, cpu_row, gpu_row in zip(expected_times, cpu_continuity, gpu_continuity):
            if len(cpu_row) != 3 or len(gpu_row) != 3 or not math.isclose(cpu_row[0], time) or any(
                    not math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-10)
                    for a, b in zip(cpu_row, gpu_row)):
                raise ValueError(f"Continuity differs: CPU {cpu_row}, GPU {gpu_row}")
    return cpu_rows


def options_configuration(scheme, damping):
    system, particles = configuration(scheme, "smoke", "magnetized")
    system.update(DampingType=damping, DampCellsX_glob=[2, 1], DampCellsY_glob=[1, 2], LastTimestep=5)
    system["diagnostics"]["outputs"].extend([
        {"type": "full3d_all", "timesteps": [2, 4]},
        {"type": "recovery", "interval": system["LastTimestep"]},
    ])
    electrons = particles["particles"][0]
    source = copy.deepcopy(electrons["distribution"][0])
    source.update(type="injection", density=0.15,
                  dist_space={"type": "rectangle", "center": [0.52, 0.52, 0.52], "half_length": [0.15] * 3})
    electrons["distribution"].append(source)
    bound = copy.deepcopy(source)
    bound.update(type="injection_bound", density=0.04,
                 dist_pulse={"type": "gaussian", "mean": [0.03, 0, 0], "sigma": [0, 0, 0]})
    ions = dict(electrons, Name="Ions", Charge=1.0, Mass=1836.0, distribution=[bound])
    particles["particles"].append(ions)
    return system, particles


def compare_options(binary, output, scheme, damping, mixed):
    system, particles = options_configuration(scheme, damping)
    cpu_rows = compare_runs(binary, output, system, particles, mixed)
    if not any(row["energyDamping"] > 0 for row in cpu_rows):
        raise ValueError("Damping test did not remove energy")
    if cpu_rows[1]["IonsParticles"] != 0:
        raise ValueError("Bound injection did not exercise an initially empty device population")
    for species in ("Electrons", "Ions"):
        column = species + "Particles"
        if cpu_rows[-1][column] <= cpu_rows[1][column]:
            raise ValueError(f"{species} injection did not continue after the first step")
    if scheme == "ecsim_corr":
        check_continuity(output / "cuda", system["LastTimestep"], system["Dt"])
    print(f"{scheme}/{damping}/{'mixed' if mixed else 'fp64'}: resident options PASS", flush=True)


def er0_configuration(scheme, mode):
    system, particles = configuration(scheme, "smoke", "magnetized")
    system["LastTimestep"] = 5
    system["Boundary_conditions"] = [
        {"periodic": {"face": "XMIN"}}, {"periodic": {"face": "YMIN"}},
        {"open": [{"face": "ZMAX"}]},
        {"er0": {"face": "ZMIN", "mode": mode, "profile": "cosine", "r0": 0.9,
                 "width": 1.0, "potential_drop": 0.2}},
    ]
    system["diagnostics"]["outputs"].append({"type": "recovery", "interval": system["LastTimestep"]})
    for entry in system["diagnostics"]["outputs"]:
        if entry["type"] == "charge_continuity":
            entry["interval"] = 2
    return system, particles


def compare_er0(binary, output, scheme, mode, mixed):
    system, particles = er0_configuration(scheme, mode)
    cpu_rows = compare_runs(binary, output, system, particles, mixed)
    if cpu_rows[-1]["ElectronsParticles"] >= cpu_rows[0]["ElectronsParticles"]:
        raise ValueError("Er0 fixture did not exercise particle absorption")
    if not any(row["energyRemovedJWork"] != 0 for row in cpu_rows):
        raise ValueError("Er0 fixture did not exercise work from the masked predictor current")
    print(f"{scheme}/er0-{mode}/{'mixed' if mixed else 'fp64'}: resident options PASS", flush=True)


def compare_dense_response(binary, output, scheme, mixed, spacing=None, passes=0):
    system, particles = configuration(scheme, "smoke", "two_species")
    system["NumPartPerCell"] = 256
    if passes:
        system["CorrectorPasses"] = passes
    if spacing is not None:
        system.update(Dx=spacing[0], Dy=spacing[1], Dz=spacing[2])
        half = [0.5 * system["NumCells" + axis] * width for axis, width in zip("XYZ", spacing)]
    for species in particles["particles"]:
        species["NumPartPerCell"] = system["NumPartPerCell"]
        if spacing is not None:
            species["distribution"][0]["dist_space"].update(center=half, half_length=half)
    system["diagnostics"]["outputs"].append({"type": "recovery", "interval": system["LastTimestep"]})
    compare_runs(binary, output, system, particles, mixed)
    case = "dense-response" if spacing is None else "dense-response-exact-scaling"
    if passes:
        case += f"-passes{passes}"
    print(f"{scheme}/{case}/{'mixed' if mixed else 'fp64'}: resident options PASS", flush=True)


def compare_mixed_response(binary, output, mixed):
    scheme = "ecsim_corr"
    system, particles = configuration(scheme, "smoke", "two_species")
    ppc = 256
    system["NumPartPerCell"] = ppc
    for species in particles["particles"]:
        species["NumPartPerCell"] = ppc
        background = species["distribution"][0]
        core = copy.deepcopy(background)
        background["density"] = 2 / ppc
        core["density"] = 1 - background["density"]
        core["dist_space"]["half_length"] = [0.7 * width for width in background["dist_space"]["half_length"]]
        species["distribution"].append(core)
    system["diagnostics"]["outputs"].extend([
        {"type": "full3d_all", "timesteps": [system["LastTimestep"]]},
        {"type": "recovery", "interval": system["LastTimestep"]},
    ])
    compare_runs(binary, output, system, particles, mixed)
    print(f"{scheme}/mixed-response/{'mixed' if mixed else 'fp64'}: resident options PASS", flush=True)


def compare_sparse_response(binary, output, mixed):
    with patch.dict(PROFILES, sparse_odd=((7, 6, 5), 2, 6)):
        system, particles = configuration("ecsim_corr", "sparse_odd", "magnetized")
    system["CorrectorPasses"] = 1
    system["diagnostics"]["outputs"].append({"type": "recovery", "interval": system["LastTimestep"]})
    compare_runs(binary, output, system, particles, mixed)
    check_continuity(output / "cuda", system["LastTimestep"], system["Dt"])
    print(f"ecsim_corr/sparse-odd/{'mixed' if mixed else 'fp64'}: resident options PASS", flush=True)


def boundary_rows(directory):
    header, *rows = (directory / "boundary.txt").read_text().splitlines()
    names = header.split()
    table = []
    for row in rows:
        values = row.split()
        if len(values) != len(names):
            raise ValueError(f"{directory}: wrong number of boundary diagnostic columns")
        table.append(dict(zip(names, map(float, values))))
    return table


def compare_open_cylinder(binary, output, mixed, passes, long_drift=False, quadratic=False):
    system, particles = configuration("ecsim_corr", "smoke", "magnetized")
    system.update(LastTimestep=5, Dt=0.16, CorrectorPasses=passes, QuadraticPointPredictor=quadratic,
                  CylinderDomain={"center": [1.2, 0.9], "radius": 0.8},
                  Boundary_conditions=[{"open": [{"face": face} for face in
                                                  ("CYLINDER", "XMIN", "XMAX", "YMIN", "YMAX", "ZMIN", "ZMAX")]}])
    system["diagnostics"]["outputs"].extend([
        {"type": "boundary_stats", "interval": 1},
        {"type": "recovery", "interval": system["LastTimestep"]},
    ])
    electrons = particles["particles"][0]
    electrons["NumPartPerCell"] = 256
    clouds = [
        ([1.2, 0.9, 0.6], [0.24, 0.24, 0.24], [0.03, 0, 0]),
        ([1.96, 0.9, 0.6], [0.025, 0.07, 0.12], [0.70, 0, 0]),
        ([1.2, 0.9, 1.105], [0.12, 0.12, 0.02], [0, 0, 0.70]),
    ]
    if long_drift:
        system["Dt"] = 1.6
        electrons["Density"] = 0.01
        # Both displaced clouds hit an open wall during the first drift.
        # Their physical legs exceed one cell and the CPU removes the
        # particles before binning the surviving population.
        clouds[1] = ([1.50, 0.9, 0.6], [0.025, 0.07, 0.12], [0.8, 0, 0])
        clouds[2] = ([1.2, 0.9, 0.70], [0.12, 0.12, 0.02], [0, 0, 0.8])
    electrons["distribution"] = [
        {"type": "initial", "density": 1.0,
         "dist_space": {"type": "rectangle", "center": center, "half_length": half},
         "dist_pulse": {"type": "gaussian", "mean": velocity, "sigma": [0.0, 0.0, 0.0]}}
        for center, half, velocity in clouds
    ]
    rows = compare_runs(binary, output, system, particles, mixed)
    cpu_boundary = boundary_rows(output / "cpu")
    cuda_boundary = boundary_rows(output / "cuda")
    if len(cpu_boundary) != system["LastTimestep"] + 1 or len(cpu_boundary) != len(cuda_boundary):
        raise ValueError("Incomplete boundary diagnostics")
    for cpu_step, cuda_step in zip(cpu_boundary, cuda_boundary):
        if cpu_step.keys() != cuda_step.keys():
            raise ValueError("Boundary diagnostic columns differ")
        for key, value in cpu_step.items():
            if not math.isclose(value, cuda_step[key], rel_tol=1e-8, abs_tol=1e-10):
                raise ValueError(f"{key}: CPU {value}, GPU {cuda_step[key]}")
    for face in ("CYLINDER", "ZMAX"):
        if not any(row[f"Electrons_{face}LostN"] > 0 for row in cpu_boundary):
            raise ValueError(f"Open cylinder fixture did not exercise absorption at {face}")
    if not any(row["energyWallTransfer"] != 0.0 for row in rows):
        raise ValueError("Open cylinder fixture did not exercise wall transfer")
    case = "open-cylinder-long-drift" if long_drift else "open-cylinder"
    case += "-quadratic" if quadratic else ""
    print(f"ecsim_corr/{case}-passes{passes}/{'mixed' if mixed else 'fp64'}: resident options PASS", flush=True)


def canon_configuration(tolerance=None):
    """A small Canon trap: open cylinder, two coils, injected plasma, er0 plateau on both ends,
    the quadratic point predictor and the global energy correction of the production runs."""
    system, particles = configuration("ecsim_corr", "smoke", "magnetized")
    cells, radius, centre_z = (24, 24, 40), 12.0, 20.0
    plateau = {"profile": "plateau", "mode": "solv", "r0": 4.0, "width": 1.5, "potential_drop": 5.0}
    system.update(Dx=1.0, Dy=1.0, Dz=1.0, Dt=2.0, LastTimestep=16, RecoveryInterval=16, NumPartPerCell=27,
                  Tau=40, CorrectorPasses=0, QuadraticPointPredictor=True, EnergyCorrection="global",
                  CylinderDomain={"center": [radius, radius], "radius": radius},
                  ExternalFieldB=[{"uniform_field": {"value": [0.0, 0.0, 0.0]}},
                                  {"coils": [{"z": centre_z - 13.0, "R": 11, "I": 2},
                                             {"z": centre_z + 13.0, "R": 11, "I": 2}]}],
                  Boundary_conditions=[{"open": [{"face": "CYLINDER"}]},
                                       {"er0": dict(plateau, face="ZMIN")}, {"er0": dict(plateau, face="ZMAX")}])
    if tolerance is not None:
        system["ResponseSolverTolerance"] = tolerance
    for axis, count in zip("XYZ", cells):
        system["NumCells" + axis] = count
    planes = {"x": [radius], "y": [radius], "z": [centre_z, 1.0]}
    system["diagnostics"]["outputs"].extend([
        {"type": "boundary_stats", "interval": 1},
        {"type": "recovery", "interval": system["LastTimestep"]},
        {"type": "density_2d", "species": "all", "planes": planes, "interval": 4, "average_steps": 4},
        {"type": "pressure_2d", "species": "all", "planes": planes, "interval": 8},
        {"type": "current_2d", "species": "all", "planes": planes, "interval": 8, "average_steps": 4},
        {"type": "energy_spectrum", "species": "all", "interval": 8},
    ])
    space = {"type": "cylinder_z", "center": [radius, radius, centre_z], "radius": 5, "half_length": 6}
    pulse = {"type": "gaussian", "mean": [0, 0, 0], "sigma": [1.0, 1.0, 1.0]}
    particles = {"particles": [
        {"Name": name, "Charge": charge, "Density": 1.0, "Mass": mass, "NumPartPerCell": 27,
         "distribution": [{"type": "injection", "dist_space": space, "dist_pulse": pulse,
                           "density": system["Dt"] / system["Tau"]}]}
        for name, charge, mass in (("Electrons", -1.0, 1.0), ("Ions", 1.0, 100.0))]}
    return system, particles


def compare_slices(output):
    """Particle Diag2D files (density, pressure, current) of the CPU and GPU runs."""
    cpu_files = sorted(p.relative_to(output / "cpu") for p in (output / "cpu" / "Particles").rglob("*_Plane*"))
    gpu_files = sorted(p.relative_to(output / "cuda") for p in (output / "cuda" / "Particles").rglob("*_Plane*"))
    if not cpu_files or cpu_files != gpu_files:
        raise ValueError(f"Slice files differ: {len(cpu_files)} CPU, {len(gpu_files)} GPU")
    worst = 0.0
    for name in cpu_files:
        a = (output / "cpu" / name).read_bytes()
        b = (output / "cuda" / name).read_bytes()
        if len(a) != len(b):
            raise ValueError(f"{name}: sizes differ")
        values_a = struct.unpack(f"={len(a) // 4}f", a)
        values_b = struct.unpack(f"={len(b) // 4}f", b)
        scale = max(max(abs(v) for v in values_a), 1e-30)
        worst = max(worst, max(abs(x - y) for x, y in zip(values_a, values_b)) / scale)
    if worst > 1e-5:
        raise ValueError(f"Slices differ: max relative to the plane maximum {worst}")
    return len(cpu_files), worst


def compare_spectra(output):
    """Energy spectra of the CPU and GPU runs: same totals and ranges, few particles in another bin."""
    cpu_files = sorted(p.relative_to(output / "cpu") for p in (output / "cpu" / "Particles").rglob("energy_spectrum_*"))
    gpu_files = sorted(p.relative_to(output / "cuda") for p in (output / "cuda" / "Particles").rglob("energy_spectrum_*"))
    if not cpu_files or cpu_files != gpu_files:
        raise ValueError(f"Spectrum files differ: {len(cpu_files)} CPU, {len(gpu_files)} GPU")
    worst = 0.0
    for name in cpu_files:
        a = [line.split() for line in (output / "cpu" / name).read_text().splitlines() if line.strip()]
        b = [line.split() for line in (output / "cuda" / name).read_text().splitlines() if line.strip()]
        if len(a) != len(b):
            raise ValueError(f"{name}: bin counts differ")
        counts_a = [float(row[-1]) for row in a]
        counts_b = [float(row[-1]) for row in b]
        total = max(sum(counts_a), 1.0)
        if sum(counts_a) != sum(counts_b):
            raise ValueError(f"{name}: totals {sum(counts_a)} and {sum(counts_b)}")
        for row_a, row_b in zip(a, b):
            for x, y in zip(row_a[:-1], row_b[:-1]):
                if not math.isclose(float(x), float(y), rel_tol=1e-6, abs_tol=1e-12):
                    raise ValueError(f"{name}: bin edges {row_a} and {row_b}")
        worst = max(worst, sum(abs(x - y) for x, y in zip(counts_a, counts_b)) / total)
    if worst > 1e-3:
        raise ValueError(f"Spectra differ: {worst} of the particles change bins")
    return len(cpu_files), worst


def compare_canon(binary, output, mixed, tolerance=None):
    system, particles = canon_configuration(tolerance)
    rows = compare_runs(binary, output, system, particles, mixed)
    files, worst = compare_slices(output)
    print(f"ecsim_corr/canon: {files} particle slice files agree to {worst:.1e} (float32 files)", flush=True)
    spectra, moved = compare_spectra(output)
    print(f"ecsim_corr/canon: {spectra} spectra agree, {moved:.1e} of the particles in another bin", flush=True)
    cpu_boundary = boundary_rows(output / "cpu")
    cuda_boundary = boundary_rows(output / "cuda")
    for cpu_step, cuda_step in zip(cpu_boundary, cuda_boundary):
        for key, value in cpu_step.items():
            if not math.isclose(value, cuda_step[key], rel_tol=1e-8, abs_tol=1e-10):
                raise ValueError(f"{key}: CPU {value}, GPU {cuda_step[key]}")
    if not any(row.get("energyWallTransfer", 0.0) != 0.0 for row in rows):
        print("ecsim_corr/canon: note, no wall transfer in this window", flush=True)
    label = "" if tolerance is None else f"-tolerance{tolerance:g}"
    print(f"ecsim_corr/canon-quadratic-er0-plateau{label}/{'mixed' if mixed else 'fp64'}: resident options PASS", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    scope = parser.add_mutually_exclusive_group()
    scope.add_argument("--periodic-only", action="store_true", help="run periodic response cases")
    scope.add_argument("--open-only", action="store_true", help="run open-wall cases")
    scope.add_argument("--canon-only", action="store_true", help="run the cylinder cases of the Canon scheme")
    args = parser.parse_args()
    if args.canon_only:
        for mixed in (False, True):
            compare_open_cylinder(args.binary.resolve(), args.output / f"cylinder-quadratic-{mixed}", mixed, 0,
                                  quadratic=True)
            compare_canon(args.binary.resolve(), args.output / f"canon-{mixed}", mixed)
        sys.exit(0)
    if not args.periodic_only:
        for mixed in (False, True):
            for passes in (0, 1):
                compare_open_cylinder(args.binary.resolve(), args.output / f"cylinder-{mixed}-{passes}", mixed, passes)
            compare_open_cylinder(args.binary.resolve(), args.output / f"cylinder-long-{mixed}", mixed, 1, long_drift=True)
    if args.open_only:
        for mode in ("overwrite", "solv"):
            for mixed in (False, True):
                compare_er0(args.binary.resolve(), args.output / f"er0-{mode}-{mixed}", "ecsim_corr", mode, mixed)
        sys.exit(0)
    for scheme in ("ecsim", "ecsim_corr"):
        for mixed in (False, True):
            compare_dense_response(args.binary.resolve(), args.output / scheme / "dense-response" / str(mixed),
                                   scheme, mixed)
            if scheme == "ecsim_corr":
                compare_dense_response(args.binary.resolve(),
                                       args.output / scheme / "dense-response-exact-scaling" / str(mixed),
                                       scheme, mixed, spacing=(0.5, 0.3, 0.25))
                compare_mixed_response(args.binary.resolve(), args.output / scheme / "mixed-response" / str(mixed), mixed)
                compare_sparse_response(args.binary.resolve(), args.output / scheme / "sparse-odd" / str(mixed), mixed)
                for passes in (1, 2):
                    compare_dense_response(args.binary.resolve(),
                                           args.output / scheme / f"dense-response-passes{passes}" / str(mixed),
                                           scheme, mixed, passes=passes)
        if args.periodic_only:
            continue
        for damping in ("Rectangle", "CircleXY"):
            for mixed in (False, True):
                compare_options(args.binary.resolve(), args.output / scheme / damping / str(mixed), scheme, damping,
                                mixed)
        for mode in ("overwrite", "solv"):
            for mixed in (False, True):
                compare_er0(args.binary.resolve(), args.output / scheme / f"er0-{mode}" / str(mixed),
                            scheme, mode, mixed)
