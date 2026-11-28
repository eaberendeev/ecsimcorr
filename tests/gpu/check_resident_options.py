"""Compare resident CUDA options and their diagnostics with CPU runs."""

import argparse
import copy
import math
import os
from pathlib import Path
import sys
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "integration"))
from validate_physics import (
    check_continuity, component_errors, configuration, execute, parse_energy_file, read_field, state_arrays,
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    for scheme in ("ecsim", "ecsim_corr"):
        for mixed in (False, True):
            compare_dense_response(args.binary.resolve(), args.output / scheme / "dense-response" / str(mixed),
                                   scheme, mixed)
            if scheme == "ecsim_corr":
                compare_dense_response(args.binary.resolve(),
                                       args.output / scheme / "dense-response-exact-scaling" / str(mixed),
                                       scheme, mixed, spacing=(0.5, 0.3, 0.25))
                compare_mixed_response(args.binary.resolve(), args.output / scheme / "mixed-response" / str(mixed), mixed)
                for passes in (1, 2):
                    compare_dense_response(args.binary.resolve(),
                                           args.output / scheme / f"dense-response-passes{passes}" / str(mixed),
                                           scheme, mixed, passes=passes)
        for damping in ("Rectangle", "CircleXY"):
            for mixed in (False, True):
                compare_options(args.binary.resolve(), args.output / scheme / damping / str(mixed), scheme, damping,
                                mixed)
        for mode in ("overwrite", "solv"):
            for mixed in (False, True):
                compare_er0(args.binary.resolve(), args.output / scheme / f"er0-{mode}" / str(mixed),
                            scheme, mode, mixed)
