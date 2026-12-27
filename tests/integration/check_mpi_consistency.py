#!/usr/bin/env python3
"""Multi-rank MPI consistency & regression checks for beren3d.

Verifies that multi-rank runs complete without deadlocks and reproduce
single-rank energy.txt to numerical precision across:
  1. Open-X / periodic-YZ (48x8x8) on np=1,3,4 for both ecsim and ecsim_corr
     (regression test for asymmetric fixed_columns_ halo-exchange deadlock).
  2. Periodic 16x16x16 with Rectangle damping along periodic axes (np=1 vs 4).
  3. Open cylinder with CircleXY damping (12x12x12 local halo & 4x4x4 fallback).
  4. Cross-rank Recovery checkpoint/restart (np=4 -> np=2 vs continuous np=1).
  5. Optional unified Chrome-trace profiler JSON across all ranks.
"""

import argparse
import copy
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def make_particles(cells, spacing, ppc=4, cylinder=False):
    lengths = [n * spacing for n in cells]
    center = [0.5 * L for L in lengths]
    if cylinder:
        region = {
            "type": "cylinder_z",
            "center": center,
            "radius": 0.35 * min(lengths[:2]),
            "half_length": 0.4 * lengths[2],
        }
    else:
        region = {
            "type": "rectangle",
            "center": center,
            "half_length": [0.4 * L for L in lengths],
        }

    def species(name, charge, mass, temp):
        return {
            "Name": name,
            "Charge": charge,
            "Mass": mass,
            "Density": 1.0,
            "NumPartPerCell": ppc,
            "distribution": [{
                "type": "initial",
                "dist_space": copy.deepcopy(region),
                "dist_pulse": {"type": "gaussian", "mean": [0.0, 0.0, 0.0], "sigma": [temp] * 3},
                "density": 1.0,
            }],
        }

    return {"particles": [species("Electrons", -1.0, 1.0, 0.08), species("Ions", 1.0, 100.0, 0.008)]}


def make_system(scheme, cells, spacing, dt, steps, boundaries, damping="None", damp_cells=(0, 0),
                cylinder=False, extra_outputs=None):
    outputs = [{"type": "energy_balance", "interval": 1}]
    if extra_outputs:
        outputs.extend(extra_outputs)
    system = {
        "Scheme": scheme,
        "Dx": spacing,
        "Dy": spacing,
        "Dz": spacing,
        "Dt": dt,
        "NumCellsX": cells[0],
        "NumCellsY": cells[1],
        "NumCellsZ": cells[2],
        "StartTimeStep": 0,
        "LastTimestep": steps,
        "StartFromTime": 0,
        "n0": 1.0e18,
        "NumPartPerCell": 4,
        "k_particles_reservation": -1.0,
        "Boundary_conditions": boundaries,
        "DampingType": damping,
        "DampCellsX_glob": list(damp_cells),
        "DampCellsY_glob": list(damp_cells),
        "DampCellsZ_glob": list(damp_cells),
        "Collisions": [],
        "VerboseStep": False,
        "diagnostics": {"outputs": outputs},
    }
    if cylinder:
        lengths = [n * spacing for n in cells]
        system["CylinderDomain"] = {
            "radius": 0.45 * min(lengths[:2]),
            "center": [0.5 * lengths[0], 0.5 * lengths[1]],
        }
    return system


def run_beren(binary, mpirun, workdir, system_cfg, particles_cfg, ranks, threads, timeout, extra_env=None):
    workdir.mkdir(parents=True, exist_ok=True)
    (workdir / "system_config.json").write_text(json.dumps(system_cfg, indent=2))
    (workdir / "particles_config.json").write_text(json.dumps(particles_cfg, indent=2))
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(threads)
    if extra_env:
        env.update(extra_env)
    cmd = [str(mpirun), "-np", str(ranks), str(binary)] if ranks > 1 else [str(binary)]
    res = subprocess.run(cmd, cwd=workdir, env=env, capture_output=True, text=True, timeout=timeout)
    if res.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={res.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )
    banners = res.stdout.count("=== beren3d ===")
    if banners != 1:
        raise RuntimeError(
            f"MPI launcher/library mismatch: expected 1 root banner for -np {ranks}, "
            f"saw {banners} (command: {' '.join(cmd)})"
        )


def parse_energy(path):
    lines = [line.strip() for line in path.read_text().splitlines() if line.strip()]
    if len(lines) < 2:
        raise RuntimeError(f"Empty energy.txt at {path}")
    header = lines[0].split()
    rows = [[float(tok) for tok in line.split()] for line in lines[1:]]
    return header, rows


def compare_energy(label, ref_path, cmp_path, atol=1e-11, rtol=1e-10):
    h_ref, r_ref = parse_energy(ref_path)
    h_cmp, r_cmp = parse_energy(cmp_path)
    if h_ref != h_cmp:
        raise AssertionError(f"{label}: energy.txt headers differ: {h_ref} vs {h_cmp}")
    if len(r_ref) != len(r_cmp):
        raise AssertionError(f"{label}: row counts differ: {len(r_ref)} vs {len(r_cmp)}")
    max_err = 0.0
    worst = ""
    for step_idx, (row_a, row_b) in enumerate(zip(r_ref, r_cmp)):
        for col, a, b in zip(h_ref, row_a, row_b):
            if not (math.isfinite(a) and math.isfinite(b)):
                raise AssertionError(f"{label}: non-finite value at row {step_idx} col {col}: {a} vs {b}")
            diff = abs(a - b)
            tol = atol + rtol * max(abs(a), abs(b))
            if diff > max_err:
                max_err = diff
                worst = f"row={step_idx} col={col} ref={a:.12e} cmp={b:.12e}"
            if diff > tol:
                raise AssertionError(
                    f"{label}: mismatch at row {step_idx} col {col}: ref={a:.12e} cmp={b:.12e} "
                    f"diff={diff:.3e} > tol={tol:.3e}"
                )
    print(f"  PASS {label} (max_abs_diff={max_err:.3e}, {worst})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--mpirun", default="mpirun")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--timeout", type=int, default=60)
    parser.add_argument("--check-profiler", action="store_true")
    args = parser.parse_args()

    binary = args.binary.resolve()
    mpirun = shutil.which(args.mpirun) or args.mpirun

    with tempfile.TemporaryDirectory(prefix="beren_mpi_check_") as tmp:
        root = Path(tmp)

        # 1. Open-X / periodic-YZ (48x8x8) deadlock regression on np=1, 3, 4.
        open_x_bc = [
            {"open": [{"face": "XMIN"}, {"face": "XMAX"}]},
            {"periodic": {"face": "YMIN"}},
            {"periodic": {"face": "ZMIN"}},
        ]
        for scheme in ("ecsim", "ecsim_corr"):
            cells = [48, 8, 8]
            particles = make_particles(cells, 0.5, ppc=4)
            system = make_system(scheme, cells, 0.5, 0.5, 4, open_x_bc)
            ref_dir = root / f"open_x_{scheme}_np1"
            run_beren(binary, mpirun, ref_dir, system, particles, 1, args.threads, args.timeout)
            for np_ranks in (3, 4):
                cmp_dir = root / f"open_x_{scheme}_np{np_ranks}"
                run_beren(binary, mpirun, cmp_dir, system, particles, np_ranks, args.threads, args.timeout)
                compare_energy(f"open_x_{scheme} np=1 vs np={np_ranks}", ref_dir / "energy.txt", cmp_dir / "energy.txt")

        # 2. Periodic 16x16x16 + Rectangle damping along periodic axes (np=1 vs np=4).
        periodic_bc = [{"periodic": {"face": f}} for f in ("XMIN", "YMIN", "ZMIN")]
        cells = [16, 16, 16]
        particles = make_particles(cells, 0.5, ppc=2)
        system = make_system("ecsim_corr", cells, 0.5, 0.5, 4, periodic_bc, damping="Rectangle", damp_cells=(2, 2))
        ref_dir = root / "periodic_damp_np1"
        cmp_dir = root / "periodic_damp_np4"
        run_beren(binary, mpirun, ref_dir, system, particles, 1, args.threads, args.timeout)
        run_beren(binary, mpirun, cmp_dir, system, particles, 4, args.threads, args.timeout)
        compare_energy("periodic_rect_damping np=1 vs np=4", ref_dir / "energy.txt", cmp_dir / "energy.txt")

        # 3. Open cylinder + CircleXY damping (12x12x12 local halo + 4x4x4 tiny fallback for both ecsim_corr and ecsim).
        cyl_bc = [{"open": [{"face": f} for f in ("CYLINDER", "XMIN", "XMAX", "YMIN", "YMAX", "ZMIN", "ZMAX")]}]
        for label, scheme, cells in (
            ("cylinder_12", "ecsim_corr", [12, 12, 12]),
            ("cylinder_4_fallback_corr", "ecsim_corr", [4, 4, 4]),
            ("cylinder_4_fallback_ecsim", "ecsim", [4, 4, 4]),
        ):
            particles = make_particles(cells, 0.5, ppc=4, cylinder=True)
            system = make_system(scheme, cells, 0.5, 0.5, 4, cyl_bc, damping="CircleXY",
                                 damp_cells=(2, 2), cylinder=True)
            ref_dir = root / f"{label}_np1"
            cmp_dir = root / f"{label}_np4"
            run_beren(binary, mpirun, ref_dir, system, particles, 1, args.threads, args.timeout)
            run_beren(binary, mpirun, cmp_dir, system, particles, 4, args.threads, args.timeout)
            compare_energy(f"{label} np=1 vs np=4", ref_dir / "energy.txt", cmp_dir / "energy.txt")

        # 4. Cross-rank Recovery checkpoint/restart: np=4 (0..2) -> np=2 (2..4) vs continuous np=1 (0..4).
        cells = [12, 12, 12]
        particles = make_particles(cells, 0.5, ppc=4)
        sys_cont = make_system("ecsim_corr", cells, 0.5, 0.5, 4, periodic_bc)
        cont_dir = root / "recovery_cont_np1"
        run_beren(binary, mpirun, cont_dir, sys_cont, particles, 1, args.threads, args.timeout)

        sys_p1 = make_system("ecsim_corr", cells, 0.5, 0.5, 2, periodic_bc,
                             extra_outputs=[{"type": "recovery", "interval": 2}])
        p1_dir = root / "recovery_p1_np4"
        run_beren(binary, mpirun, p1_dir, sys_p1, particles, 4, args.threads, args.timeout)

        sys_p2 = copy.deepcopy(sys_cont)
        sys_p2["StartTimeStep"] = 2
        sys_p2["StartFromTime"] = 1.0
        p2_dir = p1_dir / "restart_np2"
        run_beren(binary, mpirun, p2_dir, sys_p2, particles, 2, args.threads, args.timeout)

        h_cont, r_cont = parse_energy(cont_dir / "energy.txt")
        h_p2, r_p2 = parse_energy(p2_dir / "energy.txt")
        if h_cont != h_p2 or len(r_p2) < 3:
            raise AssertionError("recovery restart produced unexpected energy.txt shape")
        # Compare steps 3 and 4 (rows 3..4 of continuous run vs rows 1..2 of restart;
        # row 0 of restart is the initial make_diagnostic(0) snapshot before stepping).
        for offset, (row_a, row_b) in enumerate(zip(r_cont[3:], r_p2[1:])):
            for col, a, b in zip(h_cont, row_a, row_b):
                diff = abs(a - b)
                tol = 1e-11 + 1e-10 * max(abs(a), abs(b))
                if diff > tol:
                    raise AssertionError(
                        f"recovery_restart mismatch at step {3 + offset} col {col}: {a:.12e} vs {b:.12e}"
                    )
        print("  PASS recovery_restart np=4->np=2 vs continuous np=1")

        # 5. Optional unified Chrome-trace JSON check.
        if args.check_profiler:
            prof_dir = root / "profiler_np4"
            sys_prof = make_system("ecsim_corr", [12, 12, 12], 0.5, 0.5, 2, periodic_bc)
            run_beren(
                binary, mpirun, prof_dir, sys_prof, particles, 4, args.threads, args.timeout,
                extra_env={"TIMER_START_STEP": "1", "TIMER_END_STEP": "2", "TIMERED_SIM_STEPS": "2"},
            )
            prof_path = prof_dir / "profile_it_2.json"
            if not prof_path.is_file():
                raise AssertionError(f"Expected unified profiler output {prof_path}")
            trace = json.loads(prof_path.read_text())
            pids = {ev["pid"] for ev in trace if "pid" in ev}
            if pids != {0, 1, 2, 3}:
                raise AssertionError(f"Expected pids {{0,1,2,3}} in unified profile, got {pids}")
            if any(not ev.get("name") for ev in trace):
                raise AssertionError("Found empty event name in unified profile JSON")
            print(f"  PASS profiler_unified_json ({len(trace)} events across pids={sorted(pids)})")

    print("All MPI consistency checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
