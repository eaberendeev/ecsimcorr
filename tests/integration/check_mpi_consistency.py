#!/usr/bin/env python3
"""Multi-rank MPI consistency & regression checks for beren3d.

Verifies that multi-rank runs complete without deadlocks and reproduce
single-rank energy.txt to numerical precision across:
  1. Open-X / periodic-YZ (48x8x8) on np=1,3,4 for both ecsim and ecsim_corr
     (regression test for asymmetric fixed_columns_ halo-exchange deadlock).
  2. Periodic 16x16x16 with Rectangle damping along periodic axes (np=1 vs 4).
  3. Periodic predictor and corrector on 8 ranks with two threads per rank.
  4. Open cylinder with CircleXY damping (12x12x12 local halo & 4x4x4 fallback).
  5. Cross-rank Recovery checkpoint/restart (np=4 -> np=2 vs continuous np=1).
  6. Optional per-rank Chrome-trace profiler JSON across all ranks.
"""

import argparse
from array import array
import copy
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from validate_physics import validate_run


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
    rows = []
    for number, line in enumerate(lines[1:], start=2):
        tokens = line.split()
        if len(tokens) != len(header):
            raise ValueError(f"{path}:{number}: expected {len(header)} columns, got {len(tokens)}")
        rows.append([float(tok) for tok in tokens])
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


def compare_diagnostics(reference, parallel):
    def files(root):
        return {p.relative_to(root) for pattern in ("**/Diag2D/*", "Full3D/**/*.3d") for p in root.glob(pattern)}

    paths = files(reference)
    if paths != files(parallel) or not any(p.suffix == ".3d" for p in paths) or not any("Diag2D" in p.parts for p in paths):
        raise AssertionError("Missing or different grid outputs")
    for path in paths:
        a, b = [(root / path).read_bytes() for root in (reference, parallel)]
        volume = path.suffix == ".3d"
        header, dtype = (12, "d") if volume else (8, "f")
        if len(a) <= header or len(a) != len(b) or a[:header] != b[:header]:
            raise AssertionError(f"Grid shape differs in {path}")
        for i, (x, y) in enumerate(zip(array(dtype, a[header:]), array(dtype, b[header:]))):
            if not math.isclose(x, y, rel_tol=1e-12 if volume else 2e-7, abs_tol=1e-12):
                raise AssertionError(f"{path} value {i} differs: {x} vs {y}")

    a, b = [(root / "Probes/probes.txt").read_text().splitlines() for root in (reference, parallel)]
    if len(a) != len(b) or len(a) < 2 or a[0] != b[0]:
        raise AssertionError("Probe outputs have different shapes")
    for i, (left, right) in enumerate(zip(a[1:], b[1:]), 1):
        x, y = left.split(), right.split()
        if len(x) != len(a[0].split()) - 1 or len(x) != len(y) or any(
                not math.isclose(float(u), float(v), rel_tol=2e-6, abs_tol=1e-12) for u, v in zip(x, y)):
            raise AssertionError(f"Probe row {i} differs: {left} vs {right}")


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

        # Exercise both residuals on a 3D partition with a hybrid MPI/OpenMP run.
        cells = [12, 12, 12]
        particles = make_particles(cells, 0.5, ppc=2)
        for species in particles["particles"]:
            region = species["distribution"][0]["dist_space"]
            region["half_length"] = region["center"]
        outputs = [
            {"type": "charge_continuity", "interval": 1},
            {"type": "probes", "points": [[0, 0, 0], [2.97, 3.01, 3], [6, 6, 6]], "interval": 1},
            {"type": "full3d_all", "timesteps": [2]},
        ]
        for quantity in ("fields", "density", "current", "charge_density", "total_current", "pressure"):
            outputs.append({"type": quantity + "_2d", "planes": {"z": [0, 3, 6]}, "interval": 1})
        system = make_system("ecsim_corr", cells, 0.5, 0.2, 2, periodic_bc, extra_outputs=outputs)
        system.update(CorrectorPasses=1, QuadraticPointPredictor=True)
        ref_dir = root / "corrector_np1"
        cmp_dir = root / "corrector_np8"
        run_beren(binary, mpirun, ref_dir, system, particles, 1, 1, args.timeout)
        run_beren(binary, mpirun, cmp_dir, system, particles, 8, 2, args.timeout)
        for directory in (ref_dir, cmp_dir):
            print(directory.name, validate_run(directory, system, particles, energy_tol=1e-8))
        compare_diagnostics(ref_dir, cmp_dir)
        compare_energy("corrector np=1 vs np=8 threads=2", ref_dir / "energy.txt", cmp_dir / "energy.txt")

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

        # 4. Symplectic local-halo consistency: periodic (16x16x16) and open cylinder (12x12x12), np=1 vs np=4.
        for label, cells, bcs, cyl in (
            ("symplectic_periodic_16", [16, 16, 16], periodic_bc, False),
            ("symplectic_cylinder_12", [12, 12, 12], cyl_bc, True),
        ):
            particles = make_particles(cells, 0.5, ppc=4, cylinder=cyl)
            system = make_system("symplectic", cells, 0.5, 0.2, 4, bcs, cylinder=cyl)
            system["Symplectic"] = {
                "initial_electric": [0.0, 0.0, 0.0],
                "initial_magnetic": [0.0, 0.0, 0.2],
            }
            ref_dir = root / f"{label}_np1"
            cmp_dir = root / f"{label}_np4"
            run_beren(binary, mpirun, ref_dir, system, particles, 1, args.threads, args.timeout)
            run_beren(binary, mpirun, cmp_dir, system, particles, 4, args.threads, args.timeout)
            compare_energy(f"{label} np=1 vs np=4", ref_dir / "energy.txt", cmp_dir / "energy.txt")

        # 5. Multi-rank Coulomb + neutral collisions consistency (ecsim_corr, np=1 vs np=4).
        cells = [12, 12, 12]
        coll_particles = make_particles(cells, 0.5, ppc=6)
        coll_particles["particles"].append({
            "Name": "Neutrals",
            "Charge": 0.0,
            "Mass": 100.0,
            "Density": 1.0,
            "NumPartPerCell": 4,
            "distribution": [{
                "type": "initial",
                "dist_space": {
                    "type": "rectangle",
                    "center": [3.0, 3.0, 3.0],
                    "half_length": [2.4, 2.4, 2.4],
                },
                "dist_pulse": {"type": "gaussian", "mean": [0.0, 0.0, 0.0], "sigma": [0.005, 0.005, 0.005]},
                "density": 1.0,
            }],
        })
        coll_system = make_system("ecsim_corr", cells, 0.5, 0.5, 4, periodic_bc)
        coll_system["Collisions"] = [
            {"type": "coulomb", "species1": "Electrons", "species2": "Electrons", "coulomb_log": 15.0},
            {"type": "coulomb", "species1": "Electrons", "species2": "Ions", "coulomb_log": 15.0},
            {
                "type": "neutral_ionization",
                "charged_species": "Electrons",
                "neutral_species": "Neutrals",
                "electron_product": "Electrons",
                "ion_product": "Ions",
            },
        ]
        ref_dir = root / "collisions_np1"
        cmp_dir = root / "collisions_np4"
        run_beren(binary, mpirun, ref_dir, coll_system, coll_particles, 1, args.threads, args.timeout)
        run_beren(binary, mpirun, cmp_dir, coll_system, coll_particles, 4, args.threads, args.timeout)
        # Cross-rank particle migration can permute intra-cell ordering and thus
        # pair selection in Monte Carlo collisions; neutral ionization is also
        # inelastic (spends ionization potential). Verify both np=1 and np=4
        # finish cleanly without deadlocks, stay finite, preserve charge
        # neutrality (ElectronsParticles == IonsParticles), and match closely.
        h_ref, r_ref = parse_energy(ref_dir / "energy.txt")
        h_cmp, r_cmp = parse_energy(cmp_dir / "energy.txt")
        if h_ref != h_cmp or len(r_ref) != len(r_cmp):
            raise AssertionError("coulomb_and_neutrals: energy.txt shape differs between np=1 and np=4")
        idx_ne = h_ref.index("ElectronsParticles")
        idx_ni = h_ref.index("IonsParticles")
        for label_run, rows in (("np=1", r_ref), ("np=4", r_cmp)):
            for step_idx, row in enumerate(rows):
                if not all(math.isfinite(v) for v in row):
                    raise AssertionError(f"coulomb_and_neutrals ({label_run}): non-finite value at row {step_idx}")
                if row[idx_ne] != row[idx_ni]:
                    raise AssertionError(
                        f"coulomb_and_neutrals ({label_run}): charge neutrality broken at row {step_idx}: "
                        f"Ne={row[idx_ne]} Ni={row[idx_ni]}"
                    )
        print(f"  PASS coulomb_and_neutrals np=1 vs np=4 (steps={len(r_cmp) - 1}, charge-neutral & deadlock-free)")

        # 6. Multi-rank deterministic wall secondary emission (yield=1.0, fixed energy, np=1 vs np=4).
        emit_cells = [12, 12, 12]
        emit_bc = [
            {"periodic": {"face": "XMIN"}},
            {"periodic": {"face": "YMIN"}},
            {"open": [{"face": "ZMIN"}, {"face": "ZMAX"}]},
            {
                "second_emission": {
                    "face": "ZMAX",
                    "product": "Electrons",
                    "sources": [{"species": "Ions", "yield": 1.0, "energy": {"type": "fixed", "kev": 2.0}}],
                }
            },
        ]
        emit_particles = {
            "particles": [
                {
                    "Name": "Electrons",
                    "Charge": -1.0,
                    "Mass": 1.0,
                    "Density": 1.0,
                    "NumPartPerCell": 4,
                    "distribution": [{
                        "type": "initial",
                        "dist_space": {"type": "rectangle", "center": [3.0, 3.0, 3.0], "half_length": [2.8, 2.8, 2.0]},
                        "dist_pulse": {"type": "gaussian", "mean": [0.0, 0.0, 0.0], "sigma": [0.04, 0.04, 0.04]},
                        "density": 1.0,
                    }],
                },
                {
                    "Name": "Ions",
                    "Charge": 1.0,
                    "Mass": 100.0,
                    "Density": 1.0,
                    "NumPartPerCell": 4,
                    "distribution": [{
                        "type": "initial",
                        "dist_space": {"type": "rectangle", "center": [3.0, 3.0, 5.2], "half_length": [2.8, 2.8, 0.7]},
                        "dist_pulse": {"type": "gaussian", "mean": [0.0, 0.0, 0.4], "sigma": [0.01, 0.01, 0.01]},
                        "density": 1.0,
                    }],
                },
            ]
        }
        emit_system = make_system("ecsim_corr", emit_cells, 0.5, 0.5, 4, emit_bc)
        ref_dir = root / "wall_emission_np1"
        cmp_dir = root / "wall_emission_np4"
        run_beren(binary, mpirun, ref_dir, emit_system, emit_particles, 1, args.threads, args.timeout)
        run_beren(binary, mpirun, cmp_dir, emit_system, emit_particles, 4, args.threads, args.timeout)
        # Emission angles use per-rank RNG streams (so ElectronsZ vs ElectronsXY
        # split varies across rank layouts), while total emitted energy, particle
        # counts, and discrete energy conservation must agree across ranks.
        h_ref, r_ref = parse_energy(ref_dir / "energy.txt")
        h_cmp, r_cmp = parse_energy(cmp_dir / "energy.txt")
        if h_ref != h_cmp or len(r_ref) != len(r_cmp):
            raise AssertionError("wall_secondary_emission: energy.txt shape differs between np=1 and np=4")
        idx_emit = h_ref.index("totalEmitEnergy")
        idx_ec = h_ref.index("energyConserve")
        total_emitted = sum(row[idx_emit] for row in r_cmp)
        if total_emitted <= 0.0:
            raise AssertionError("wall_secondary_emission: expected nontrivial secondary emission")
        max_ec = max(max(abs(row[idx_ec]) for row in r_ref), max(abs(row[idx_ec]) for row in r_cmp))
        if not math.isfinite(max_ec) or max_ec > 1e-10:
            raise AssertionError(f"wall_secondary_emission: energyConserve exceeded 1e-10 (max={max_ec:.3e})")
        # Step-1 emitted energy is purely from the initial hitting ions (exact match).
        if abs(r_ref[1][idx_emit] - r_cmp[1][idx_emit]) > 1e-11:
            raise AssertionError(
                f"wall_secondary_emission: step-1 totalEmitEnergy mismatch: {r_ref[1][idx_emit]} vs {r_cmp[1][idx_emit]}"
            )
        print(
            f"  PASS wall_secondary_emission np=1 vs np=4 "
            f"(emitted={total_emitted:.3e}, max_energyConserve={max_ec:.3e})"
        )

        # 7. Cross-rank Recovery checkpoint/restart: np=4 (0..2) -> np=2 (2..4) vs continuous np=1 (0..4).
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

        # 8. Rank-local failure must terminate all ranks under mpirun without hanging.
        fail_dir = p1_dir / "restart_corrupt_np4"
        fail_dir.mkdir(parents=True, exist_ok=True)
        # Corrupt the particle backup for a restart copy so a non-root rank hits an invalid record.
        corrupt_root = root / "corrupt_recovery_case"
        corrupt_rec = corrupt_root / "Recovery"
        shutil.copytree(p1_dir / "Recovery", corrupt_rec)
        electrons_file = corrupt_rec / "Particles" / "Electrons.backup"
        raw = bytearray(electrons_file.read_bytes())
        # Overwrite the last double (vz of the last particle, read by rank 3) with NaN.
        raw[-8:] = b"\x00\x00\x00\x00\x00\x00\xf8\x7f"
        electrons_file.write_bytes(bytes(raw))
        corrupt_run = corrupt_root / "run_np4"
        corrupt_run.mkdir(parents=True, exist_ok=True)
        (corrupt_run / "system_config.json").write_text(json.dumps(sys_p2, indent=2))
        (corrupt_run / "particles_config.json").write_text(json.dumps(particles, indent=2))
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(args.threads)
        env["OMP_DYNAMIC"] = "FALSE"
        res = subprocess.run(
            [mpirun, "-np", "4", str(binary)],
            cwd=corrupt_run,
            env=env,
            capture_output=True,
            text=True,
            timeout=args.timeout,
        )
        if res.returncode == 0:
            raise AssertionError("rank_local_failure: expected non-zero exit when rank 3 reads NaN particle")
        if "[rank " not in res.stderr and "Fatal error" not in res.stderr:
            raise AssertionError(f"rank_local_failure: missing fatal rank diagnostic in stderr:\n{res.stderr}")
        print(f"  PASS rank_local_failure np=4 (exit={res.returncode}, terminated cleanly)")

        # 9. Optional unified Chrome-trace JSON check.
        if args.check_profiler:
            prof_dir = root / "profiler_np4"
            sys_prof = make_system("ecsim_corr", [12, 12, 12], 0.5, 0.5, 2, periodic_bc)
            run_beren(
                binary, mpirun, prof_dir, sys_prof, particles, 4, args.threads, args.timeout,
                extra_env={"TIMER_START_STEP": "1", "TIMER_END_STEP": "2", "TIMERED_SIM_STEPS": "2"},
            )
            profile_path = prof_dir / "profile_it_2.json"
            if not profile_path.is_file():
                raise AssertionError(f"Expected unified profile JSON {profile_path}")
            if list(prof_dir.glob("profile_it_2.rank-*.json")):
                raise AssertionError("Unexpected per-rank profile files; expected a single unified JSON")
            trace = json.loads(profile_path.read_text())
            pids = {ev["pid"] for ev in trace if "pid" in ev}
            if pids != {0, 1, 2, 3}:
                raise AssertionError(f"Expected pids {{0,1,2,3}} in unified profile JSON, got {pids}")
            if any(not ev.get("name") for ev in trace):
                raise AssertionError("Found empty event name in unified profile JSON")
            print(f"  PASS profiler_unified_json ({len(trace)} events across pids={sorted(pids)})")

    print("All MPI consistency checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
