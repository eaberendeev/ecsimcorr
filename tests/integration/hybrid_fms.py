"""Periodic fast magnetosonic wave with guiding-center electrons and kinetic ions."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from run_integration import parse_energy_file
from validate_physics import execute, validate_run
from wave_cases import fms_check, fms_kinetic


def configuration(field, dt, passes, transverse):
    system, particles = fms_kinetic.configuration("ecsim_corr")
    # Keep physical end times fixed when scanning dt for each guide.
    duration = {0.2: 30700, 1.: 6700, 2.: 3400}[field]
    if duration % dt:
        raise ValueError("dt must divide the run duration")
    system.update(DriftKinetic=["Electrons"], CorrectorPasses=passes, Dt=dt,
                  LastTimestep=duration // dt, NumCellsY=transverse, NumCellsZ=transverse)
    system["ExternalFieldB"][0]["uniform_field"]["value"][2] = field
    system["InitialFieldB"][0]["cosine_field"]["amplitude"][2] = field * fms_kinetic.Amplitude
    for species in particles["particles"]:
        space = species["distribution"][0]["dist_space"]
        for key in ("center", "half_length"):
            space[key][1:] = [0.5 * system["Dy"] * transverse, 0.5 * system["Dz"] * transverse]
    outputs = system["diagnostics"]["outputs"]
    system["diagnostics"]["outputs"] = [o for o in outputs if o["type"] != "console_summary"]
    system["diagnostics"]["outputs"].append({"type": "charge_continuity", "interval": 1})
    for output in system["diagnostics"]["outputs"]:
        output["interval"] = 1
    return system, particles


def field_growth(directory):
    # A growing electric mode can drain the ions even at exact total balance.
    rows, error = parse_energy_file(str(directory))
    if error or not rows:
        raise ValueError(error or "missing energy history")
    return {"last_step": int(rows[-1]["Step"]),
            "peak_E_energy_over_initial_wave": max(r["energyFieldE"] for r in rows) / rows[0]["energyFieldB"],
            "min_ion_energy_fraction": min(r["Ions"] for r in rows) / rows[0]["Ions"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--field", type=float, choices=(0.2, 1., 2.), default=1.)
    parser.add_argument("--dt", type=int, default=10)
    parser.add_argument("--passes", type=int, default=1)
    parser.add_argument("--transverse", type=int, choices=(1, 4), default=1)
    parser.add_argument("--full-orbit", action="store_true", help="Control with two kinetic species")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    if args.dt <= 0 or args.passes < 0 or args.threads <= 0:
        parser.error("Use positive dt and threads and nonnegative passes")
    system, particles = configuration(args.field, args.dt, args.passes, args.transverse)
    if args.full_orbit:
        del system["DriftKinetic"]
    directory = Path(tempfile.mkdtemp(prefix="hybrid-fms-")) / "run"
    print(f"Results in {directory}", flush=True)
    try:
        execute(args.binary.resolve(strict=True), directory, system, particles, args.threads, 1800)
    except subprocess.CalledProcessError as error:
        if (directory / "energy.txt").is_file():
            print(json.dumps(field_growth(directory), indent=2))
        raise SystemExit((directory / "stdout.log").read_text()[-500:]) from error
    checks = validate_run(directory, system, particles, fms_check.BALANCE_TOLERANCE)
    wave = fms_check.analyse(directory)
    if isinstance(wave, str):
        raise SystemExit(wave)
    growth = field_growth(directory)
    wave["passed"] = (wave["passed"] and wave["periods"] >= 2
                      and growth["peak_E_energy_over_initial_wave"] < 1)
    print(json.dumps({**checks, **wave, **growth}, indent=2))
    if not wave["passed"]:
        raise SystemExit("Failed frequency, energy, field growth or duration check")


if __name__ == "__main__":
    main()
