"""Small periodic mirror with drift-kinetic electrons and full-orbit ions."""
import argparse
import json
from pathlib import Path
import runpy
import tempfile

from validate_physics import ROOT, execute, validate_run


def mirror(steps):
    make_config = runpy.run_path(str(ROOT / "configs/perf/generic_config.py"))["make_config"]
    system, particles = make_config("dense", "ecsim_corr", (16, 4, 16), 8, steps, False, False, False)
    system.update(DriftKinetic=["Electrons"], Dt=1., CorrectorPasses=1, ExternalFieldB=[
        {"uniform_field": {"value": [0, 0, 100]}},
        {"cosine_field": {"amplitude": [-10, 0, 10], "mode": [1, 0, 1]}},
        {"cosine_field": {"amplitude": [10, 0, 10], "mode": [1, 0, -1]}},
    ])
    system["diagnostics"]["outputs"] = [
        {"type": "energy_balance", "interval": 1},
        {"type": "charge_continuity", "interval": 1},
    ]
    for species in particles["particles"]:
        species["distribution"][0]["sampling"] = "halton_quiet"
    return system, particles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--steps", type=int, default=40)
    args = parser.parse_args()
    if args.threads < 1 or args.steps < 2:
        parser.error("Use positive threads and at least two steps")
    system, particles = mirror(args.steps)
    directory = Path(tempfile.mkdtemp(prefix="hybrid-mirror-")) / "run"
    print(f"Results in {directory}", flush=True)
    execute(args.binary.resolve(strict=True), directory, system, particles, args.threads, 600)
    print(json.dumps(validate_run(directory, system, particles, 1e-8), indent=2))


if __name__ == "__main__":
    main()
