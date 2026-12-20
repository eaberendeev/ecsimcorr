"""Interleave resident CUDA variants with identical inputs in one Slurm allocation."""

import argparse
import csv
import json
import os
from pathlib import Path
import re
from statistics import median
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "configs" / "perf"))
from generic_config import TYPES, make_config


STEP = re.compile(r"^\[(\d+)\] Step wall time: (\S+) s$", re.MULTILINE)


def run(binary, directory, system, particles, environment, warmup):
    directory.mkdir()
    for name, config in (("system_config.json", system), ("particles_config.json", particles)):
        (directory / name).write_text(json.dumps(config))
    with (directory / "run.log").open("w") as log:
        subprocess.run([binary], cwd=directory, env=environment, stdout=log, stderr=subprocess.STDOUT, check=True)
    samples = [float(seconds) for step, seconds in STEP.findall((directory / "beren3d.log").read_text())
               if int(step) > warmup]
    if len(samples) != system["LastTimestep"] - warmup:
        raise ValueError(f"{directory}: incomplete step timings")
    (directory / "steps.json").write_text(json.dumps(samples))
    return median(samples)


def parse_flags(flags):
    return dict(item.split("=", 1) for item in flags.split(",")) if flags != "-" else {}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--baseline-tolerance", type=float, default=1e-10)
    parser.add_argument("--baseline-flags", default="-", help="comma-separated baseline environment assignments")
    workload = parser.add_mutually_exclusive_group(required=True)
    workload.add_argument("--workload", choices=TYPES)
    workload.add_argument("--config-dir", type=Path, help="directory with the system and particle JSON configurations")
    parser.add_argument("--cells", type=int, nargs=3)
    parser.add_argument("--ppc", type=int)
    parser.add_argument("--passes", type=int)
    parser.add_argument("--steps", type=int, default=10)
    parser.add_argument("--warmup", type=int, default=2)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--variant", action="append", nargs=3, metavar=("NAME", "TOLERANCE", "FLAGS"), required=True,
                        help="Candidate name, response tolerance, and comma-separated environment assignments (or -)")
    args = parser.parse_args()
    if not 0 <= args.warmup < args.steps or args.repeats < 1:
        parser.error("require 0 <= warmup < steps and repeats >= 1")

    environment = {name: value for name, value in os.environ.items() if not name.startswith("BEREN_CUDA_")}
    environment.update(BEREN_ECSIM_RESIDENT="1", BEREN_ECSIM_CUDA="0",
                       OMP_NUM_THREADS=os.environ.get("SLURM_CPUS_PER_TASK", "8"),
                       OMP_PROC_BIND="close", OMP_PLACES="cores")
    if args.config_dir is not None:
        if args.cells is not None or args.ppc is not None:
            parser.error("--cells and --ppc apply only to generated workloads")
        system = json.loads((args.config_dir / "system_config.json").read_text())
        particles = json.loads((args.config_dir / "particles_config.json").read_text())
        if system.get("Scheme") != "ecsim_corr" or system.get("StartTimeStep", 0) != 0:
            parser.error("--config-dir requires ECSIM-Corr starting at step zero")
        system.update(LastTimestep=args.steps, VerboseStep=True)
        workload_name = args.config_dir.name
    else:
        if args.cells is None:
            parser.error("--workload requires --cells")
        system, particles = make_config(args.workload, "ecsim_corr", args.cells, args.ppc, args.steps, False, False, False)
        workload_name = args.workload
    if args.passes is not None:
        system["CorrectorPasses"] = args.passes
    baseline = args.baseline.resolve()
    baseline_config = dict(system, ResponseSolverTolerance=args.baseline_tolerance)
    baseline_environment = environment | parse_flags(args.baseline_flags)
    candidates = [(name, args.candidate.resolve(), float(tolerance), parse_flags(flags))
                  for name, tolerance, flags in args.variant]
    if len({"baseline", *(entry[0] for entry in candidates)}) != len(candidates) + 1:
        parser.error("variant names must be distinct and exclude baseline")

    args.output.mkdir(parents=True)
    results = {entry[0]: [] for entry in candidates}
    with (args.output / "samples.tsv").open("w") as report:
        writer = csv.writer(report, delimiter="\t")
        writer.writerow(("repeat", "variant", "median_ms", "baseline_ms", "speedup"))
        for repeat in range(args.repeats):
            # Bracket each candidate with a baseline on this shared device.
            order = candidates if repeat % 2 == 0 else candidates[::-1]
            last_baseline = run(baseline, args.output / f"{repeat}-baseline-0",
                                baseline_config, particles, baseline_environment, args.warmup)
            for index, (name, binary, tolerance, flags) in enumerate(order, 1):
                config = dict(system, ResponseSolverTolerance=tolerance)
                sample = run(binary, args.output / f"{repeat}-{name}", config, particles,
                             environment | flags, args.warmup)
                next_baseline = run(baseline, args.output / f"{repeat}-baseline-{index}",
                                    baseline_config, particles, baseline_environment, args.warmup)
                reference = median((last_baseline, next_baseline))
                writer.writerow((repeat, name, 1000 * sample, 1000 * reference, reference / sample))
                report.flush()
                results[name].append((sample, reference))
                last_baseline = next_baseline

    print("workload\tvariant\tmedian_ms\tbaseline_ms\tspeedup")
    for name, *_ in candidates:
        samples = results[name]
        print(f"{workload_name}\t{name}\t{1e3 * median(s for s, _ in samples):.3f}\t"
              f"{1e3 * median(b for _, b in samples):.3f}\t{median(b / s for s, b in samples):.3f}", flush=True)


if __name__ == "__main__":
    main()
