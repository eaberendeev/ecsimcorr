"""Compare ECSIM-Corr step times for two builds on the same runner."""

import argparse
import math
import os
from pathlib import Path
import re
import shutil
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory


GENERATOR = Path(__file__).resolve().parents[2] / "configs/perf/generic_config.py"
CELLS = ("16", "16", "16")
THREADS = "2"
STEPS = 15
REPEATS = 3
WORKLOADS = {"sparse": "2", "dense": "64"}
STEP_TIME = re.compile(r"Step wall time: (\S+) s")


def measure(binary, config, run_dir, env):
    shutil.copytree(config, run_dir)
    result = subprocess.run(
        [binary], cwd=run_dir, env=env, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, text=True,
    )
    if result.returncode:
        raise SystemExit(f"{run_dir.name} exited with {result.returncode}\n{result.stdout}")

    times = [float(value) for value in STEP_TIME.findall(result.stdout)]
    if len(times) != STEPS or any(not math.isfinite(value) or value <= 0 for value in times):
        raise SystemExit(
            f"{run_dir.name} did not report {STEPS} valid step times\n{result.stdout}"
        )
    return median(times[1:])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    binaries = {"Base": args.base.resolve(), "PR": args.candidate.resolve()}
    env = dict(os.environ, OMP_NUM_THREADS=THREADS, OMP_DYNAMIC="FALSE",
               OMP_PLACES="cores", OMP_PROC_BIND="close")

    print("### CPU performance comparison (ECSIM-Corr)")
    print(f"\n{' × '.join(CELLS)} cells, {THREADS} OpenMP threads. "
          f"Median of {REPEATS} runs, using steps 2–{STEPS} in each run.\n")
    print("| Workload | Particles per cell per species | Base (ms/step) | PR (ms/step) | Change |")
    print("| --- | ---: | ---: | ---: | ---: |")

    with TemporaryDirectory(prefix="beren-perf-") as directory:
        root = Path(directory)
        for workload, ppc in WORKLOADS.items():
            config = root / workload
            config.mkdir()
            subprocess.run(
                [sys.executable, GENERATOR, "-type", workload, "-scheme", "ecsim_corr",
                 "-machine", "desktop", "-cells", *CELLS, "-ppc", ppc,
                 "-steps", str(STEPS), "-threads", THREADS],
                cwd=config, check=True, stdout=subprocess.DEVNULL,
            )
            samples = {name: [] for name in binaries}
            for repeat in range(REPEATS):
                # Alternate execution order to reduce systematic warm-up effects.
                order = binaries if repeat % 2 == 0 else reversed(binaries)
                for name in order:
                    run_dir = root / f"{workload}-{name}-{repeat + 1}"
                    samples[name].append(measure(binaries[name], config, run_dir, env))
            base_time = median(samples["Base"])
            pr_time = median(samples["PR"])
            change = 100 * (pr_time / base_time - 1)
            print(f"| {workload} | {ppc} | {1000 * base_time:.2f} | "
                  f"{1000 * pr_time:.2f} | {change:+.1f}% |")

    print("\nPositive change means more time per step. Timing has no pass/fail threshold.")


if __name__ == "__main__":
    main()
