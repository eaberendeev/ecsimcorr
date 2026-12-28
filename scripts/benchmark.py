"""Measure steady step times for one or two Release executables on the same input."""
import argparse
import hashlib
import math
import os
from pathlib import Path
import platform
import re
import statistics
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def measure(binary, inputs, threads, steps):
    with tempfile.TemporaryDirectory() as directory:
        for name, data in inputs.items():
            (Path(directory) / name).write_bytes(data)
        env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_PLACES="cores",
                   OMP_PROC_BIND="true", OMP_DYNAMIC="false")
        run = subprocess.run([binary], cwd=directory, env=env, stdout=subprocess.PIPE,
                             text=True, check=True)
        times = [float(t) for t in re.findall(r"Step wall time:\s*(\S+) s", run.stdout)]
        if len(times) != steps or not all(math.isfinite(t) and t > 0 for t in times):
            raise SystemExit(f"Expected {steps} positive step times, got {times}")
        return statistics.median(times[1:])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", nargs="?", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--steps", type=int, default=9)
    parser.add_argument("--scheme", default="ecsim_corr")
    parser.add_argument("--type", default="dense")
    parser.add_argument("--cells", nargs=3, type=int, default=[8, 8, 8])
    parser.add_argument("--ppc", type=int, default=32)
    args = parser.parse_args()
    if min(args.threads, args.repeats, args.ppc, *args.cells) < 1 or args.steps < 2:
        parser.error("Use positive sizes and at least two steps")
    binaries = [p.resolve(strict=True) for p in (args.baseline, args.candidate) if p]
    with tempfile.TemporaryDirectory() as directory:
        subprocess.run([sys.executable, ROOT / "configs/perf/generic_config.py",
                        "-type", args.type, "-scheme", args.scheme, "-cells", *map(str, args.cells),
                        "-ppc", str(args.ppc), "-steps", str(args.steps), "-threads", str(args.threads)],
                       check=True, cwd=directory)
        inputs = {p.name: p.read_bytes() for p in Path(directory).iterdir() if p.is_file()}
    print(platform.platform(), "input SHA256", hashlib.sha256(b"".join(
        inputs[key] for key in sorted(inputs))).hexdigest())
    results = [[] for _ in binaries]
    for repeat in range(args.repeats):
        order = list(range(len(binaries)))
        if repeat % 2:
            order.reverse()
        for i in order:
            results[i].append(measure(binaries[i], inputs, args.threads, args.steps))
    for binary, times in zip(binaries, results):
        print(binary, hashlib.sha256(binary.read_bytes()).hexdigest())
        print(f"median {statistics.median(times)*1000:.3f} ms/step, runs (ms)",
              [round(t*1000, 3) for t in times])
    if args.candidate:
        print(f"Time change {100*(statistics.median(results[1])/statistics.median(results[0])-1):+.2f}%")


if __name__ == "__main__":
    main()
