"""Compare short mirror trajectories against serial runs using recovery output."""
import argparse
import json
import math
from pathlib import Path
import tempfile

from hybrid_mirror import mirror
from validate_physics import component_errors, execute, state_arrays, validate_run


def fixed_state(values, mass, system):
    """Project onto the prescribed quadratic Yee guide of hybrid_mirror.mirror."""
    def sample(function, position, axis, offset):
        cell = position / system["D" + axis.lower()] - offset
        center = math.floor(cell + 0.5)
        d = cell - center
        phase = math.tau / system["NumCells" + axis]
        w0 = 0.5 * (0.5 - d) ** 2
        w1 = 0.75 - d * d
        w2 = 0.5 * (0.5 + d) ** 2
        return (w0 * function(phase * (center - 1 + offset))
                + w1 * function(phase * (center + offset))
                + w2 * function(phase * (center + 1 + offset)))

    result = []
    for i in range(0, len(values), 6):
        x, y, z, vx, vy, vz = values[i:i + 6]
        # The two cosine modes factor into products. Interpolate each
        # factor at the stagger of its face before normalizing B.
        bx = 20 * sample(math.sin, x, "X", 0) * sample(math.sin, z, "Z", 0.5)
        bz = 100 + 20 * sample(math.cos, x, "X", 0.5) * sample(math.cos, z, "Z", 0)
        strength = math.hypot(bx, bz)
        u = (vx * bx + vz * bz) / strength
        transverse = (vx * bz - vz * bx) / strength
        mu = mass * (vy**2 + transverse**2) / (2 * strength)
        result.extend((x, y, z, u, mu))
    return result


def compare(root, binary, reference, threads, fixed):
    system, particles = mirror(6)
    system["diagnostics"]["outputs"].append({"type": "recovery", "interval": system["LastTimestep"]})
    if fixed:
        system["DriftKinetic"] = True
        particles["particles"][1]["Mass"] = 2.
    masses = {sp["Name"]: sp["Mass"] for sp in particles["particles"]}

    def run(label, executable, count):
        directory = root / label
        execute(executable, directory, system, particles, count, 180)
        report = validate_run(directory, system, particles, 1e-8)
        arrays = state_arrays(directory, particles)
        for name, mass in masses.items():
            item = arrays[name]
            if item["shape"][0] != report["counts"][name]:
                raise ValueError(f"{name}: incomplete recovery")
            if fixed:
                item["values"] = fixed_state(item["values"], mass, system)
                item["components"] = 5
        return arrays

    serial = run("serial", reference, 1)
    parallel = run("parallel", binary, threads)
    errors = {}
    for name, item in parallel.items():
        if item["shape"] != serial[name]["shape"]:
            raise ValueError(f"{name}: recovery shapes differ")
        errors[name] = component_errors(item["values"], serial[name]["values"], item["components"])
        if max(errors[name]) > 1e-10:
            raise ValueError(f"{name}: absolute state error exceeds 1e-10, {errors[name]}")
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--fixed-reference", type=Path, help="Older binary for the prescribed guide only")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    if args.threads < 2:
        parser.error("Use at least two threads for the parallel run")
    binary = args.binary.resolve(strict=True)
    reference = (args.fixed_reference or binary).resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix="mirror-state-"))
    print(f"Results in {root}", flush=True)
    for label, executable in (("fixed", reference), ("hybrid", binary)):
        directory = root / label
        directory.mkdir()
        errors = compare(directory, binary, executable, args.threads, label == "fixed")
        print(json.dumps({label: errors}, indent=2), flush=True)


if __name__ == "__main__":
    main()
