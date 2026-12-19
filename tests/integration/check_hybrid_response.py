"""One-cell transverse response of the experimental ECSIM-Corr corrector."""
import argparse
from pathlib import Path
import tempfile

import numpy as np

from hybrid_fms import configuration
from validate_physics import execute


def response(field, dt, passes):
    # Represent a transverse vector by x - i y. Cross with z acts as +i.
    # Each current response includes the half step h in Ampere's law.
    h = dt / 2
    a = field * h
    boris = h**2 / (1 + 1j * a)
    rotation = 1 / (1 - 1j * a / 100)
    ion = h**2 * rotation / 100
    drift = -1j * h / field
    factor = (boris - drift) / (1 + boris + ion)

    def advance(electric, velocity):
        midpoint = (electric - h * rotation * velocity) / (1 + drift + ion)
        trial = midpoint + factor**(passes + 1) * (electric - midpoint)
        mean = rotation * (velocity + h * trial / 100)
        return electric - 2 * (drift * trial + h * mean), 2 * mean - velocity

    # Linearization about zero flow with finite parallel kinetic energies.
    # Species energy rescalings differ from one at second order in amplitude.
    return abs(factor), np.column_stack([advance(1, 0), advance(0, 1)])


def measure(binary, directory, field, dt, passes, steps):
    amplitude = 1e-6
    system, particles = configuration(field, dt, passes, 1)
    system.update(NumCellsX=1, LastTimestep=steps, InitialFieldB=[],
                  InitialFieldE=[{"uniform_field": {"value": [amplitude, 0, 0]}}])
    for species in particles["particles"]:
        dist = species["distribution"][0]
        dist["dist_space"].update(center=[5] * 3, half_length=[5] * 3)
        dist["dist_pulse"]["sigma"] = [0, 0, 1]
    for output in system["diagnostics"]["outputs"]:
        if output["type"] == "probes":
            output["points"] = [[5, 5, 5]]
    execute(binary, directory, system, particles, 1, 30)
    rows = np.genfromtxt(directory / "Probes/probes.txt", names=True)
    if not np.array_equal(rows["Time"], np.arange(steps + 1)):
        raise ValueError(f"{directory}: missing probe data")
    return (rows["Enx"][1:] - 1j * rows["Eny"][1:]) / amplitude


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix="hybrid-response-"))
    print(f"Results in {root}", flush=True)
    for field, dt in ((0.2, 2), (0.2, 5), (0.2, 10), (0.2, 50), (1., 5), (1., 10), (1., 20)):
        for passes in range(3):
            factor, matrix = response(field, dt, passes)
            radius = max(abs(np.linalg.eigvals(matrix)))
            steps = 1
            if passes == 1:
                if field == 1:
                    steps = 20
                elif dt == 50:
                    steps = 3
            directory = root / f"{field}-{dt}-{passes}"
            actual = measure(binary, directory, field, dt, passes, steps)
            expected = np.array([np.linalg.matrix_power(matrix, n)[0, 0] for n in range(1, steps + 1)])
            error = max(abs(actual - expected) / abs(expected))
            print(f"B={field} dt={dt} passes={passes} iteration={factor:.6g} spectral_radius={radius:.7g} "
                  f"steps={steps} final_gain={abs(actual[-1]):.6g} max_relative_error={error:.3g}")
            # Seven significant probe digits plus finite-amplitude corrections.
            if not np.allclose(actual, expected, rtol=1e-5, atol=0):
                raise ValueError(f"{directory}: mismatch in linear response")


if __name__ == "__main__":
    main()
