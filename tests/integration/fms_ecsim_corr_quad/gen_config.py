#!/usr/bin/env python3
"""Fast magnetosonic wave with ecsim_corr, quadratic point predictor, no corrector pass.

The case and its parameters are in tests/integration/wave_cases/fms_kinetic.py.
"""

import json
import math
import sys
from pathlib import Path

# The integration runner executes a copy of this file from the project root.
_root = next(path for path in Path(__file__).resolve().parents if (path / "srcBeren").is_dir())
sys.path.insert(0, str(_root / "tests" / "integration" / "wave_cases"))
import fms_kinetic  # noqa: E402

NumProcs = 2
DirName = "Res_FMS_ecsim_corr_quad"

system_config, particles_config = fms_kinetic.configuration("ecsim_corr")
system_config["CorrectorPasses"] = 0
system_config["QuadraticPointPredictor"] = True


def generate_config():
    for filename, config in (("system_config.json", system_config), ("particles_config.json", particles_config)):
        with open(filename, "w", encoding="utf-8") as stream:
            json.dump(config, stream, indent=2)
    wp = math.sqrt(4 * math.pi * system_config["n0"] * 4.80320427e-10 ** 2 / 9.10938356e-28)
    with open("phys.par", "w", encoding="utf-8") as stream:
        stream.write(f"w_p = {wp}\n1/w_p = {1 / wp}\n")
    return DirName


if __name__ == "__main__":
    generate_config()
