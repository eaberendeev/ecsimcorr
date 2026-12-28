"""Join per-rank Chrome traces from one batch, preserving each rank's local clock."""

import argparse
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("traces", type=Path, nargs="+")
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    if any(path.resolve() == args.output.resolve() for path in args.traces):
        parser.error("Output must differ from every input")
    with args.output.open("w") as out:
        out.write("[")
        separator = ""
        for path in args.traces:
            for event in json.loads(path.read_text()):
                out.write(separator)
                json.dump(event, out, separators=(",", ":"))
                separator = ",\n"
        out.write("]\n")


if __name__ == "__main__":
    main()
