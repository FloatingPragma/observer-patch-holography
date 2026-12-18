"""Reproduce the fixed Collider repetitions. Keep the arms separate from observer data."""

import argparse
import json
from pathlib import Path
import subprocess

from . import registration

HERE = Path(__file__).parent
RECEIPT = HERE / "collider.json"


def run(root):
    p = subprocess.run(
        ["node", str(HERE / "collider.mjs"), str(root)],
        input=json.dumps(registration.experiment()), text=True, capture_output=True,
    )
    if p.returncode:
        raise RuntimeError(p.stderr[-2000:])
    return json.loads(p.stdout)


def render(result):
    """JSON with a row per distribution or history. Keep ten decimal places at most."""
    def lines(x, indent):
        if isinstance(x, float):
            return json.dumps(round(x, 10) or 0)
        if isinstance(x, (list, dict)):
            more = indent + "  "
            if isinstance(x, list):
                entries = [lines(y, more) for y in x]
                if all(isinstance(y, (int, float)) for y in x):
                    return "[" + ", ".join(entries) + "]"
                left, right = "[", "]"
            else:
                entries = [json.dumps(k) + ": " + lines(v, more) for k, v in x.items()]
                left, right = "{", "}"
            return left + "\n" + more + (",\n" + more).join(entries) + "\n" + indent + right
        return json.dumps(x)
    return lines(result, "") + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = render(run(args.collider))
    if args.write:
        RECEIPT.write_text(output, encoding="utf-8", newline="\n")
    # A probability of one may arrive as 1 or round to 1.0 in render.
    elif json.loads(output) != json.loads(RECEIPT.read_bytes()):
        raise ValueError("Collider replay differs. Compare with the independent release.")


if __name__ == "__main__":
    main()
