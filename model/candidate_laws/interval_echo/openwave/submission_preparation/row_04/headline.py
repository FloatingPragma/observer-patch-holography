"""Run the frozen primary Row 4 reproduction offline and compare its saved result."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

import replay


HERE = Path(__file__).resolve().parent
RELEASE = replay.RELEASE / "headline.py"
DEFAULT_SOURCE = HERE.parents[1] / "reverse-engineering-reality"


def source_headline(source):
    inventory = replay.manifest((HERE / "PUBLIC_SOURCE.sha256").read_bytes())
    script = source / RELEASE
    if sha256(script.read_bytes()).hexdigest() != inventory[RELEASE]:
        raise ValueError("Expected the nominated author headline bytes")
    return script


def run(source):
    script = source_headline(source)
    completed = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(script), str(source)],
        check=True, capture_output=True,
    )
    actual = json.loads(completed.stdout)
    expected = json.loads((HERE / "PUBLIC_REPLAY.json").read_bytes())["headline"]
    if actual != expected:
        raise ArithmeticError("The source headline differs from the bound historical output")
    return actual


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path, default=DEFAULT_SOURCE, nargs="?")
    args = cli.parse_args()
    print(json.dumps(run(args.source.resolve()), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
