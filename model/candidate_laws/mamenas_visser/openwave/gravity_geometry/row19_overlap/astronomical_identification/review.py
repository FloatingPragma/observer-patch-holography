"""Verify the local product experiment, the astronomical receipts and the finite implications."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "Lean/lean-toolchain").is_file())


def receipt(name, data, write):
    # Counting records remain exact integers. Derived values use cross-platform precision.
    normalized = json.loads(
        json.dumps(data, allow_nan=False),
        parse_float=lambda x: float(f"{float(x):.10g}"),
    )
    target = HERE / name
    if write:
        target.write_text(
            json.dumps(normalized, separators=(",", ":"), allow_nan=False) + "\n"
        )
    else:
        assert json.loads(target.read_bytes()) == normalized, name


def lean(file):
    root = ROOT / "Lean"
    libraries = [
        root / ".lake/build/lib/lean",
        *sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean")),
    ]
    env = {**os.environ, "LEAN_PATH": os.pathsep.join(str(p) for p in libraries)}
    subprocess.run(
        ["lean", "+" + (root / "lean-toolchain").read_text().strip(), "-j1", str(file)],
        cwd=root,
        check=True,
        env=env,
    )
    print("Lean verified", Path(file).name, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--lean-only", action="store_true")
    if not cli.parse_args().lean_only:
        for f in (
            "copies.py",
            "mark_control.py",
            "galaxies.py",
            "radial.py",
            "lens_stack.py",
            "audit.py",
        ):
            subprocess.run([sys.executable, "-B", str(HERE / f)], check=True)
    lean(HERE / "Composition.lean")
