"""Six single-seam interventions on the two-clock settlement."""

from pathlib import Path
import sys

import numpy as np

from ..one_write import mirror

s = mirror.s
HERE = Path(__file__).parent
BASE = "L3-1663001"
CASES = {
    "a6": (7, 0, 64, 15),
    "a8": (9, 0, 64, 16),
    "b109": (110, 1279, 1276, 119),
    "b110": (111, 1279, 1276, 121),
    "b15": (16, 1279, 1278, 25),
    "a101": (102, 0, 64, 110),
}


def arms():
    return {f"{BASE}-{k}": (1663001, [list(v[:3])]) for k, v in CASES.items()}


def pin():
    return dict(
        collider=s.run.booking.KERNEL,
        kernel=s.run.KERNEL_HASH,
        plan=s.digest(HERE / "PLAN.md"),
        baseline=s.digest(HERE.parent / "clock_past/fresh/view/manifest.json"),
        numpy=np.__version__,
    )


if __name__ == "__main__":
    s.repeat.generate(
        Path(sys.argv[1]), Path(sys.argv[2]), arms(), pin(), task=mirror.one
    )
