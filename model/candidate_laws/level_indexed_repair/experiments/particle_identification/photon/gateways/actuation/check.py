"""Exact single-contact forecasts, using the public rational pulse enclosure."""

from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
port = runpy.run_path(str(HERE.parent / "check.py"))


def main():
    matrices, _ = port["columns"](
        port["literal"]("screen.py", "FACES"), port["literal"]("ports.py", "LEAN")
    )
    assert matrices[0][7, 1] == 1 and matrices[1].get((7, 1), 0) == 0
    bands = {
        (0, 1): ("0.0454049937", "0.0454049938"),
        (0, -1): ("0.0736864270", "0.0736864271"),
        (1, 1): ("0.0008611322", "0.0008611323"),
        (1, -1): ("0.0008611322", "0.0008611323"),
    }
    for (command, sign), (lower, upper) in bands.items():
        a, b = port["transition"](matrices, ((command, sign),), 1, 7)
        lo, hi = sorted((a * a, b * b))
        assert a * b > 0 and F(lower) < lo <= hi < F(upper)
    # With no command the input and detected modes are orthogonal. The
    # exact null generator has identity exponential for either pulse sign.
    assert port["transition"](matrices, (), 1, 7) == (0, 0)
    print(
        "Four signed quarter-pulse population forecasts enclosed; no-pulse reference zero."
    )


if __name__ == "__main__":
    main()
