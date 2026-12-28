"""Certify finite-error port bounds from the calibrated-arm overlap bounds."""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import runpy


def sqrt_bounds(value, scale=10**12):
    n = isqrt((value.numerator * scale**2) // value.denominator)
    low, high = F(n, scale), F(n + 1, scale)
    assert low**2 <= value < high**2
    return low, high


def off_port_lower(d, e, b):
    """d is the lower bound on forward leakage; e and b are upper bounds."""
    assert all(0 <= value <= 1 for value in (d, e, b))
    good, _ = sqrt_bounds(d * (1 - b))
    _, bad = sqrt_bounds((1 - d) * e)
    return max(F(0), good - bad) ** 2


def main():
    # All installed generators send uniform -> 12*aux and aux -> -uniform
    # with uniform the unnormalized all-ones vector on the physical ports.
    parent = runpy.run_path(str(Path(__file__).resolve().parents[1] / "check.py"))
    faces = parent["literal"]("screen.py", "FACES")
    numbering = parent["literal"]("ports.py", "LEAN")
    matrices, _ = parent["columns"](faces, numbering)
    assert len(matrices) == 12
    for matrix in matrices:
        assert [sum(matrix.get((j, i), 0) for i in range(12)) for j in range(13)] == [
            *([0] * 12),
            12,
        ]
        assert [matrix.get((j, 12), 0) for j in range(13)] == [*([-1] * 12), 0]
    arms = parent["recorded_arms"](tuple(numbering.index(i) for i in faces[0]))
    assert all(len(issues) == len(receipts) == 3 for issues, receipts in arms)
    # Published outward-rounded lower endpoints in ../frames.py.
    bounds = (F(34826, 10**6), F(174103, 10**6))
    for d, calibration, expected in (
        (bounds[0], F(1, 1000), F(2416, 100000)),
        (bounds[1], F(1, 1000), F(15078, 100000)),
        (bounds[0], F(11, 100), F(2102, 100000)),
        (bounds[1], F(11, 100), F(13315, 100000)),
    ):
        bound = off_port_lower(d, F(1, 1000), calibration)
        assert expected < bound < expected + F(1, 100000)
    # A rank-one analyzer can attain the reverse triangle bound. In the
    # (r,s) plane choose l=(4/5,3/5) and preferred port (12/13,5/13).
    d, e = F(9, 25), F(25, 169)
    off = 1 - (F(4, 5) * F(12, 13) + F(3, 5) * F(5, 13)) ** 2
    assert off == F(256, 4225)
    assert 0 <= off - off_port_lower(d, e, e) < F(1, 10**11)
    # If a terminal device always announces port zero then right self-return
    # is perfect but every complement standard fails and the bound vanishes.
    assert off_port_lower(bounds[0], F(0), F(1)) == 0
    print(
        "Verified off-port probability floors (percent): 2.416, 15.078, 2.102, 13.315."
    )
    print(
        "The always-zero competitor passes right self-return and fails complement calibration."
    )


if __name__ == "__main__":
    main()
