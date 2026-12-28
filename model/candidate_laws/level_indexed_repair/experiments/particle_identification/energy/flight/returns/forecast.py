"""Bound two-impulse power from station 2603's independently paid quadratures."""

from fractions import Fraction as F
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
GAIN = 2**23 - 1
SINGLE_POWER = F(1)


def reset_power(drives):
    """A reset removes all pair terms and retains the separately scored pulses."""
    if not isinstance(drives, int) or drives < 0:
        raise ValueError("Expected a nonnegative number of identical drives.")
    return drives * SINGLE_POWER


def bands():
    """Closed rational outer bounds on 2 + 2 Re A(4d), for d = 1, 2, 3."""
    remote = runpy.run_path(str(HERE.parents[2] / "families/lines/offsets/read.py"))[
        "remote"
    ]
    with gzip.open(HERE.parent / "quadratures.json.gz", "rt") as stream:
        pages = json.load(stream)["readerPages"]
    observed = [
        tuple(remote(pages[key][field]) for field in ("cosine", "sine"))
        for key in ("short/locked4", "detour/locked4")
    ]
    assert observed[0] == observed[1] == (7423474, -3906502)
    x, y = [
        (F(2 * code - 1, 2 * GAIN), F(2 * code + 1, 2 * GAIN)) for code in observed[0]
    ]
    assert x[0] > -y[0] > -y[1] > 0
    # With X=exp(4iE), E[X]=z, the two displayed coordinates enclose z.
    # For independent identical draws X,Y, |X^k-Y^k| <= k |X-Y|, hence
    # Var(X^k) <= k² Var(X). Cauchy-Schwarz gives
    # |E[X^(k+1)] - z E[X^k]| <= k Var(X). Telescoping with |z| <= 1
    # bounds |E[X^d] - z^d| by d(d-1)/2 times Var(X).
    variance_bound = 1 - x[0] ** 2 - y[1] ** 2
    assert 0 < variance_bound < F(208, 10**9)
    # On this box the real parts of z, z² and z³ are coordinatewise
    # nondecreasing: x>0, y<0 and x²>y². Their extrema are at corners.
    corners = [(a, a * a - b * b, a**3 - 3 * a * b * b) for a, b in product(x, y)]
    result = {}
    for d, values in enumerate(zip(*corners), 1):
        error = d * (d - 1) // 2 * variance_bound
        result[d] = (2 + 2 * (min(values) - error), 2 + 2 * (max(values) + error))
    return result


if __name__ == "__main__":
    bounds = bands()
    assert 0 == reset_power(0) < reset_power(1) == SINGLE_POWER < reset_power(2)
    assert reset_power(2) < bounds[3][0] < bounds[3][1] < F(5, 2)
    assert F(5, 2) < bounds[2][0] < bounds[2][1] < F(13, 4)
    assert F(13, 4) < bounds[1][0] < bounds[1][1] < 4
    for gap, interval in bounds.items():
        print(gap, *(f"{float(v):.9f}" for v in interval))
