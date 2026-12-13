"""Exact finite-width witnesses from the two recorded minus comparisons."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
PREV = HERE.parent / "row_13"
UNIT = 10**9
D = 2 * UNIT
ID = np.eye(12, dtype=object)


def effect(rates):
    """Integer real form, scaled by D, on the same six private inputs."""
    assert len(rates) == 36 and all(0 <= a <= UNIT for a in rates)
    real = np.diag([2 * a for a in rates[:6]]).astype(object)
    imag = np.zeros_like(real)
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        base = rates[i] + rates[j]
        real[i, j] = real[j, i] = 2 * rates[6 + 2 * k] - base
        imag[i, j] = base - 2 * rates[7 + 2 * k]
        imag[j, i] = -imag[i, j]
    return np.block([[real, -imag], [imag, real]])


def positive(a):
    """Sylvester's criterion with fraction-free elimination."""
    np.testing.assert_array_equal(a, a.T)
    prev = 1
    while len(a):
        pivot = a[0, 0]
        if pivot <= 0:
            return False
        a = a[1:, 1:] * pivot - a[1:, :1] * a[:1, 1:]
        assert not np.any(a % prev)
        a = a // prev
        prev = pivot
    return True


def check(x, y, c):
    # x,y scaled by D, c in thousandths. Subtract 20 ppm of I.
    assert 0 < c <= 190
    assert positive((30_000 - 16) * (D // 10**6) * ID - x)
    return positive((1000 * y - c * x) * D - (1000 - c) * (x @ x) - (D**2 // 50) * ID)


def test_packet_width():
    raw = (PREV / "whole_release.json").read_bytes()
    one = json.loads(raw)
    two = json.loads((PREV / "double_port.json").read_bytes())
    high = json.loads((HERE / "clock_alias.json").read_bytes())
    assert sha256(raw).hexdigest() == two["source_sha256"]
    for k in ("holders", "priorities", "layers", "manifest", "unit"):
        assert one[k] == two[k] == high[k]
    assert one["unit"] == UNIT and one["phase"] == two["phase"] == high["angle"] == 1.82
    for name, c, width in (
        ("unfiltered", 190, 902),
        ("filtered", 20, 283),
        ("fourth", 15, 245),
        ("high", 60, 494),
    ):
        plus = high["control"]["real"] if name == "high" else one[name]
        x, y = D * ID - effect(plus), effect(two[name])
        assert check(x, y, c)
        # Force closure on six dimensions by replacing Y with X squared.
        assert not check(x, (x @ x) // D, c)
        t = Fraction(width, 2000)
        assert (t - t**3 / 6 + t**5 / 120) ** 2 < Fraction(c, 1000)
