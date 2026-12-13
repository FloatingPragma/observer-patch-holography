import cmath
from fractions import Fraction as Q
import json
from math import acos, cos, sqrt

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.strain.hands import (
    read as m,
)


def test_timing():
    data = m.run()
    assert data == json.loads((m.HERE / "readings.json").read_bytes())
    for k in ("blank_zero", "linear_offset"):

        def increment(pair):
            z = [complex(2 * x - 1, 2 * y - 1) for x, y in pair]
            return z[1] / z[0]

        a, b = map(increment, data[k])
        assert abs(cmath.phase(b / a) - 1 / 27) < 7e-10
    assert data["controls"]["balanced"]["relative_price"] == "0"


def test_cancel_only_the_elapsed_factor():
    w = sqrt(5)
    a = acos(2 / 3)
    energy = 2166 * a / w
    eps = 1e-6
    for k, t, b in ((0, 1, 0), (0, 0, 1), (-0.5, 0.7, 0.123)):

        def measures(u):
            h = 1 + t * u
            _, gap = m.hands([[-1, 1], [-1, -3]], h * (1 + b * u) / 108, 0.003)
            return 2 * cos(a * h * (1 + k * u)), gap

        r, g = measures(eps)
        s, f = measures(-eps)
        corrected = (3249 / 5 * (r - s) + energy * 108 * (g - f)) / (2 * eps)
        assert abs(corrected - energy * (b - k)) < 6


def test_both_clock_challenges():
    data = json.loads((m.HERE / "readings.json").read_bytes())
    blank, short, full = data["trials"]
    assert short["overlap"] == "3" and blank["overlap"] == full["overlap"] == "0"
    assert len(full["exchanges"]) == 14
    assert Q(full["gaps"][1]) - Q(blank["gaps"][1]) == -4
    # A common energy renormalization cannot be detected in their ratio.
    assert all(Q(x["gaps"][0]) == -1 for x in (blank, short, full))
