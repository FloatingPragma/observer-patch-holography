"""Independent discrete reconstruction and controls on measured preparations."""

from itertools import product
import json
from math import cos, sin

from . import cap_profile as p
from ...runner import check


def test_replay():
    check(json.loads(json.dumps(p.run())), json.loads(p.OUT.read_bytes()))


def test_held_middle_by_chords():
    report = p.run()
    # Direct chord interpolation instead of differentiating a secant.
    grid = [[float(a + (b - a) * j / 8) for j in range(9)] for a, b in p.WINDOWS]
    for trial in (report["full"], report["conditional"]):
        u, v, w = trial["slopes"]
        error = report["slope_error"]
        for a, b, c in product(*grid):
            weight = (cos(b) - cos(c)) / (cos(a) - cos(c))
            top = (
                weight * (u + error) * sin(a) + (1 - weight) * (w + error) * sin(c)
            ) / sin(b)
            assert top < trial["predicted_middle_below"] < v - error - 0.0006
        lo, hi = report["ordinary_middle_scaled"]
        assert trial["inner_lower"] - hi > 0.010 and trial["outer_upper"] - lo < -0.010


def test_both_signs_and_an_actual_positive_control():
    # A signed measure at kernel breakpoints attains exactly the readings.
    _, rows = p.source()
    report = p.run()
    rival = report["equal_triplet_control"]
    radii = rival["angles"]
    x = [0.0] + [1 - cos(a) for a in radii]
    for expected, signals in (
        (True, [float(sum(row["slopes"]) / 3) for row in rows]),
        (False, report["full"]["slopes"]),
        (False, report["conditional"]["slopes"]),
    ):
        y = [0.0] + [s * sin(a) for s, a in zip(signals, radii, strict=True)]
        slopes = [0.0] + [(y[i + 1] - y[i]) / (x[i + 1] - x[i]) for i in range(3)]
        sources = [slopes[i + 1] - slopes[i] for i in range(3)]
        assert (min(sources) > 0) == expected
        if expected:
            check(slopes[1:], rival["secants"])
        else:
            assert sources[2] < -0.0351
        for j in range(1, 4):
            assert (
                abs(
                    sum(
                        w * max(x[j] - t, 0)
                        for w, t in zip(sources, x[:3], strict=True)
                    )
                    - y[j]
                )
                < 1e-14
            )
