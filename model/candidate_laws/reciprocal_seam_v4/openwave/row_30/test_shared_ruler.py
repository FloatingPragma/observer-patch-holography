"""Check the short-branch curvature and separate exact recalibration exclusions."""

import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

DATA = json.loads(Path(__file__).with_name("waves.json").read_text(), parse_float=str)
iv = MPIntervalContext()
iv.dps = 40


def angle(x):
    """Principal angle from 1 − cos(angle)."""
    return 2 * iv.atan2(iv.sqrt(x), iv.sqrt(2 - x))


def source(f):
    g = iv.pi / 4
    d = iv.mpf(6 * f + 9) / 108
    w = iv.sqrt(g * g + (d / 2) ** 2)
    p = (g * iv.sin(w) / w) ** 2
    return p, p * (d / g) ** 2 / 2


def inside(x, lo, hi):
    assert iv.mpf(lo) < x and x < iv.mpf(hi)


def test_recorded_rulers():
    eps = iv.mpf(DATA["probability_sensitivity"])
    spread = iv.mpf([-1, 1]) * eps
    c2 = iv.mpf(DATA["neutral"]["transfer"]) + spread
    inside(c2, ".4999999989", ".5000000011")
    assert c2.a < 0.5 < c2.b
    nominal = []
    for row, f, required, offset in zip(
        DATA["charged"],
        (-1, 0),
        [(".5000185640", ".5000185665"), (".5001671160", ".5001671185")],
        [("-.00000092866", "-.00000092843"), ("-.000025067", "-.000025065")],
        strict=True,
    ):
        assert row["f"] == f
        # Independently decode the two-sweep return, ignoring precomputed intervals.
        z = row["records"][0]
        assert iv.mpf(z["pitch"]) == 0
        r = sum(iv.mpf(q) + spread for q in z["returns"][1])
        u = (5 * r - 1) / 2
        delta = iv.atan2(iv.sqrt(1 - u), iv.sqrt(u)) / 2
        p = iv.mpf(row["transfer"]) + spread
        p0, x0 = source(f)
        d0 = angle(x0)
        assert delta.a < d0 and d0 < delta.b and p.a < p0 and p0 < p.b
        # t/sin(t) increases, while c² sin(t)/p − t decreases in these intervals.
        assert c2 * iv.cos(delta) / p < 1
        for t in (delta.a, delta.b):
            inside(p * t / iv.sin(t), *required)
            inside(c2 * iv.sin(t) / p - t, *offset)
        inside(p0 * d0 / iv.sin(d0), *required)
        nominal.append((d0, iv.sin(d0) / p0))
    (d1, m1), (d2, m2) = nominal
    free_speed = (d2 - d1) / (m2 - m1)
    inside(free_speed, ".50024143", ".50024144")
    inside(free_speed * m1 - d1, ".000011146", ".000011147")


def test_repeated_interior_nonlinear():
    # Only the analytic repeated stencil is used here, at two unmeasured pitches.
    p1, d1 = source(-1)
    p2, d2 = source(0)
    inside(angle(2 * d1), ".03536841", ".03536843")
    inside(angle(2 * d2), ".10612103", ".10612105")
    x12, x21 = d1 + 2 * p1 * d2, d2 + 2 * p2 * d1
    inside(x12 - x21, "6.119e-11", "6.120e-11")
    inside(angle(x12) - angle(x21), "7.74e-10", "7.76e-10")
    # At two sweeps the relevant sum of three yes probabilities is
    # (1+2cos²(2ω))/5. The raw per-answer error budget already exceeds the split.
    r12, r21 = [(1 + 2 * iv.cos(2 * angle(x)) ** 2) / 5 for x in (x12, x21)]
    inside(r21 - r12, "1e-10", "3e-10")
