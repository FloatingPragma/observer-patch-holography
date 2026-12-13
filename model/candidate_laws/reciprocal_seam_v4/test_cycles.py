"""Independently enclose six changes of terminal means by interval arithmetic."""

import json
from itertools import permutations
from math import prod
from pathlib import Path

from mpmath import iv


def _phase(r):
    return iv.mpc(iv.cos(r), -iv.sin(r))


def _flight(launch, t):
    # A acts on y,z. B then acts on x,y while z still pays 2t per count.
    # Remove the common field phase. x, y, z denote observers 0, 16, 12.
    g = iv.pi / 4
    w = iv.sqrt(g**2 + t**2)
    c, s = iv.cos(w), iv.sin(w) / w
    phase = _phase(g + t)
    u = phase * iv.mpc(c, t * s)
    v = phase * iv.mpc(0, g * s)
    r = phase * iv.mpc(c, -t * s)
    x, y, z = launch
    y, z = u * y + v * z, v * y + r * z
    return ((x + 1j * y) / (1 + 1j), (y + 1j * x) / (1 + 1j), _phase(2 * t) * z)


def _read(launch):
    x, y, z = launch
    a, b, c = (iv.mpc(v.real, -v.imag) for v in launch)
    joint = a * z + b * x + c * y
    return (
        (a * x).real,
        (b * y).real,
        1 - (a * x + b * z + c * y).real,
        1 - (a * y + b * x + c * z).real,
        joint.imag,
        joint.real,
    )


def _determinant(rows):
    # Use an explicit expansion so there are no numerical pivot decisions.
    total = iv.mpf(0)
    for p in permutations(range(6)):
        inversions = sum(b < a for i, a in enumerate(p) for b in p[i + 1 :])
        total += (-1) ** inversions * prod(rows[i][j] for i, j in enumerate(p))
    return total


def test_independent_cycle_probes():
    trials = json.loads(Path(__file__).with_name("readings.json").read_bytes())[
        "cycles"
    ]
    launches = {
        "x": (1, 0, 0),
        "x+y": (1, 1, 0),
        "x+iy": (1, 1j, 0),
        "x+iz": (1, 0, 1j),
        "y+z": (0, 1, 1),
        "y+iz": (0, 1, 1j),
    }
    assert [r["tag"] for r in trials] == [2, 5]
    for record in trials:
        t = iv.mpf(0 if record["tag"] == 2 else 1) / 27
        rows = []
        for trial in record["trials"]:
            v = launches[trial["launch"]]
            norm = iv.sqrt(sum(abs(a) ** 2 for a in v))
            launch = tuple(iv.mpc(a.real, a.imag) / norm for a in v)
            before = _read(launch)
            after = _read(_flight(launch, t))
            for key, values in (("before", before), ("after", after)):
                for a, b in zip(values, trial[key], strict=True):
                    assert abs(a - b) < 1e-12
            rows.append([b - a for a, b in zip(before, after, strict=True)])
        det = _determinant(rows)
        if record["tag"] == 5:
            assert 0.0001565653 < det < 0.0001565654
            assert 0.00835 < record["singular_values"][-1] < 0.00836
        else:
            assert 0 in det
            assert record["singular_values"][-2] < 1e-13


def test_complete_cycle_reference():
    # Compare with the interval formula including the common electric phase.
    receipt = json.loads(Path(__file__).with_name("readings.json").read_bytes())
    rec = receipt["cycle_reference"]
    t = iv.mpf(1) / 27

    def signs(v):
        end = _flight(v, t)
        z = _phase(iv.mpf(10) / 108) * sum(
            iv.mpc(a.real, -a.imag) * b for a, b in zip(v, end, strict=True)
        )
        return z.real, z.imag

    points = [signs([iv.mpc(i == j) for i in range(3)]) for j in range(3)]
    (r, u), (s, v), (h, w) = points
    determinant = (s - r) * (w - u) - (v - u) * (h - r)
    assert 0.03596906 < determinant < 0.03596907
    # Recover the two prices relative to the first sharp launch.
    exchange = 3 * iv.pi / 2
    field = iv.mpf(4) / 9
    beta = (exchange * (w - u) - field * (v - u)) / determinant
    gamma = (field * (s - r) - exchange * (h - r)) / determinant
    alpha = iv.mpf(5) / 18 + exchange - beta * r - gamma * u
    for a, b in zip((alpha, beta, gamma), rec["coefficients"], strict=True):
        assert abs(a - b) < 1e-10
    for j, test in enumerate(rec["comparisons"]):
        launch = [iv.mpc(1), iv.mpc(1 - j, j), iv.mpc(0)]
        real, imag = signs([a / iv.sqrt(2) for a in launch])
        price = alpha + beta * real + gamma * imag
        for row in test["readings"]:
            assert abs(price - row["predicted"]) < 1e-10
        assert abs(price - test["readings"][0]["separate"]) > 1
