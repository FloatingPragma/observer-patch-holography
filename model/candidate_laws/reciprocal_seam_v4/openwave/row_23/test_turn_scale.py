"""Check the inverse using independent two-order matrices and both parked clocks."""

import json
from math import pi

import numpy as np
from scipy.linalg import expm

from . import turn_scale as t

DATA = json.loads(t.OUT.read_bytes())
ROWS = DATA["rows"]


def test_contact_and_replay():
    replay = t.read()
    swap = np.array([[0, 1], [1, 0]])
    for k, frequencies in replay.pop("rows").items():
        np.testing.assert_allclose(frequencies, ROWS[k], atol=40, rtol=0)
        d = int(k)
        price = np.diag([0, d / 108]) - pi / 4 * swap
        rate = np.asarray(ROWS[k], float) / t.UNIT
        for i, scale in enumerate((1, 1 + pi / np.hypot(pi / 4, 3 / 216))):
            u = expm(-1j * scale * price)
            for j in (0, 1):
                v = u[:, j]
                p = abs(v[1 - j]) ** 2
                x = (-1) ** j * np.vdot(v, swap @ v).real
                np.testing.assert_allclose(
                    rate[0] * np.array([p, x]),
                    rate[1 + 2 * i : 3 + 2 * i],
                    atol=1.1e-12,
                    rtol=0,
                )
    assert replay == {k: v for k, v in DATA.items() if k != "rows"}
    assert ROWS["-3"][1:3] == ROWS["-3"][3:]
    assert ROWS["5"][3] - ROWS["5"][1] > 2e-5 * t.UNIT


def test_unfold_and_forecast():
    result = t.infer({k: ROWS[k] for k in ("-3", "5")})
    a, b = result["fold3"], result["fold5"]
    assert 0.000217 < b[0] - a[1] < b[1] - a[0] < 0.000219
    for key, low, truth, high in (
        ("ratio", 0.01178923, 1 / (27 * pi), 0.01178928),
        ("coarse", 0.783, pi / 4, 0.788),
        ("g", 0.78539810, pi / 4, 0.78539822),
        ("chi", 0.009259239, 1 / 108, 0.009259280),
    ):
        x, y = result[key]
        assert low < x < truth < y < high
    lo, hi = result["held"]
    m, p, _, bad, _ = np.asarray(ROWS["-27"]) / t.UNIT
    assert 0.4972877 < lo < p / m < hi < 0.4972881
    assert bad - hi * m > 0.000037
    # A different pair with the same positive branch need not give either target.
    g, r = 0.72, 0.010
    alt = {}
    for d in (-3, 5):
        h = np.sqrt(1 + (r * d / 2) ** 2)
        flip = 0.2 * (np.sin(g * h) / h) ** 2
        alt[str(d)] = np.rint(np.array([0.2, flip, flip * d * r]) * t.UNIT)
    other = t.infer(alt)
    assert other["g"][0] < g < other["g"][1]
    assert other["chi"][0] < g * r < other["chi"][1]


def test_parked_phase_from_active_contact():
    src = t.t.s.OUT.read_bytes()
    assert t.t.sha256(src).hexdigest() == DATA["scale_probe_sha256"]
    parked = json.loads(src)
    lo, hi = t.infer(ROWS)["chi"]
    factor = 4 * 32 * np.array([9, 1])
    prediction = np.exp(-1j * factor * ((lo + hi) / 2))
    assert max(factor) * (hi - lo) / 2 + 4 * np.sqrt(2) * t.EPS < 0.000024
    for key in ("base", "quadratic"):
        v = (
            np.array(parked["trials"][key]["parked"][-1]).reshape(2, 2, 2, 2)
            / parked["unit"]
        )
        both = v[:, :, 0, 0] + v[:, :, 1, 1] - v[:, :, 0, 1] - v[:, :, 1, 0]
        actual = both[:, 0] + 1j * both[:, 1]
        err = abs(actual - prediction)
        if key == "base":
            assert max(err) < 1e-8
        else:
            assert min(err) > 0.5
