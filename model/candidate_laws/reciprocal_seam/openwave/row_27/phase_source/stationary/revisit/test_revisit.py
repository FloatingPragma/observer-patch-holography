"""Independent scalar inversion, arrival and calibration checks on stored readings."""

from cmath import exp, phase
import json
from math import acos, sin
from pathlib import Path

HERE = Path(__file__).resolve().parent
D = json.loads((HERE / "readings.json").read_text())
CTRL = D["records"]["(8, 16)"]
UNIT = D["scale"]
W = acos(2 / 3)


def test_single_and_double():
    for k in ("(8,)", "(16,)"):
        ref, hidden, matched = D["records"][k]["weak"]["bins"]
        assert all(abs(x - y) <= 2 for u, v in zip(ref, hidden) for x, y in zip(u, v))
        assert max(abs(x - y) for x, y in zip(ref[0], matched[0])) > 1e-6 * UNIT
    for name, first in (("weak", (18, 19)), ("turn", (10, 11))):
        ref, hidden, _ = CTRL[name]["bins"]
        assert (
            tuple(
                next(i for i, (x, y) in enumerate(zip(u, v)) if abs(x - y) > 3)
                for u, v in zip(ref, hidden)
            )
            == first
        )
        # A translated copy with a shifted first nonzero sample fails.
        for x, y in zip(ref, hidden):

            def onset(z):
                return next(i for i, a in enumerate(z) if abs(a) > 3)

            assert onset(x) == onset(y)


def test_passive_inference():
    prior = json.loads(
        (
            HERE.parents[3] / "row_26/vacuum_release/resonant/modular/readings.json"
        ).read_text()
    )
    assert prior["run"]["manifest_sha256"] == D["run"]["manifest_sha256"]
    assert abs(prior["ports"]["pilot_bins"][0] / UNIT - D["pilot"][0][8]) < 1e-10
    # Eliminate the two unknown currents from face 5 alone.
    g, h = D["pilot"]
    u, v = g[8] / 18, g[16] / 18
    a = exp(-D["loss"]).real
    assert 0 < a**16 < a < 1 and 2 * u > v
    ref, hidden, matched = CTRL["weak"]["bins"]
    for order, row in enumerate([hidden, matched], 1):
        x, y = [
            [(j - i) / UNIT for i, j in zip(one, two)] for one, two in zip(ref, row)
        ]
        j = x[16] / g[8]
        k = (x[24] - j * g[16]) / g[8]
        first = 2 * j / u
        second = -4 * k / (2 * u - v) - first
        b = (a * first - second) / (16 * (a - a**16))
        c = first - 16 * b
        check = prior["rows"][D["order"][order]]
        assert abs(52 - 2.5 * (b + c) - check["energy"]) < 2e-8
        for t in range(49):
            forecast = (j * h[t - 8] if t >= 8 else 0) + (
                k * h[t - 16] if t >= 16 else 0
            )
            assert abs(y[t] - forecast) < 3e-13
        if order == 1:
            # Forgetting the outgoing displacement makes the hidden term zero.
            assert abs(first) < 1e-10 and abs(second) > 0.0004
            assert abs(k) > 1e-6


def test_phase_and_sine():
    for key in ("weak", "turn"):
        bank = CTRL[key]["bins"]
        for i in (1, 2):
            for p in (0, 1):

                def fourier(y):
                    return sum(val * exp(-1j * t * W) for t, val in enumerate(y))

                ref = fourier(bank[0][p])
                assert abs(ref) > UNIT
                arg = phase(fourier(bank[i][p]) / ref)
                assert abs(arg - CTRL[key]["phase"][i][p]) < 2e-13
    # One complete turn cannot be substituted for the tangent.
    p = D["pilot"][0][8]
    c, b = D["edge_x"][1]
    y = p * (c * sin(p / 18) + 4 * b * sin(4 * p / 18)) / 2
    ref, hidden, _ = CTRL["turn"]["bins"]
    assert abs(y - (hidden[0][16] - ref[0][16]) / UNIT) < 2e-13
    assert abs(y) > 4e-10
