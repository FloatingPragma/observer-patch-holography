"""Bound variation without identifying the final lines or fitting their weights."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import acos
from pathlib import Path

import numpy as np
import pytest

from . import folded_gain as f

REC = json.loads(f.OUT.read_bytes())
RAW = Path(f.m.__file__).with_suffix(".json").read_bytes()
EPS = F(1, 10**9)


def test_replay_and_threshold_clock():
    assert sha256(RAW).hexdigest() == REC["matched_return_sha256"]
    replay = f.read()
    for key in ("N_to_P", "P_to_N"):
        assert np.max(abs(np.array(replay.pop(key)) - REC[key])) <= 2
    assert replay == {key: REC[key] for key in replay}
    ref = json.loads(Path(f.m.c.h.m.__file__).with_suffix(".json").read_bytes())
    assert ref["holders"] == REC["holders"] and ref["sweeps"][:2] == [0, 1]
    a, b, c, d = np.array(ref["ports"]["terminal_L"][:2]).T / ref["unit"]
    z = ((a - b) + 1j * (d - c)) / 2
    beat = abs(np.angle(z[1] / z[0]))
    assert min(abs(z)) > 0.00729
    assert 2 * np.arcsin(np.sqrt(2) * 1e-6 / 0.00729) < 0.00039
    assert acos(1 - 1 / 14000) < 0.01196 < beat - 0.00039
    assert beat + 0.00039 < 0.72273 < acos(0.75)


def test_random_delay_law():
    # Compare integer coefficients of every Fourier monomial exactly.
    w = list(range(1, 257)) + list(range(256, 0, -1))
    r = [sum(a * b for a, b in zip(w[n:], w)) for n in range(514)]
    d = [7000 * (r[abs(k - 1)] + r[k + 1]) - 13999 * r[k] for k in range(513)]
    d = [d[0], *(2 * x for x in d[1:])]
    assert min(d) > 0 and sum(d) == sum(w) ** 2 == REC["delay_denominator"]
    assert d == f.delays().tolist()
    # Artificial lines, one invisible to the low band and one inside.
    for angle in (0, 0.005, 0.012, 0.013, 0.3, 1.1, np.pi):
        v = np.dot(np.cos(angle * np.arange(len(d))), d) / sum(d)
        assert v <= (angle < acos(1 - 1 / 14000)) + 1e-14
        if angle == 0.005:
            assert v > 0.5


@pytest.mark.parametrize("key", ["N_to_P", "P_to_N"])
def test_raw_forecast_and_variation(key):
    rows = [[F(x, REC["unit"]) for x in row] for row in REC[key]]
    (b, s, random), (a, h, k), (u, v, _) = rows
    book, active, _ = json.loads(RAW)["reports"]["first"]
    prediction = F(active, book)
    # Check prediction for both delayed rates. Half-strength on a positive
    # bystander fails even with its own separately calibrated opening.
    for x, y in zip(rows[0], rows[1], strict=True):
        assert abs(prediction * x - y) < F(2, 10**12)
    miss = v - s * u / b
    err = EPS * (1 + (s + u + EPS + s * u / b) / (b - EPS))
    assert abs(miss) - err > F(5, 10**5)
    assert abs((2 * k - a) / (2 * random - b) - prediction) < F(1, 10**6)
    # Worst favourable corners for a monotone change of either sign.
    upper = 2 * ((a + EPS) * (s + EPS) - (b - EPS) * (h - EPS))
    lower = 2 * ((a - EPS) * (s - EPS) - (b + EPS) * (h + EPS))
    weak = 2 * random - b - 3 * EPS
    high = F(7, 4) * (b - EPS) - 2 * (s + EPS)
    assert high > F(31, 1000)
    assert F(7, 4) * (a - EPS) - 2 * (h + EPS) > 0
    assert 2 * k - a - 3 * EPS > F(128, 10**7)
    result = max(upper, -lower) / (weak * high)
    # Replace the random delay by the earlier independent equal-ray
    # calibration. One sweep suffices for this wider angular margin.
    old = json.loads(Path(f.m.c.h.clock.__file__).with_suffix(".json").read_bytes())
    ports = np.array(old[key[0]]["trials"][0]["reports"])[:, :, 2] / old["unit"]
    z = (ports[:, :, 0] - ports[:, :, 1]) @ [1, 1j]
    assert min(abs(z[:2])) > 0.0026
    e = np.sqrt(2) * 1e-6
    assert abs(np.angle(z[1] / z[0])) + 2 * np.arcsin(e / 0.0026) < 0.0025
    short = float(max(upper, -lower) / high) / (abs(z[0]) - e) ** 2
    assert short < (0.00092 if key == "N_to_P" else 0.00025)
    if key == "N_to_P":
        assert weak > F(256, 10**7) and result < F(247, 10**6)
        assert 2 * ((u + EPS) * (s + EPS) - (v - EPS) * (b - EPS)) < -F(27, 10**6)
    else:
        assert weak > F(476, 10**7) and result < F(278, 10**6)
        assert 2 * k - a - 3 * EPS > F(238, 10**7)
        assert 2 * ((u - EPS) * (s - EPS) - (v + EPS) * (b + EPS)) > F(85, 10**7)


def test_both_arms_without_eigenphase_shortcut():
    g = f.m.s.Guide()
    apply, gates = f.m.visits(g)
    _, q, (_, low) = f.m.c.inputs(False)
    for label, phase, key in [(4, q, "N_to_P"), (5, low, "P_to_N")]:
        src, held = f.m.c.sweep(g, label)
        dest = np.repeat(g.data[0][:, 9] == 9 - label, 5)
        x = np.zeros(len(src), complex)
        x[src], _ = f.m.c.line(held, phase)
        for gate, readings in zip(gates, REC[key], strict=True):
            early, late = apply(apply(x, gate)), apply(apply(x), gate)
            rate = np.linalg.norm((early + late)[dest]) ** 2 / 4
            assert abs(rate - readings[1] / REC["unit"]) < 1e-12
