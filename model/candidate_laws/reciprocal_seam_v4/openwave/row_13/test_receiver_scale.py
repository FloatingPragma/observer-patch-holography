"""Calibrate signed CL loss using the receiver's own orientation and odd rates."""

from math import asin, pi, sqrt
import json
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from . import free_pair_gap as lines, matched_receiver as m

RECORD = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
UNIT = RECORD["unit"]
G = pi / 4


def blank(reverse=False):
    # At this isolated replica the internal cut is +3 on CL and -1 on LC.
    labels = (5, 1) if reverse else (1, 5)
    sec = Sector([(0, 1)], dict(enumerate(labels)), (-1 if reverse else 3,))
    assert sec.words == (labels, labels[::-1])
    a, b = sec.evolve(1)
    return abs(b) ** 2, abs(a - b) ** 2 / 2


def test_signed_calibration():
    b, u = blank()
    c, v = blank(True)
    assert abs(b - c) < 1e-14 and abs(u + v - 1) < 1e-14
    assert abs(u - 0.523567260) < 5e-10
    lam = (2 * u - 1) / b
    assert abs(lam - 0.094314040) < 5e-10
    h = sqrt(1 + (lam / 2) ** 2)
    g = asin(h * sqrt(b)) / h
    assert abs(g - G) < 1e-14 and abs(g * lam / 8 - 1 / 108) < 1e-14
    # The same two calibration rates also permit a larger sweep angle.
    alias = pi / h - g
    assert abs(np.sin(alias * h) ** 2 / h**2 - b) < 1e-14
    assert (
        abs(np.array(RECORD["blank"]) / UNIT - [0, b, 4 * b * (1 - b * h * h)]).max()
        < 6e-10
    )
    # Unread orientation at the odd test would imply zero detuning.
    assert abs(4 * b * (1 - b) - RECORD["blank"][2] / UNIT) > 0.0022


def extrema(a):
    mean = (a[0] + a[1]) / 2
    width = np.linalg.norm(a[[0, 2, 3]] - mean)
    return mean - width, mean + width


def test_transfers():
    b, u = blank()
    lam = (2 * u - 1) / b
    # Orientation and sign costs use the same calibration on both inventories.
    e, f = 2e-5, 1e-6
    change = (2 + abs(lam)) * f / (b - f)
    err = G * ((2 + abs(lam)) * e + change) + 1e-7 * 1.1
    assert change < 4.3e-6 and err < 0.000037
    sign_err = 4 * (4 * G * e + 2e-7)
    assert sign_err < 0.000253
    for side, path in [("N", lines.N_PHASE), ("P", lines.P_PHASE)]:
        raw = json.loads(path.read_bytes())
        data, y = lines.lines(side, raw)
        g = m.c.Positive(data)
        x = y.reshape(-1, 2) @ m.s.probes()
        for active in m.s.LAYERS[:2]:
            x = g.layer(active) @ x
        # Assemble the two outgoing orientation amplitudes without the
        # receiver apparatus matrix. The guide keeps its own colour.
        eligible = np.all(data[0][:, -2:] == [5, 1], axis=1)
        z = x * np.repeat(eligible, 5)[:, None]
        moved = g.gates[8][0] @ z
        observed = {}
        for mode, t in [("whole", pi / 2), ("plus", pi / 16), ("minus", -pi / 16)]:
            alpha = 1j * np.exp(-1j * t) * np.sin(t)
            cl, lc = x - alpha * z, alpha * moved
            p = m.prob(lc)
            odd = m.prob(cl - lc) / 2
            work = G * (lam * p + 1 - 2 * odd)
            assert abs(m.prob(cl) + p - 1).max() < 1e-11
            # Compare the new receiver analysis with two independent readings.
            ref = RECORD[side][mode]
            p0, p1, p2 = np.array(ref["receiver"]) / UNIT
            assert abs(p - p0).max() < 1e-9
            k = RECORD["blank"][2] / (2 * RECORD["blank"][1]) - 1
            gain = (1 / 27) / (1 - k - 2 * RECORD["blank"][1] / UNIT)
            old = gain * (p0 + p2 - 2 * k * p1 - 2 * RECORD["blank"][1] / UNIT)
            assert abs(work - old).max() < 2e-6
            pre, post = np.array(ref["visits"][0]) / UNIT
            delta = post - pre
            assert abs(work - delta[0] - 2 * G * sum(delta[1:])).max() < 3e-9
            observed[mode] = (p, odd, work)
        a, h, plus = observed["plus"]
        c, j, minus = observed["minus"]
        assert abs(a - c).max() < 1e-15
        assert RECORD[side]["plus"]["split"] == RECORD[side]["minus"]["split"]
        assert abs(minus - plus - 2 * G * (h - j)).max() < 1e-14
        assert extrema(minus - plus)[0] - sign_err > (0.0135 if side == "N" else 0.0007)
        assert extrema(observed["whole"][2])[0] - 4 * err > (
            0.1075 if side == "N" else 0.0851
        )
        assert extrema(minus)[0] - 4 * err > (0.0109 if side == "N" else 0.0074)
        if side == "N":
            assert extrema(plus)[1] + 4 * err < -0.0024
        else:
            assert plus[0] + err < -0.0036 and plus[1] - err > 0.0071
        expected = (
            [0.005727573, 0.503547311, 0.489970847]
            if side == "N"
            else [0.007425010, 0.502682355, 0.487768937]
        )
        np.testing.assert_allclose([a[0], h[0], j[0]], expected, rtol=0, atol=6e-10)
