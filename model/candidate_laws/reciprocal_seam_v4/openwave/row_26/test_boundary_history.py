"""Exact minimality, held terminal records and a stationarity control."""

from itertools import combinations
import json

import numpy as np
from sympy import Matrix

from . import boundary_history as h
from .history_check import compare

DATA = json.loads(h.OUT.read_bytes())


def test_exact_recovery_and_earlier_obstruction():
    n, xy, c = h.calibration()
    assert n.row_join(c[:, :7]).rank() == 8
    k, w = h.decode()
    menu = c[:, [h.TIMES.index(t) for t in h.STOPS]]
    assert n * k - menu * w == xy
    assert min(w) > 0 and max(sum(w[:, j]) for j in range(2)) < 12
    assert min(k) > 2
    # Every earlier gain increases. So do the first two regional derivatives.
    direction = h.earlier()
    assert min(direction[:, :17]) > 92
    assert direction[17] < -31000
    assert direction[18] > 365000 and direction[19] > 521
    hits = np.array(DATA["cases"]["reference"]["forward"]) / DATA["scale"]
    assert (3 * hits.min() - 1) / 2 > 0.007


def test_six_stops_never_suffice_by_38():
    # Every six gain columns together with normalization and the smallest
    # regional response have a nonzero minor on the first eight probes.
    n, xy, c = h.calibration()
    full = Matrix.hstack(c, n, xy * h.REGIONS[:, 0])
    p = 2147483647
    assert p**2 < 2**63
    residues = np.array(
        [[int((x * 8 * 4**38) % p) for x in row] for row in full[:8, :].tolist()],
        dtype=np.int64,
    )
    choices = [(*s, 18, 19) for s in combinations(range(len(h.TIMES)), 6)]
    assert len(choices) == 18564
    m = residues.T[np.array(choices)]
    i = np.arange(len(m))
    for _ in range(8):
        j = m[:, :, 0].argmax(axis=1)
        m[i, 0], m[i, j] = m[i, j].copy(), m[i, 0].copy()
        assert np.all(m[:, 0, 0] > 0)
        # Products lie in [0,p²), so the signed difference fits in int64.
        m = (m[:, :1, :1] * m[:, 1:, 1:] - m[:, 1:, :1] * m[:, :1, 1:]) % p


def test_held_receivers_and_regions():
    compare(h.read(), DATA, ("forward", "reverse", "contrast", "odd", "slopes"))
    v = h.v
    prior = json.loads(v.r.OUT.read_bytes())
    p = v.s.o.patch.prepare()[0]
    hist0 = np.array(prior["cases"]["reference"]["channels"]) / prior["scale"]
    for name, trial in DATA["cases"].items():
        assert trial["forward"] == trial["reverse"]
        # Recompute every channel from the rounded boundary-only observations.
        hits = np.array(trial["forward"]) / DATA["scale"]
        contrast, odd = h.predict(hits)
        row = prior["cases"][name]
        hist = np.array(row["channels"]) / prior["scale"]
        assert np.max(abs(hist[:, :6] - (1 - odd[:, None]) / 6)) < 2e-9
        assert np.max(abs(hist[:, 6:] - odd[:, None] / 3)) < 2e-9
        # One conversion for both lottery gains, all regions and directions.
        step = (
            contrast - np.array(DATA["cases"]["reference"]["contrast"]) / DATA["scale"]
        )
        da = 12 * p * np.array(h.REGIONS, float).T @ step / 190
        assert np.max(abs(da + np.array(trial["slopes"]) / DATA["scale"])) < 2e-9
        dh = v.r.tickets() @ (v.r.entropy(hist) - v.r.entropy(hist0)) / 190
        if name != "reference":
            assert max(dh + da) < -1e-6
    # A complex test ray in the reverse direction, at the last stop.
    (r, _, _), a, _ = v.mixtures()
    out = v.output((r, a @ r @ a.conj().T), 4, 0, v.HELD, stop=38)
    expected = DATA["cases"]["reference"]["reverse"][-1] / DATA["scale"]
    assert abs(np.vdot(v.HELD, out @ v.HELD) - expected) < 1e-10


def test_nonstationary_control():
    states, _ = h.v.s.inputs()
    trial = states["same_triples"]
    actual = h.v.r.channels(trial)
    assert np.max(abs(actual - h.v.r.channels(states["reference"]))) < 1e-12
    _, predicted = h.predict(h.hits(trial, False))
    assert np.max(abs(predicted - actual[:, 6:].sum(axis=1))) > 0.014


def test_gain_signs_on_the_calibrated_reference():
    # Use the reference root bracket from test_patch_charge, enclosing exp(-x)
    # by alternating sums. The three unnormalized weights are 10,8e^-x,8e^-y.
    from math import factorial
    from sympy import Rational as R

    s, r, e = R(".5500725326"), R(".3779644730"), R("1e-10")
    assert 7 * r**2 < 1 < 7 * (r + e) ** 2

    def term(x, n):
        assert 0 < x < 1
        return 8 * sum((-x) ** j / factorial(j) for j in range(n + 1))

    lo = (10, term((s + e) * (1 - r), 11), term((s + e) * (1 + r + e), 11))
    hi = (10, term(s * (1 - r - e), 12), term(s * (1 + r), 12))
    x, y, z = [k / sum(hi) for k in lo]
    X, Y, Z = [k / sum(lo) for k in hi]
    a, A = r * (y - Z), (r + e) * (Y - z)
    b, B = x / 4 - A, X / 4 - a
    c, C = (y + z - 4 * B) / 3, (Y + Z - 4 * b) / 3
    # Multiplication by (8+6i)/25 and the probe basis F_scaled=-4F.
    lo = [b / 4, -(8 * A - 6 * c) / 200, -(6 * A + 8 * C) / 200]
    hi = [B / 4, -(8 * a - 6 * C) / 200, -(6 * a + 8 * c) / 200]
    gains = h.calibration()[2]
    for j in range(gains.cols):
        assert sum(min(lo[i] * gains[i, j], hi[i] * gains[i, j]) for i in range(3)) > R(
            ".007"
        )
