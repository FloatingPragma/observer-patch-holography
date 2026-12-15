"""Check the measured memory against separate charge clocks and a price control."""

import json

import numpy as np
from scipy.optimize import brentq

from . import join_memory as m

DATA = json.loads(m.OUT.read_bytes())
PILOTS = {a["field"]: m.read(a)[0] for a in DATA["pilot"]}
CLOCKS = {a["field"]: a for a in json.loads(m.j.v.GAPS.read_bytes())["panels"]}
G = np.pi / 4


def test_level_four_and_delays():
    data = m.report()
    layers = m.j.m.visits(m.j.m.waves.wiring(False))
    assert [[e for e in layer if e in (5, 6)] for layer in layers] == [[6], [5]]
    for arm in ("active", "pilot"):
        for orig, calc in zip(DATA[arm], data.pop(arm), strict=True):
            for k, v in orig.items():
                assert abs(np.array(v) - calc[k]).max() <= 1
            f = orig["field"]
            sector = m.sector(f)
            assert len(sector.words) == 10
            assert sector.owners == tuple(sorted([1941, 1949, 1951, 1950, 1938]))
            order = 3 if arm == "active" else 2
            h0 = (
                np.array(orig["delays"][0])
                @ (m.X.conj() ** order)
                / (len(m.X) * m.SCALE)
            )
            assert abs(np.diag(h0)).min() > 0.062
            r, targets, _ = m.read(orig)
            assert abs(r[0] - np.eye(2)).max() < 2e-11
            for i in (4, 5):
                pred = m.predict(r[:4], m.DELAYS[i])
                assert abs(pred - r[i]).max() < 1e-9
            for pitch, take in zip(m.HOLD, targets, strict=True):
                assert abs(np.exp(7j * pitch) * pred - take).max() < 1e-9
            _, second, pole = m.memory(r)
            assert abs(second[0, 0]) > 0.35
            assert abs(pole) < 0.71
            for pitch in (0, *m.HOLD):
                u = m.response(r, pitch)
                np.testing.assert_allclose(u.conj().T @ u, np.eye(2), rtol=0, atol=1e-9)
    assert data == {k: v for k, v in DATA.items() if k not in ("active", "pilot")}


def clock(f):
    row = CLOCKS[f]
    lo, hi = row["reading"]["clock_gap"]
    assert hi - lo < 1.1e-10
    gap = (hi + lo) / 2
    s = np.sign(0.5 - row["local"][1]) * np.sqrt(gap * (4 * G + gap))
    return gap, s


def forecast(s, delta):
    d = (delta + s) / 2
    w = np.hypot(G, d)
    return np.exp(-1j * (G + delta + (delta - s) / 2)) * (
        np.cos(w) - 1j * d * np.sin(w) / w
    )


def ratio(x, w):
    z = np.exp(1j * w)
    return (x.conjugate() - z) / (1 - x * z)


def test_independent_gap_and_park_prediction():
    for row in DATA["active"]:
        f = row["field"]
        gap, s = clock(f)
        r, _, rho = m.read(row)
        pilot = PILOTS[-3 - f]
        delta = -np.angle(rho)
        assert abs(delta - 1 / 6) < 3e-12
        a, b = forecast(s, delta), forecast(s, 0)
        assert abs(a - m.memory(r)[2]) < 6e-11
        assert abs(b - m.memory(pilot)[2]) < 6e-11
        # Invert the angle on the moving copy alone, before the parked comparison.
        raw = np.array(row["delays"]) @ (m.X.conj() ** 3)
        raw_pole = m.memory(raw / np.diag(raw[0])[:, None])[2]
        inferred = brentq(
            lambda t: np.angle(forecast(s, t) * np.exp(-2j * t) / raw_pole), 0, 0.25
        )
        assert abs(inferred - delta) < 4e-11
        for w in (2 * gap, *m.HOLD):
            pred = np.angle(ratio(b, w) * ratio(a, 0) / (ratio(a, w) * ratio(b, 0)))
            assert abs(pred - m.contrast(r, pilot, w)) < 1e-9
        assert 0.00022 < m.contrast(r, pilot, 2 * gap) < 0.0021
        assert 1.330 < m.contrast(r, pilot, m.HOLD[0]) < 1.385
        assert 0.264 < m.contrast(r, pilot, m.HOLD[1]) < 0.296


def test_same_booking_without_overlap_or_with_a_record():
    for f in CLOCKS:
        ctrl = m.panel(f, True, subtract=1 / 6)
        r, _, _ = m.read(ctrl)
        pilot = PILOTS[-3 - f]
        assert abs(m.memory(r)[2] - m.memory(pilot)[2]) < 2e-10
        for w in m.HOLD:
            assert abs(m.contrast(r, pilot, w)) < 1e-9
        marked = m.panel(f, True, marked=True)
        assert (
            abs(np.array(marked["delays"]) @ (m.X.conj() ** 3)).max() / m.SCALE < 5e-12
        )
