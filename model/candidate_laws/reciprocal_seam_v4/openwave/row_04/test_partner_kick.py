"""Controls for the native contact, breakup and repeated compactness readings."""

import json
from math import pi, sqrt
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from ...dynamics import RATE, Sector
from ...runner import check
from . import partner_kick as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay_and_partner():
    check(m.read(), DATA)
    assert m.BINS == 2 and m.STEPS == 60
    for row in DATA["trials"]:
        p, q, w, near, product, yes = np.array(row["stops"]).T
        assert len(w) == 61 and len(row["suffix"]) == 61
        assert (p - q).min() > 0.0064 and (p - q)[1::5].min() > 0.151
        assert (p - q - 2e-5 > 0.82 * (w + 1e-5)).all()
        assert (p - q <= w + 1e-12).all()
        assert near.min() > 0.9686 and row["free_close_at_600"] < 0.098
        assert product.max() < 0.283 and np.max(np.diff(yes)) <= 1e-12
        assert yes[-1] > 0.9366
        assert abs(yes[-1] - 2 * row["passed_odd"] - row["suffix"][0]) < 1e-12
        assert min(row["suffix"]) > 0.8935 and max(row["cell_mark_at_0_or_30"]) < 0.038


def test_unknown_stop_including_later_interventions():
    assert (sqrt(0.283) + sqrt(1e-4)) ** 2 < 0.295
    assert 1 - 0.9686 + 1e-4 < 0.032
    assert 0.8935 - 3e-3 > 0.89
    for c, limit in ((0.032, 0.246), (0.295, 0.626), (0.590, 0.879)):
        assert (sqrt(0.89 * c) + sqrt(0.11 * (1 - c))) ** 2 < limit < 0.89


def test_current_counts_failures_too():
    for a, b in zip(DATA["trials"][::2], DATA["trials"][1::2], strict=True):
        delta = np.array(a["joint_right"]) - b["joint_right"]
        assert a["pitch"] == 0.001 and b["pitch"] == -0.001
        response = np.diff(delta) * 24 / 0.002
        assert len(response) == 12 and response[0] > 0.188
        if a["profile"] == "first":
            assert response[-1] < -0.60
        else:
            assert response[-1] > 0.44


def test_native_sector_entangled_separated_and_marked():
    """An independent complete exponential, including the electric writes."""
    rng = np.random.default_rng(520)
    active = [0, 2, 4]
    for f in (-3, -2, -1, 0):
        edges = [(i, i + 1) for i in active + [1, 3]]
        s = Sector(edges, dict(enumerate([5, 4, 0, 0, 0, 0])), [f] * 5)
        x, y = np.transpose([(w.index(5), w.index(4)) for w in s.words])
        costs = np.array([s.electric[x == i][0] for i in range(6)])
        device = SimpleNamespace(g=RATE, d=np.diff(costs), price=costs)
        v = np.zeros((6, 6), complex)
        v[x, y] = rng.normal(size=len(x)) + 1j * rng.normal(size=len(x))
        v /= np.linalg.norm(v)
        plus, minus, w = m.probe(v, device, active)
        for sign, target in ((1, plus), (-1, minus)):
            out = s.evolve(1, v[x, y] * (sign * 1j) ** x)
            assert abs(float(np.sum(abs(out[y % 2 == 0]) ** 2)) - target) < 1e-12
        a = np.asarray(active)
        mean = 2 * np.vdot(v[a, a + 1], v[a + 1, a]).real
        d = (6 * f + 9) / 216
        omega = np.hypot(d, RATE)
        b = np.sin(omega) / omega
        assert abs(1 - 2 * RATE * b * (np.cos(omega) + 1j * d * b)) < 0.054
        assert abs(plus - minus - mean) < 0.054 * w
        assert abs(plus - minus) > 0.001
        # Even a single unread parity bit preserves all positions but kills the response.
        pieces = [v * (np.arange(6)[:, None] % 2 == j) for j in range(2)]
        p, q, marked_w = np.sum([m.probe(u, device, active) for u in pieces], axis=0)
        assert abs(p - q) < 1e-12 and abs(marked_w - w) < 1e-12
        v[a, a + 1] = v[a + 1, a] = 0
        p, q, shared = m.probe(v / np.linalg.norm(v), device, active)
        assert shared == 0 and abs(p - q) < 1e-12


def test_forward_suffix():
    row = DATA["trials"][0]
    f = row["field"]
    device = m.guide.Guide(m.guide.wiring()[0]["layers"], f)
    launch = m.impulse.spread(next(m.modes.candidates(f, pi)))
    cells = (np.arange(m.N) - m.guide.X) // 2
    v = device.align(launch * np.exp(1j * row["pitch"] * cells[:, None]), inverse=True)
    for _ in range(6):
        device.advance(v)
    half = v.copy()
    for _ in range(6):
        device.advance(v)
    # Start checking only at 30. The projector retains all in-range alternatives.
    for t in range(30, 61):
        half[~m.NEAR] = 0
        if t < 60:
            m.step(half, device, device.layers[t % 5])
    assert abs(abs(np.vdot(v, half)) ** 2 - row["suffix"][30]) < 1e-11
