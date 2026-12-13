"""Check native visits, free reduction and the charge-order scale comparison."""

from itertools import pairwise
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...dynamics import Sector
from ...runner import check
from . import connected_scale as m

SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_native_layer_and_charge_writes():
    # Same boundary charge on an unequal-visit example with a double marker contact.
    edges = ((0, 1), (2, 3), (4, 5), (1, 2), (3, 4))
    s = Sector(
        edges, {i: (5 if i == 0 else 2 if i == 1 else 1) for i in range(6)}, [-2] * 5
    )
    assert len(s.words) == 30
    i, j = np.transpose([(w.index(2), w.index(5)) for w in s.words])
    fields = np.array([[2 if k < x else -2 for k, _ in edges] for x in j])
    np.testing.assert_array_equal(s.fluxes, fields)
    for r, v in enumerate(np.eye(30)):
        initial = np.zeros((6, 6), complex)
        initial[i[r], j[r]] = 1
        y = initial.copy()
        m.layer(y, [0, 2, 4])
        np.testing.assert_allclose(
            y[i, j] * np.exp(-1j * 20 / 108), s.evolve(1, v), atol=1e-14, rtol=0
        )
        m.layer(y, [0, 2, 4], inverse=True)
        np.testing.assert_allclose(y, initial, atol=1e-14, rtol=0)


def test_balance_and_separate_preparation():
    chart = m.p.step.wire(False)
    net = np.zeros(5120, int)
    for i, j, f in chart["fixed"]:
        net[i] += f
        net[j] -= f
    for i, label in chart["held"]:
        net[i] -= 1 if label == 1 else -3
    sites = chart["holders"]
    net[sites] -= 1
    for left in range(200):
        delta = net.copy()
        delta[sites[left]] += 4
        for k, (i, j) in enumerate(pairwise(sites)):
            f = 2 if k < left else -2
            delta[i] += f
            delta[j] -= f
        assert not delta.any()
    prefix = m.p.step.schedule(chart["layers"], 199)[2]
    marker = m.EDGE < 68
    target = m.EDGE >= 80
    for g in prefix[::-1]:
        for a in g:
            for ray in (marker, target):
                ray[a] = ray[a + 1] = ray[a] or ray[a + 1]
        assert np.where(marker)[0][-1] < np.where(target)[0][0]
    assert np.where(marker)[0][-1] == 72 and np.where(target)[0][0] == 76


def test_two_channels():
    d = sp.symbols("d", positive=True)
    h = (1 + sp.I) / 2 + sp.I * d
    t = (1 + sp.I) / 2

    def w(h):
        return (h - 1 - sp.I) / h

    def miss(h, t):
        a, b = (1 - sp.I) / 2, (1 + sp.I) / 2
        return w(t) - (a + b * w(h)) * (b + a * w(t))

    def norm2(z):
        return sp.cancel(z * sp.conjugate(z))

    phase = sp.cancel(-miss(h, t) / miss(t, h))
    assert sp.cancel(phase - (sp.I * d + 1) / (sp.I * d - 1)) == 0
    odd = sp.cancel(norm2(1 - w(h)) / (2 * (1 + norm2(w(h)))))
    assert sp.cancel(norm2(1 + phase) / 4 - (1 - odd) / (1 + odd)) == 0
    k = sp.cancel((h - 1) * (h - 1 - sp.I) / (h * (h - sp.I)))
    time = sp.cancel((h - 1) * (h - sp.I) / (h * (h - 1 - sp.I)))
    speed = sp.cancel(-2 * (time.diff(d) / time) / (k.diff(d) / k))
    assert sp.cancel(speed - 4 * d / (1 + 2 * d**2)) == 0
    assert sp.cancel(time - (2 * d**2 - sp.I) / (2 * d**2 + sp.I)) == 0
    assert sp.cancel(k.subs(d, 1 / (2 * d)) * k - 1) == 0
    assert sp.cancel(speed.subs(d, 1 / (2 * d)) - speed) == 0


def test_replay_and_held_predictions():
    check(m.read(), SAVED)
    assert SAVED["target_odd"] > 0.997 and SAVED["blocked_lower_left"] == 0
    speeds = []
    pitches = []
    for r in SAVED["trials"]:
        a, b, c, e = r["address_rates"]
        speeds.append((b - a) * 199 / 83)
        assert abs(e - c) * 199 / 83 < 0.0002
        z = 2 * np.array(r["pitch_ports"]) - 1
        assert np.linalg.norm(z) > 0.98
        pitches.append(np.arctan2(z[1], z[0]))
        y = r["lower_left"]
        assert abs(y - r["packet_estimate"]) < 0.0042
        assert abs(y - r["predicted"]) < 1e-12
        assert r["independent_cross"] > 0.992
        o = r["probe_odd"]
        assert 0.997 < np.sqrt((1 - o) * (1 - y) / (2 * o * y)) < 1.009
    a, b, c, g = SAVED["trials"][3:]
    assert abs(speeds[3] - speeds[4]) < 0.002 and abs(pitches[3] + pitches[4]) < 0.0014
    assert b["lower_left"] - a["lower_left"] > 0.33
    for key in ("predicted", "lower_left", "unaligned", "packet_estimate"):
        assert c[key] < 0.481 and b[key] > 0.517 and g[key] > 0.513
