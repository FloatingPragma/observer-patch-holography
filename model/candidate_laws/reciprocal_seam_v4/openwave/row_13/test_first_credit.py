"""Independent launch blocks, support, price gaps and free record bounds."""

import json

import numpy as np
import pytest
from scipy.sparse.csgraph import connected_components

from . import first_credit as f

DATA = json.loads(f.OUT.read_bytes())


def extremal(row):
    a, b, x, y = np.array(row) / DATA["scale"]
    m = (a + b) / 2
    d = np.linalg.norm([a - m, x - m, y - m])
    return m - d, m + d


@pytest.mark.parametrize("side", "NP")
def test_native_low_compression(side):
    g, _ = f.d.t.f.panel(side)
    h = g.generator([2, 6]).tocsr() * 108
    n, labels = connected_components(h, directed=False)
    rng = np.random.default_rng(455)
    raw = rng.normal(size=(h.shape[0], 2)) + 1j * rng.normal(size=(h.shape[0], 2))
    low = np.zeros_like(raw)
    for j in range(n):
        rows = np.flatnonzero(labels == j)
        price, u = np.linalg.eigh(h[rows][:, rows].toarray())
        price += 18 * (side == "P")
        keep = u[:, price <= 16]
        low[rows] = keep @ (keep.conj().T @ raw[rows])
        assert price[price > 16].min(initial=100) > (16.90 if side == "N" else 29.49)
    tags, z = f.pieces(g, side, raw.reshape(-1, 5, 2))
    small = DATA[side]["low_signatures"]
    accepted = np.array([k.tolist() in small for k in tags])
    np.testing.assert_allclose(
        (z * accepted[:, None, None]).reshape(-1, 2), low, atol=2e-11, rtol=0
    )
    unique = np.unique(tags, axis=0)
    assert len(unique) == DATA[side]["initial_classes"]
    for m, a, b in unique.tolist():
        if [m, a, b] in small:
            assert m <= 32
        else:
            # sqrt(G²+d²/4)-G ≤ d²/672 since G=27π>84.
            assert 100 * (336 * m - a * a - b * b) > 672 * (
                1690 if side == "N" else 2949
            )


def test_earliest_joint_occupancy_and_price_control():
    homes, slots = f.d.launch.n.chart()
    assert homes[444:] == DATA["holders"]
    assert np.flatnonzero(slots[445:] == 1).tolist() == [3, 7]
    assert not any(slots[443:] == 5)
    for withhold in (False, True):
        paths = {tuple(i for i in range(446, 456) if i != k) for k in range(446, 456)}
        for count in range(1, 13):
            for k in np.flatnonzero(slots == (count - 1) % 7 + 1).tolist():
                if k < 443 or (withhold and count == 9 and k == 447):
                    continue
                paths |= {
                    tuple(sorted(i + (i == k) - (i == k + 1) for i in y)) for y in paths
                }
            assert min(min(y) for y in paths) >= 444
            both = [y for y in paths if y[3] - y[2] > 1 and y[6] - y[5] > 1]
            assert bool(both) == (count >= 9 and not withhold)
            assert all(y[3:] == (449, 450, 451, 453, 454, 455) for y in both)
        if not withhold:
            for s in "NP":
                for w in DATA[s]["final_words"]:
                    assert tuple(i + 444 for i, c in enumerate(w) if c) in both
                    q = [1 if c == 1 else -3 if c == 5 else 0 for c in w]
                    assert sum(sum(q[i:]) ** 2 for i in range(1, 12)) == 15
                    groups = [q[i:j] for i, j in [(0, 4), (5, 8), (9, 12)]]
                    assert all(group.count(1) == 2 for group in groups)
                    assert list(map(sum, groups)) == (
                        [-1, 2, -1] if s == "N" else [2, 2, -1]
                    )


def test_signals_and_sharp_supplier():
    now = f.report()
    assert now["manifest"] == DATA["manifest"]
    for s in "NP":
        ref = DATA[s]
        for k in ("initial_classes", "final_words", "low_signatures"):
            assert now[s][k] == ref[k]
        assert abs(now[s]["next_price"] - ref["next_price"]) < 1e-8
        for band in ("fifteen", "through_twenty"):
            for k, samples in ref[band].items():
                np.testing.assert_allclose(samples, now[s][band][k], atol=10, rtol=0)
        row = ref["fifteen"]
        error = 4e-8
        assert extremal(row["free"])[0] - error > (0.000412 if s == "N" else 0.000019)
        assert extremal(row["low"])[1] + error < 0.000132
        high = extremal(row["high"])[0] - error
        assert high > (0.000313 if s == "N" else 0.000019)
        n = 4 * ref["initial_classes"]
        assert high / n > (5.7e-7 if s == "N" else 2e-8)
        if s == "P":
            assert ref["through_twenty"]["high"] == ref["through_twenty"]["free"]
            assert extremal(ref["through_twenty"]["free"])[0] - error > 0.000648
            assert 0.000648 / n > 6.8e-7
