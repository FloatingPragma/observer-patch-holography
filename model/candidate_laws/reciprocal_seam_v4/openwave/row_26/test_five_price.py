"""A seven-visit signed contact derivative and individual active-price readings."""

from math import asin, hypot, pi, sin, sqrt

import numpy as np
from scipy.sparse import eye

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...dynamics import Sector

IDS = (152, 288, 291, 290, 153)
ORDER = (1, 0, 3, 2, 1, 0, 3)
WEIGHTS = (1, 0, -1, 1, 0, 0, 2)


def test_signed_derivative_all_colour_columns():
    ident = eye(3**5, format="csr")
    words = np.arange(3**5).reshape((3,) * 5)
    p = [(ident - ident[words.swapaxes(i, i + 1).ravel()]) / 2 for i in range(4)]
    turns = [ident - (1 + 1j) * x for x in p]
    v = ident
    pulled = []
    for j in ORDER:
        pulled.append(v.conj().T @ p[j] @ v)
        v = turns[j] @ v
    target = p[1] + 2 * turns[1].conj().T @ p[2] @ turns[1]
    derivative = sum(c * x for c, x in zip(WEIGHTS, pulled, strict=True))
    # Every entry is dyadic with at most six conjugations by half-turns.
    assert not (target - derivative).count_nonzero()
    a, b = turns[1] @ turns[3], turns[0] @ turns[2]
    assert not (turns[2] @ turns[3] @ turns[0] @ turns[1] - b @ a).count_nonzero()
    assert not (pulled[3] - a.conj().T @ p[2] @ a).count_nonzero()
    assert not (pulled[6] - (b @ a).conj().T @ p[3] @ (b @ a)).count_nonzero()


def bases():
    yield np.eye(3)
    x = np.arange(3)
    for k in range(3):
        yield np.exp(2j * pi / 3) ** (k * x[:, None] ** 2 + np.outer(x, x)) / sqrt(3)


def repeat(y, j):
    """Two local outcomes on the same holder, over four fresh basis choices."""
    legs = np.moveaxis(y.reshape((3,) * 5), (j, j + 1), (0, 1)).reshape(3, 3, -1)
    chance = 0
    for u in bases():
        for ray in u.T:
            proj = np.outer(ray, ray.conj())
            entered = (proj @ legs.reshape(3, -1)).reshape(3, 3, -1)
            out = (entered + 1j * entered.swapaxes(0, 1)) / (1 + 1j)
            chance += np.linalg.norm(proj @ out.reshape(3, -1)) ** 2 / 4
    return chance


def test_sharp_probes_and_shorter_windows():
    # Sector orders its inventories by reachability. Use the first-word
    # inventory as a marker dictionary at site boundaries of the actual cycle.
    edges = list(zip(IDS[:-1], IDS[1:], strict=True))[::-1]
    g = Sector(edges, {h: 1 + (h == 290) for h in IDS}, [4, 3, 2, 1])
    assert g.layers == ((0,), (1,), (2,), (3,))
    assert len(set(g.fluxes)) == 1
    ix = [IDS.index(g.owners[word.index(2)]) for word in g.words]
    for site, expected, last in [(3, 1, 10), (4, 0, 2)]:
        start = np.eye(5)[ix.index(site)]
        pre = np.column_stack([g.evolve(2, x) for x in np.eye(5)]).conj().T @ start
        readings = []
        active = []
        for t, j in enumerate(ORDER):
            state = g.evolve(t + 2, pre)
            y = np.zeros(3**5, complex)
            y[3 ** (4 - np.array(ix))] = state
            readings.append(3 - 4 * repeat(y, j))
            work = g.work(state, g.layers[(t + 2) % 4])
            active.append(work["total"] / 6)
            assert abs(work["exchange"] / (3 * pi) - readings[-1]) < 1e-13
        np.testing.assert_allclose(
            np.array(readings) * 16, [0, 0, 8, 4, 2, 1, last], rtol=0, atol=2e-12
        )
        assert abs(WEIGHTS @ np.array(readings) - expected) < 1e-13
        assert abs(WEIGHTS @ np.asarray(active) - 5 / 6 - pi * expected / 2) < 1e-13


def calibrate(path, index, stocks):
    edge = path[index : index + 2]
    flux = np.cumsum([CHARGE_THIRDS[x] for x in stocks])
    assert flux[-1] == 0
    labels = dict(zip(edge, stocks[index : index + 2], strict=True))
    g = Sector([edge], labels, [flux[index]])
    d = g.fluxes[1][0] ** 2 - g.fluxes[0][0] ** 2
    y = g.evolve(1)
    return int(d), abs(y[1]) ** 2, np.vdot(y, y[g.swaps[0]]).real


def test_detuned_scale_on_three_bridges():
    interior = ((1, 1, 0, 1, 5), (5, 1, 0, 1, 1), (0, 1, 5, 1, 1))
    tip = ((1, 0, 1, 1, 5), (5, 1, 1, 1, 0), (5, 0, 1, 1, 1))
    err = 1e-8
    for path, k, settings in [
        (IDS, 1, interior),
        (IDS[::-1], 1, interior),
        (IDS[::-1], 0, tip),
    ]:
        rows = [calibrate(path, k, s) for s in settings]
        d, f, x = rows[0]
        assert [r[0] for r in rows] == ([-3, 5, 8] if k else [-1, -8, -9])
        lo = (-x - err) / abs(d) / (f + err)
        hi = (-x + err) / abs(d) / (f - err)

        def h(r, j):
            return hypot(1, r * j / 2)

        def angles(row):
            j, p, _ = row
            return asin(h(lo, j) * sqrt(p - err)), asin(h(hi, j) * sqrt(p + err))

        a, b = map(angles, rows[:2])

        def diff(r):
            return h(r, rows[1][0]) - h(r, d)

        assert b[0] > a[1]
        assert 400 * pi * diff(hi) < min(a[0] + b[0], pi - a[1] - b[1])
        assert (b[1] - a[0]) / diff(lo) * h(hi, d) < pi / 2
        lower, upper = a[0] / h(hi, d), a[1] / h(lo, d)
        assert 0.78539815 < lower < pi / 4 < upper < 0.78539818
        j, p, _ = rows[2]
        u, v = h(lo, j), h(hi, j)
        assert upper * v < pi / 2
        assert (sin(lower * u) / v) ** 2 < p < (sin(upper * v) / u) ** 2
        assert (
            abs(
                (sin(5 * lower * h(lo, rows[1][0])) / h(lo, rows[1][0])) ** 2
                - rows[1][1]
            )
            > 0.001
        )
