"""Independent sharp matchings, prepared contrasts and live qutrit signals."""

from itertools import pairwise
import json
import numpy as np
from ...dynamics import Sector
from ..consensus.volume_response import settings
from . import six_radii as m
from .history_check import compare

DATA = json.loads(m.OUT.read_bytes())


def test_release():
    compare(m.read(), DATA, tuple(DATA["trials"]["inner"]))
    c = DATA["chart"]
    assert c["priorities"] == [22, 21, 24, 1, 2] and all(c["bridges"])
    assert c["field"] == [1, 2, 3, 4, -1] and c["sum_squares"] == 85
    path = c["holders"]
    order = np.argsort(c["priorities"])
    edges = list(pairwise(path))
    sector = Sector(
        [edges[j] for j in order],
        {i: 1 + int(i == 288) for i in path},
        [c["field"][j] for j in order],
    )
    assert [set(order[list(h)]) for h in sector.layers] == [{1, 3}, {0, 2, 4}]
    idx = [path.index(sector.owners[word.index(2)]) for word in sector.words]
    for turns, gate in [(1, m.A), (2, m.B @ m.A)]:
        actual = np.column_stack([sector.evolve(turns, x) for x in m.EYE])
        predicted = gate[np.ix_(idx, idx)] * np.exp(-1j * turns * 31 / 108)
        assert np.max(abs(actual - predicted)) < 1e-13


def test_three_coordinates():
    effects = m.signal_grid()
    # All dyadic after multiplying each launch by twelve.
    _, *cases = list(m.launches())
    s = np.stack([np.rint(12 * (x - m.EYE / 6)) for _, x in cases])
    p = np.einsum("ijk,lkj->il", m.P, s)
    assert p[:3].tolist() == [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 2, -2]]
    assert not np.diagonal(s, axis1=1, axis2=2).any()
    for g in (m.A, m.B):
        assert np.array_equal(g @ s, s @ g)
    signals = np.einsum("ijkl,nlk->ijn", effects, s)
    predicted = np.array([[192, 0, 0], [144, 144, 0], [36, 72, 84], [-33, 24, 9]])
    assert np.array_equal(512 * signals[2:, 0], predicted @ p[:3])
    assert np.array_equal(
        512 * signals[0, 2:],
        np.array([[96, 96, 0], [24, 144, 120], [-42, 144, 90], [-33, 24, 9]]) @ p[:3],
    )
    for i in range(6):
        for j in range(6):
            if i != j:
                assert not m.tag(i, j, early=1).any()
    for k, (label, _) in enumerate(cases):
        for h in (1, 0):
            q, flux, pres, _, _ = m.scores(s[k], h)
            assert not flux.any()
            expected = np.array([[2, 0, 0], [2, 1, 0], [1, 1, 1]]) @ p[:3, k]
            assert np.array_equal(q, np.r_[expected, expected[::-1]])
            assert np.array_equal(
                pres + m.scores(s[k], 1 - h)[2], np.full(6, 2 * p[0, k])
            )
        obs = DATA["trials"][label]
        assert (
            np.max(
                abs(
                    np.asarray(obs["reconstructed_odd_change"]) / m.UNIT - p[:3, k] / 12
                )
            )
            < 1e-10
        )
        assert obs["held_contrast_change"][0] == obs["held_contrast_change"][1]
        d = 3 * np.array([[3, 3, 3], [29, 22, 15], [111, 62, 35]]) @ p[:3, k] / 12
        assert np.allclose(np.asarray(obs["moments"]) / m.UNIT, d, rtol=0, atol=1e-10)


def test_live_receiver():
    # Direct forward simulation of all twelve input rays. Keep the old stock
    # as a label to trace out. No use of the compressed gain or odd effects.
    preparations = np.stack([x for _, x in m.launches()])
    expected = np.stack([x["tag_hit"] for x in DATA["trials"].values()]) / m.UNIT
    ids = 3 ** np.arange(5, -1, -1)
    for i, j in [(k, 0) for k in range(1, 6)] + [(1, 3), (3, 1)]:
        old = np.arange(6) == i
        allowed = old[None, :] == old[:, None]
        measured = 0.0
        for proj in settings():
            val, vec = np.linalg.eigh(proj)
            assert abs(val[-1] - 1) < 1e-12
            ray = vec[:, -1]
            x = np.zeros((729, 6), complex)
            for t in range(3):
                words = ids * (~old) + t * ids[i]
                x[words, range(6)] = ray[t]
            for k in range(abs(i - j)):
                turns = [1, 3] if (min(i, i + np.sign(j - i)) + k) % 2 else [0, 2, 4]
                for link in turns:
                    a = x.reshape((3,) * 6 + (6,))
                    x = (
                        (1 - 1j) * x
                        + (1 + 1j) * a.swapaxes(link, link + 1).reshape(729, 6)
                    ) / 2
            y = np.einsum("i,ijk->jk", ray.conj(), x[m.ROWS[j]])
            measured += (
                np.einsum("ij,kji->k", y.conj().T @ y * allowed, preparations).real / 12
            )
        assert np.max(abs(measured - expected[:, i, j])) < 1e-10


def test_ticket_slope_from_local_reports():
    # In an unbiased reference the leader's change bit has weights 2:1 per colour.
    # Repeat across every pair in each basis on fresh copies.
    idx = 3 ** np.arange(5, -1, -1)
    slots = [(0, None, 0, 2), (5, None, 4, 2)]
    for j in range(1, 5):
        a = j if j % 2 else j - 1
        slots.extend([(j, None, a, 1), (j, a, 2 * j - 1 - a, 2)])
    weights = np.array([m.COUNTS[:, j] * k for j, _, _, k in slots])
    assert (weights.sum(0) <= 2400).all()
    samples = np.stack([x for _, x in m.launches()])
    result = np.zeros((5, 3))
    for w, (_, a, b, _) in zip(weights, slots, strict=True):
        state = samples if a is None else m.T[a] @ samples @ m.T[a].conj().T
        positions = np.unravel_index(idx, (3,) * 6)
        pair = 3 * positions[b] + positions[b + 1]
        out = np.delete(np.array(positions), [b, b + 1], axis=0)
        mask = (out[:, :, None] == out[:, None, :]).all(axis=0)
        change = np.zeros(5)
        swap = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
        gate = (np.eye(9) + 1j * swap) / (1 + 1j)
        for ray in settings():
            pre = np.kron(ray, np.eye(3))
            missed = (np.eye(9) - pre) @ gate @ pre
            op = (missed.conj().T @ missed)[np.ix_(pair, pair)] * mask
            change += np.einsum("ij,kji->k", op, state).real / 4
        result += np.outer(change - change[0], w) * np.log(2) / 2400
    expected = (
        np.array([x["local_entropy_slopes"] for x in DATA["trials"].values()]) / m.UNIT
    )
    assert np.max(abs(result - expected)) < 1e-10


def test_pressure_free_shell_bounds():
    from fractions import Fraction as F
    from math import sqrt
    from scipy.integrate import quad

    recovery = np.array(
        [
            [F(8, 3), 0, 0, 0],
            [-F(8, 3), F(32, 9), 0, 0],
            [F(i, 603) for i in (264, -1664, 3840, -1536)],
        ]
    )
    d = np.array([[9, 9, 9], [87, 66, 45], [333, 186, 105]]) @ recovery
    u, v = 2 * (d[1] - d[0]) / 3, 2 * (d[2] - d[1]) / 5
    assert (v - u).tolist() == [F(1456, 15), F(320, 9), 0, 0]
    assert all(
        sum(abs(row)) < limit
        for row, limit in zip([u, v, v - u], [331, 464, 133], strict=True)
    )
    err = F(3, 100000)
    assert 4 - (331 + F(7, 5) * 133) * err > F(3984, 1000)
    assert 4 + (464 + F(9, 11) * 133) * err < F(4018, 1000)
    core = np.array([0, 0, F(7, 256), F(3, 1024)])
    assert u @ core == v @ core == 4
    a, b, c = 1.5, 0.75, 2.5
    spacing = quad(lambda x: 4 / x**2, a, c)[0]
    assert abs(spacing - 16 / 15) < 1e-12

    # Swept angle and arrival term, as two separate records.
    def ray(x):
        lapse = 4 * (1 / a - 1 / x)
        return b / (x * sqrt(x * x - b * b)) * (4 / x + lapse * x * x / (x * x - b * b))

    bend = quad(ray, a, c)[0] + spacing * b / sqrt(c * c - b * b)
    assert abs(bend - 0.937747174746742) < 1e-12
    assert abs(bend - (32 / 3) * (sqrt(0.91) - sqrt(0.75))) < 1e-12
