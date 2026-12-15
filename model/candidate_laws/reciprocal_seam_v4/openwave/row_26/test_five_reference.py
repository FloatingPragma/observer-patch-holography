"""Replay the four physical visits, the two end stops and full-occupancy ruler."""

import json
from math import sqrt
from . import five_arrival as transfer
import numpy as np
from scipy.linalg import expm

from ...cell import port_service
from . import five_reference as m, test_five_ends as ends, test_five_chart as chart

DATA = json.loads(m.OUT.read_bytes())
GRID = np.arange(243).reshape((3,) * 5)
SWAPS = [GRID.swapaxes(i, i + 1).ravel() for i in range(4)]


def close(x, y, tol=2e-12):
    np.testing.assert_allclose(x, y, rtol=0, atol=tol)


def advance(rho, i):
    v = SWAPS[i]
    z = rho + 1j * rho[v]
    return (z - 1j * z[:, v]) / 2


def ref_full():
    weights = m.certificate()
    assert min(weights) > 0.066 and weights[-1] > 0.085
    close(sum(weights), 1)
    close(weights, np.array(DATA["weights"]) / m.e.UNIT, 6e-12)
    for v in m.modes():
        # No substitutions of simultaneous visits or resets.
        y = v.copy()
        for i in (1, 0, 3, 2):
            y = (y + 1j * y[SWAPS[i]]) / (1 + 1j)
        close(abs(np.vdot(y, v)), 1)
    return transfer.full()


def middle(x):
    return np.einsum("aibajb->ij", x.reshape(3, 27, 3, 3, 27, 3))


def test_preparation_and_two_independent_detectors():
    replay = m.report()
    for key in DATA.keys() - {"records"}:
        assert replay[key] == DATA[key]
    assert tuple(DATA["holders"]) == chart.PATH and DATA["visits"] == [1, 0, 3, 2]
    reference = ref_full()
    control = reference
    for i in (3, 2, 1, 0):
        control = advance(control, i)
    gibbs = expm(-m.e.BETA * ends.Q)
    gibbs /= np.trace(gibbs)
    close(middle(reference), gibbs)
    assert np.linalg.norm(middle(control) - gibbs) > 1e-3
    effects = ends.effects()
    for name, x in m.inputs(gibbs):
        row = DATA["records"][name]
        for key, rates in replay["records"][name].items():
            close(row[key], rates, 2)
        y = reference
        if name != "reference":
            a, b = (q.ravel() for q in np.indices(GRID.shape)[[1, 3]])
            k = {"sum": (a + b) % 3, "difference": (a - b) % 3, "dephased": 3 * a + b}[
                name
            ]
            y = y * (k[:, None] == k)
        close(middle(y), x)
        odds = []
        for i in (1, 0, 3, 2, 1, 0, 3):
            odds.append((1 - np.trace(y[SWAPS[i]]).real) / 2)
            y = advance(y, i)
        value = np.dot([1, 0, -1, 1, 0, 0, 2], odds)
        close(value, np.vdot(ends.Q, x))
        close(value, row["score"] / m.e.UNIT, 6e-12)
        success, h, v, u, z, w = 9 * np.einsum("aij,ji->a", effects, x).real
        close(success, 1)
        close([v, u, h], np.array(row["matches_6"]) / m.e.UNIT, 6e-12)
        close([z, w], np.array(row["matches_7"]) / m.e.UNIT, 6e-12)
        for flag, r in zip(
            row["flags"], [(16 * v + 32 * u + h) / 49, (z + 2 * w) / 3], strict=True
        ):
            close(np.array(flag) / m.e.UNIT, m.e.flags(r), 6e-12)
    for name in ("reference", "sum", "difference"):
        base = json.loads(m.e.OUT.read_bytes())["records"]["A"][name]
        close(DATA["records"][name]["score"], base["scores"][0], 2)
        close(DATA["records"][name]["labels"], base["labels"][0], 2)


def test_filled_colour_response():
    rays = np.asarray(port_service())[:, :3, :3]
    j = rays - rays.conj()
    g = np.einsum("aij,bji->ab", j, j).real / 2
    swap = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
    phase = np.exp(2j * np.pi / 3)
    masks = [
        np.roll(np.eye(3), a, axis=0) @ np.diag(phase ** (b * np.arange(3)))
        for a in range(3)
        for b in range(3)
    ]
    # The colour twirl fixes each single receiver irrespective of incoming
    # correlations. Check it on an operator basis, then test physical replies.
    for e in np.eye(9).reshape(9, 3, 3):
        close(sum(v @ e @ v.conj().T for v in masks) / 9, np.eye(3) * np.trace(e) / 3)
    words = np.indices((3,) * 3).reshape(3, 27)
    for sign in (1, -1):
        flag = (words[0] + sign * words[2]) % 3
        for v in masks:
            u = np.kron(v, np.kron(v, v))
            t = abs(u).argmax(axis=0)
            close(
                np.equal.outer(flag[t], flag[t]).astype(int),
                np.equal.outer(flag, flag).astype(int),
            )
            close(u @ ends.Q, ends.Q @ u)

    def read(rho, angle):
        turn = np.cos(angle) * np.eye(9) + 1j * np.sin(angle) * swap

        def pass_rate(prep):
            pair = turn @ np.kron(prep, rho) @ turn.conj().T
            out = pair.reshape(3, 3, 3, 3).trace(axis1=0, axis2=2)
            return np.einsum("kij,ji->k", j, out).real

        return np.array([pass_rate(w) - pass_rate(w.conj()) for w in rays])

    axis = read(np.eye(3) / 3, np.pi / 4)
    close(axis, g)
    skew = read(rays[0], np.pi / 4)
    assert abs(skew - axis).max() > 0.2
    close((skew + skew.T) / 2, axis)
    close(read(np.eye(3) / 3, np.pi / 8), (1 - 1 / sqrt(2)) * axis)
    close(read(np.eye(3) / 3, 0), np.zeros_like(axis))
    _, ports, _ = chart.chart()
    d = np.array([(np.eye(12)[p] - np.eye(12)[q]) / 2 for p, q in ports])
    edges = d @ axis @ d.T
    det = np.linalg.det(edges[:3, :3])
    close(det, (1 - 1 / sqrt(5)) / 40)
    assert np.linalg.matrix_rank(edges, tol=1e-11) == 3
    close(edges[3], -edges[0])
    # Select an independent set of three settings at each end, recover the
    # remaining responses from only their measured cross-comparisons.
    for a in ([0, 1, 4], [5, 8, 9]):
        m0 = axis[np.ix_(a, a)]
        assert np.linalg.eigvalsh(m0).min() > 0.09
        b = d @ axis[:, a]
        close(b @ np.linalg.solve(m0, b.T), edges)
