"""Check support, all shared arrivals, recoil and the retarded sign switch."""

from itertools import product
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.translation import (
    measure as m,
)

F = np.exp(-(m.Q**2) * 0.181289413124 / 72)


def test_full_opening():
    # Work in integer thirds. Retain even hops out of the prepared region.
    stocks = [5, 1, 2, 3]
    for q, i in zip(m.Q, stocks, strict=True):
        hop = swap_term(4, i)
        assert (hop.left, hop.right, hop.flux) == (i, 4, q)
    v = np.rint(m.RIM @ np.linalg.inv(m.B) * 3).astype(int)
    X = 3 * m.SITES + v[m.WORDS - 1]
    arrivals = []
    for row in X:
        lands = set()
        for i, d in product(range(4), [[1, 1], [-2, 1], [1, -2]]):
            x = row.copy()
            x[i] += np.array(d) * (1 if x[i, 0] % 3 == 1 else -1)
            assert len(np.unique(x, axis=0)) == 4
            lands.add(tuple(x.ravel()))
        assert len(lands) == 12
        arrivals.append(lands)
    adjacent = set()
    nonzero = {}
    for a, b in product(range(len(X)), repeat=2):
        if a < b and tuple(X[b].ravel()) in arrivals[a]:
            adjacent.add((a, b))
        common = arrivals[a] & arrivals[b]
        through = sum(
            (2 * np.array(u).reshape(4, 2) - X[a] - X[b] for u in common),
            start=np.zeros((4, 2), int),
        )
        if np.any(through) and a <= b:
            nonzero[a, b] = through
    assert len(adjacent) == 64 and adjacent == set(
        zip(*m.ONE.reshape(2, -1), strict=True)
    )
    assert len(nonzero) == 4
    for i, pair in enumerate(m.TWO.reshape(2, -1).T):
        np.testing.assert_array_equal(nonzero[tuple(pair)], m.UNIT[i, :, None] * v[0])


def test_translation_and_control():
    a, b = m.density(-1), m.density(1)
    assert len(a) == 31 and abs(np.trace(a) - 1) < 1e-14
    np.testing.assert_array_equal(a.diagonal(), b.diagonal())
    np.testing.assert_array_equal(a[tuple(m.ONE)], b[tuple(m.ONE)])
    np.testing.assert_allclose(a[tuple(m.TWO)], -1 / 110)
    np.testing.assert_allclose(b[tuple(m.TWO)], 1 / 55)
    np.testing.assert_allclose(a[tuple(m.ONE)].sum(axis=1), 6 / 55)
    # Aligning all phases minimizes exposed work at fixed probabilities.
    x = np.sqrt(a.diagonal())
    aligned = np.outer(x, x)
    np.testing.assert_allclose(aligned[tuple(m.ONE)], 2 * a[tuple(m.ONE)])
    np.testing.assert_allclose(aligned[tuple(m.TWO)], b[tuple(m.TWO)])
    for rho in (a, b, aligned):
        mass = m.weigh(rho, F)[1]
        for k in np.eye(2):
            flow = m.currents(rho, F, mass / mass.sum(), k)
            np.testing.assert_allclose(flow[np.ptp(m.WORDS, axis=1) > 0], 0, atol=1e-16)
            assert abs(flow.sum()) < 1e-15
            speeds = np.einsum("i,ijk->jk", flow, m.RIM[m.WORDS - 1])
            assert np.min(speeds @ k) > 0
            np.testing.assert_allclose(speeds - speeds[0], 0, atol=1e-16)
    assert (
        np.max(
            abs(
                m.currents(np.ones((31, 31)) / 31, F, 1 / F, np.eye(2)[0])[
                    np.ptp(m.WORDS, axis=1) > 0
                ]
            )
        )
        > 0.01
    )


def test_joint_phase_sum():
    # Compare to a direct sum over full word pairs, with one active lag.
    e, j = 5, 2
    n = 146
    rng = np.random.default_rng(26)
    q = np.eye(3)[m.WORDS] * m.Q[None, :, None]
    q = q.reshape(len(q), -1)
    price = q @ rng.normal(size=(12, 12)) @ q.T / 1000
    D, Y = np.zeros((2, m.T + 1, 4, 6, 4, 6))
    D[n], Y[n] = rng.normal(size=(2, 4, 6, 4, 6)) / 400
    a, b = m.ONE.reshape(2, -1)
    source = np.arange(len(a)) // 8
    ii = source % 4
    for paths in (m.ONE, m.TWO):
        u, v = paths.reshape(2, -1)
        single = paths.shape[1] == 8
        target = np.arange(len(u)) // paths.shape[2]
        jj = target % 4
        xy = []
        for g in (D, Y):
            mat = g[n, ii, (e + source // 4) % 6][:, jj, (j + target // 4) % 6]
            if not single:
                mat += g[n, ii, (e + source // 4) % 6][:, jj, (j + 1) % 6]
            xy.append(mat * m.Q[ii, None] * m.Q[jj])
        x, y = xy
        s = m.T - n
        p = price[a[:, None], u]
        r = price[b[:, None], v]
        t = price[a[:, None], v]
        z = price[b[:, None], u]
        alpha = s * (p + t - z - r) / 2
        beta = m.T * (p + z - t - r) / 2
        prop = (
            np.sin(y)
            * np.sinh(x - 1j * alpha)
            * np.exp(1j * beta)
            * m.window(s * m.C / (2 * m.BASE))
        )
        first = None
        for flag in [-1, 1]:
            rho = m.density(flag)
            work = 2 * rho[a, b] * F[ii]
            vis = rho[u, v] * F[jj] ** (1 if single else 3)
            expected = ((work @ prop) * vis).reshape(paths.shape[1:]).sum(axis=1)
            result = m.links(e, j, price, rho, F, D, Y, paths)
            np.testing.assert_allclose(result[1], expected, atol=1e-19, rtol=1e-11)
            if flag == -1:
                first = np.asarray(result)
            else:
                np.testing.assert_allclose(
                    result, first * (1 if single else -2), atol=1e-19
                )


def test_receipt():
    record = json.loads((m.HERE / "readings.json").read_text())
    mass = 6 * 55 / (12 * F)
    assert abs(record["mass"] - mass.sum()) < 1e-6
    expected = (
        np.pi
        * m.K**2
        / (128 * m.C)
        * sum(6 * m.Q**2 / mass)
        * sum(mass * m.Q**2 * F**3)
        / (110 * mass.sum())
    )
    np.testing.assert_allclose(record["coefficient"], expected, rtol=1e-8, atol=0)
    for row in record["records"]:
        parts = np.array(row["member_inward"])
        assert min(parts) > 0
        np.testing.assert_allclose(
            row["switched"], -2 * row["inward"], atol=1e-20, rtol=1e-10
        )
        assert parts[0] > 7 * max(parts[1:])
        np.testing.assert_allclose(
            parts @ mass / mass.sum(), row["inward"], rtol=1e-8, atol=0
        )
