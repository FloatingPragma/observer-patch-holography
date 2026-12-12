"""Independent seam-basis calculation on the archived Level 1 component."""

from fractions import Fraction as F
from hashlib import sha256
import json
from itertools import combinations

import networkx as nx
import numpy as np

from .certificate import HERE, check, verify

DATA = json.loads((HERE / "banks.json").read_bytes())


def chart():
    root = HERE.parents[3]
    extract = root / "runs/level1-seed2026120113.npz"
    assert sha256(extract.read_bytes()).hexdigest() == DATA["archive_sha256"]
    with np.load(extract) as archive:
        n = archive["neighbors"].tolist()
        masks = archive["primary_rows"][:, 7]
    g = nx.Graph()
    faces = nx.Graph()
    for a, nn in enumerate(n):
        for i, b in enumerate(nn):
            j = n[b].index(a)
            faces.add_edge((a, b), (b, n[b][(j + 1) % 3]))
            if masks[a] >> i & 1 and masks[b] >> j & 1:
                g.add_edge(a, b)
            else:
                faces.add_edge((a, b), (b, a))
    sides = list(nx.connected_components(faces))
    edges = sorted(tuple(sorted(x)) for x in g.edges)
    assert (len(g), len(edges), len(sides)) == (80, 105, 27)
    c = np.array(
        [[int((a, b) in f) - int((b, a) in f) for f in sides] for a, b in edges]
    )
    return g, edges, sides, c


def test_onset():
    g, edges, sides, c = chart()
    a, b = edges.index((44, 48)), edges.index((4, 8))
    assert (
        min(nx.shortest_path_length(g, u, v) for u in edges[a] for v in edges[b]) == 10
    )
    x = [F(0)] * 105
    x[a] = F(3)
    trace = []
    for _ in range(3):
        y = [
            sum(x[i] * int(c[i, j]) for i in np.flatnonzero(c[:, j])) * 6 / len(f)
            for j, f in enumerate(sides)
        ]
        x = [
            sum((y[j] * int(c[i, j]) for j in np.flatnonzero(c[i])), F(0))
            for i in range(105)
        ]
        trace.append(-x[b])
    assert trace == [0, 0, F(108, 319)]
    assert trace[-1] / (18 * 3**7) == F(2, 232551)
    start = DATA["echo"]["start"]
    assert start[0]["plus"] == start[0]["minus"]
    assert 8.48e-6 < start[1]["plus"][1] - start[1]["minus"][1] < 8.49e-6


def test_direct_counts():
    scores = verify(DATA)
    assert max(u for _, u in scores[:-1]) < -0.00017
    assert scores[-1][1] < -0.0000007
    for row in DATA["pairs"] + [DATA["echo"]]:
        obs = row["counts"]
        n = obs["copies_per_sign"]
        # Build the entire Hermitian matrix from raw quadrature sign frequencies.
        G = np.eye(8, dtype=complex)
        for i, j, positive in obs["positive"]:
            x = np.asarray(positive) * 2 / n - 1
            z0, z1, xp, xm, yp, ym = x[:, 0] + 1j * x[:, 1]
            T = np.array(
                [
                    [z0, (xp - xm + 1j * (yp - ym)) / 2],
                    [(xp - xm - 1j * (yp - ym)) / 2, z1],
                ]
            )
            G[i::4, j::4] = T
            G[j::4, i::4] = T.conj().T
        z = np.asarray(obs["vector"]) @ [1, 1j]
        value = np.vdot(z, G @ z) / np.vdot(z, z)
        assert abs(value - float(check(obs)[0])) < 1.0e-14
        # Two branches alone admit no negative score in this test.
        for i, j in combinations(range(4), 2):
            sel = [i, j, i + 4, j + 4]
            assert np.linalg.eigvalsh(G[np.ix_(sel, sel)])[0] > 0


def test_seam_basis():
    graph, edges, sides, c = chart()
    h = (c * (6 / np.array(list(map(len, sides))))) @ c.T
    k, U = np.linalg.eigh(h)
    assert np.count_nonzero(k > 1.0e-9) == 26
    k, U = k[-26:], U[:, -26:]
    angle = np.arccos(1 - k / 18)
    nu = 3 * np.sin(angle)
    write = (nu - 1j * k / 6) * U / np.sqrt(36 * k * nu)

    def turn(t):
        return np.exp(-1j * angle * t)

    def arm(path, charge, echo):
        def pulse(a, b):
            q = -charge if a < b else charge
            return q * write[edges.index(tuple(sorted((a, b))))]

        if echo:
            return pulse(path[0], path[1]) * (turn(2) - turn(1))
        return sum(
            pulse(a, b) * turn(64 - 7 * i)
            for i, (a, b) in enumerate(zip(path, path[1:] + path[:1]))
        )

    assert len(DATA["pairs"]) == 94
    assert sum(r["idle_plus_two"][1] < 0 for r in DATA["pairs"]) == 87
    for row in DATA["pairs"] + [DATA["echo"]]:
        echo = row is DATA["echo"]
        duration = 2 if echo else 70
        a, b = [DATA["rims"][str(n)] for n in row["rims"]]
        assert not set(a) & set(b)
        dist = min(
            nx.shortest_path_length(graph, i, j)
            for i in a[: 2 if echo else 6]
            for j in b[: 2 if echo else 6]
        )
        assert dist == row["hops"]
        first = arm(a, -3, echo)
        other = 0 * first if echo else arm([a[0]] + a[:0:-1], -3, False)
        d = np.array([first, other])
        x = d * turn(duration)
        v = arm(b, 1, echo) * turn(-duration)
        count, expected, _ = row["idle_plus_three"]
        if echo:
            assert abs(2 * np.vdot(first, v).imag) < 1.0e-13
            assert (
                abs(2 * np.vdot(first, v * turn(-1)).imag - float(F(2, 232551)))
                < 1.0e-13
            )
        arms = [0 * v] + [v * turn(-t) for t in range(count, count + 3)]
        G = np.zeros((8, 8), complex)
        for i, r in enumerate(arms):
            for j, s in enumerate(arms):
                beta = s - r
                A = np.exp(1j * np.vdot(r, s).imag)
                # Normal-ordered displacement matrix element between first routes.
                for q, X in enumerate(x):
                    for p, Y in enumerate(x):
                        weight = np.mean(
                            [
                                (-1) ** ((q + p) * m)
                                * np.exp(2j * np.vdot(D, beta).imag)
                                for m, D in enumerate(d)
                            ]
                        )
                        exponent = (
                            np.vdot(Y, X + beta)
                            - np.vdot(beta, X)
                            - sum(np.vdot(w, w) / 2 for w in (X, Y, beta))
                        )
                        G[4 * q + i, 4 * p + j] = A * weight * np.exp(exponent)
        assert abs(np.linalg.eigvalsh(G)[0] - expected) < 1.0e-10
        instrument = G.reshape(2, 4, 2, 4).transpose(2, 1, 0, 3).reshape(8, 8)
        assert np.linalg.eigvalsh(instrument)[0] > -1.0e-12
        error = 7 / np.sqrt(row["counts"]["copies_per_sign"])
        for i, j, positive in row["counts"]["positive"]:
            u, v = G[i::4, j::4].diagonal()
            w, z = G[i, 4 + j], G[4 + i, j]
            expected = np.array(
                [
                    u,
                    v,
                    (u + v + w + z) / 2,
                    (u + v - w - z) / 2,
                    (u + v - 1j * (w - z)) / 2,
                    (u + v + 1j * (w - z)) / 2,
                ]
            )
            signs = 2 * np.array(positive) / row["counts"]["copies_per_sign"] - 1
            np.testing.assert_allclose(
                signs,
                np.column_stack((expected.real, expected.imag)),
                atol=error,
                rtol=0,
            )
