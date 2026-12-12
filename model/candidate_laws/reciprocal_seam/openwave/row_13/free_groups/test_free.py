"""Independent real-space replay and simultaneous exchange prices."""

from fractions import Fraction as F
from itertools import product
import json

import networkx as nx
import numpy as np

from . import measure as s

DATA = json.loads((s.HERE / "result.json").read_bytes())


def test_direct():
    t, C, A, D, _, _ = s.p.old.source.chart(1)
    C, D = C.toarray(), D.toarray()
    J = np.zeros((len(C), 4))
    idx = [t.seams.index(e) for e in [(44, 48), (40, 56)]]
    J[idx] = 3 * np.array(list(product(range(2), repeat=2))).T
    q = np.zeros(80)
    q[[46, 47, 41, 43, 51, 52]] = 1
    q[[40, 44]] = -3
    e = np.linalg.lstsq(D, q, rcond=None)[0]
    k, u = np.linalg.eigh((C / A) @ C.T)
    u = u[:, k > 0.01]
    k = k[k > 0.01, None]
    nu = np.sqrt(k - k**2 / 36)
    phase = np.zeros(4)
    phi = np.zeros((len(A), 4))
    E = np.zeros_like(J)
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])
    settings = [np.kron(i, j) for i, j in [(X, Z), (Y, Z), (Z, X), (Z, Y)]]
    for n in range(395):
        for r in DATA["signals"]:
            if n != r["count"]:
                continue
            x = u.T @ E / np.sqrt(k)
            v = u.T @ C @ (phi / A[:, None]) / np.sqrt(k)
            z = (nu * x + 1j * (v - k * x / 6)) / np.sqrt(36 * nu)
            gram = z.T @ z.conj()
            d = np.diag(gram) / 2
            rho = (
                np.exp(
                    gram
                    - d[:, None]
                    - d[None, :]
                    + 1j * (phase[:, None] - phase[None, :])
                )
                / 4
            )
            means = [np.trace(rho @ a).real for a in settings]
            np.testing.assert_allclose(means, r["means"], atol=2e-10, rtol=0)
            np.testing.assert_allclose(
                phase @ [1, -1, -1, 1], r["phase"], atol=2e-10, rtol=0
            )
            assert (
                abs(sum(np.linalg.norm(means[i : i + 2]) for i in (0, 2)) - r["score"])
                < 2e-10
            )
        phase -= np.sum(J * (J + E + 2 * e[:, None]), axis=0) / 108
        phi -= C.T @ (E + J) / 3
        E += C @ (phi / A[:, None]) / 3


def test_bound():
    P = [[F(x) for x in row] for row in DATA["projector"]]
    w = P[0][1] / 6
    assert 262 * w < 6.28 and 263 * w > F(44, 7)
    a, b = ((1 - P[i][i]) / 4 for i in range(2))
    assert 4 * a * b < F(15, 100) ** 2 and w / 2 < F(12, 1000)
    lower = sum(1 - 2 * x + 2 * x * x - 4 * x**3 / 3 for x in (a, b))
    assert lower * (1 - F(162, 1000) ** 2 / 8) > F(17, 10)


def test_disjoint():
    t, _, _, D, _, _ = s.p.old.source.chart(1)
    g = nx.Graph(t.seams)
    H = np.linalg.pinv(D.toarray())
    for r in DATA["rows"]:
        a, b = r["bits"]
        q = np.zeros(80)
        q[[46, 47, 41, 43, 51, 52]] = 1
        q[[48 if a else 44, 56 if b else 40]] = -3
        edges = [e for e in t.seams if q[e[0]] != q[e[1]]]

        def all_costs(seq, x):
            if not seq:
                yield np.sum((H @ x) ** 2) / 18
                return
            (i, j), *rest = seq
            yield from all_costs(rest, x)
            y = x.copy()
            y[i], y[j] = y[j], y[i]
            yield from all_costs([h for h in rest if not set(h) & {i, j}], y)

        v = list(all_costs(edges, q))
        assert len(v) == r["options"]
        assert abs(v[0] - float(F(r["price"]))) < 1e-11
        assert (
            abs(min((z - v[0] for z in v[1:]), key=abs) - float(F(r["change"]))) < 1e-11
        )
    assert nx.shortest_path_length(g, 50, 52) > 2


def test_replay():
    s.check(s.run(), DATA, {}, floats=1e-9)


def test_selector_and_return():
    # Before strict service, use the intended vacancy as a temporary port.
    for i, j, on in product(range(1, 4), range(1, 4), range(2)):
        x = {51: i, 52: j, 48: 0}
        field = {(48, 51): 0, (48, 52): 0}

        def exchange(u, v):
            t = s.src.swap_term(x[u], x[v])
            assert t.amplitude == 1
            field[u, v] += t.flux
            x[u], x[v] = t.left, t.right

        exchange(48, 51)
        if on:
            exchange(48, 52)
        exchange(48, 51)
        assert x[48] == 0 and (x[51], x[52]) == ((j, i) if on else (i, j))
        assert not any(field.values())
