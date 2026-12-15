"""Independent comparisons in the full registered sectors with reversible staging."""

from itertools import product
import json

import networkx as nx
import numpy as np

from . import neutral_collision as n
from ...dynamics import Sector

Q = np.column_stack(([1, -1, 0], [1, 1, -2])) / np.sqrt([2, 6])
EDGES = [(0, 2), (4, 5), (0, 1), (2, 4), (3, 5)]


def swap(s, i, j):
    # A transposition by forward swaps then the reverse path except its last edge.
    p = nx.shortest_path(nx.Graph(s.edges), i, j)
    links = [
        next(k for k, e in enumerate(s.edges) if set(e) == {a, b})
        for a, b in zip(p, p[1:])
    ]
    m = np.eye(len(s.words))
    for k in links + links[-2::-1]:
        m = m[s.swaps[k]]
    return m


def test_launch_signs():
    for f in (0, -1):
        w = [4, 5, 4, 4, 5, 5]
        v = []
        for i in n.A:
            z = w.copy()
            z[i] = 0
            v.append(tuple(z))
        s = Sector(EDGES, dict(enumerate(v[0])), [f, f, -f, -f, -f])
        x = np.eye(len(s.words))[:, [s.words.index(z) for z in v]]
        turns = [swap(s, n.A[i], n.A[j]) for i, j in n.CYCLE]
        for t in turns:
            np.testing.assert_array_equal(x @ x.T @ t @ x, t @ x)
        for rho in n.ARMS.values():
            odd = [np.trace(rho @ x.T @ (x - t @ x)).real / 2 for t in turns]
            y = np.trace(rho @ x.T @ turns[0] @ turns[1] @ x).imag
            np.testing.assert_allclose(n.single(rho), [*odd, y], rtol=0, atol=1e-13)


def test_sign_products_include_all_vacancy_outcomes():
    words = [
        tuple(0 if k in (a, b) else 4 for k in range(6)) for a, b in product(n.A, n.B)
    ]
    s = Sector(EDGES, dict(enumerate(words[0])), [0] * 5)
    eye = np.eye(15)
    x = eye[:, [s.words.index(w) for w in words]]
    strict = [swap(s, a, b) for a, b in zip(n.A, n.B, strict=True)]
    for perm, effects in zip(n.PERMS, n.BANK, strict=True):
        staged = x.copy()
        places = list(range(3))
        for i, j in enumerate(perm):
            k = places.index(j)
            if i != k:
                staged = swap(s, n.B[i], n.B[k]) @ staged
                places[i], places[k] = places[k], places[i]
        reconstructed = np.zeros((4, 9, 9))
        total = np.zeros((9, 9))
        for signs in product((-1, 1), repeat=3):
            hit = staged
            for t, sign in zip(strict, signs, strict=True):
                hit = (hit + sign * t @ hit) / 2
            total += hit.T @ hit
            a, b, c = signs
            reconstructed += np.array([a * b, b * c, c * a, a * b * c])[
                :, None, None
            ] * (hit.T @ hit)
        np.testing.assert_array_equal(total, np.eye(9))
        np.testing.assert_array_equal(reconstructed, effects)


def test_match_charge_inversion():
    raw = json.loads(n.OUT.read_bytes())
    assert raw == n.report()
    charge = json.loads(n.OUT.with_name("response_ranges.json").read_bytes())
    for name in ("manifest_sha256", "group", "homes"):
        assert raw[name] == charge[name]
    assert raw["distances"].keys() == charge["distances"].keys()
    for k, d in charge["distances"].items():
        np.testing.assert_allclose(raw["distances"][k], d, rtol=0, atol=3e-9)
    for rho, tau in product(n.ARMS.values(), repeat=2):
        scores = n.collision(rho, tau)
        x, y = Q.T @ rho @ Q, Q.T @ tau @ Q
        for u, z in ((x, rho), (y, tau)):
            np.testing.assert_allclose(
                n.modes(n.single(z)),
                [u[0, 0], u[1, 1], u[0, 1].real, u[0, 1].imag],
                atol=1e-13,
                rtol=0,
            )
        expected = 2 * x[0, 1].imag * y[0, 1].imag
        assert abs(n.imaginary_product(scores) - expected) < 1e-13
        assert abs(n.SIGNS @ scores[:, 3] / 6 - expected) < 1e-13


def test_one_link_blind_and_full_swap_leakage():
    def pure(x):
        return np.outer(x, x.conj()) / 2

    a, b = Q.T
    r = pure(a + 1j * b)
    t = r.conj()
    # Every single-site marginal agrees, even under arbitrary site permutations.
    np.testing.assert_allclose(np.diag(r), np.diag(t), atol=1e-13, rtol=0)
    np.testing.assert_allclose(n.single(r)[:3], n.single(t)[:3], atol=1e-13, rtol=0)
    assert abs(n.imaginary_product(n.collision(r, r)) - 0.5) < 1e-13
    assert abs(n.imaginary_product(n.collision(r, t)) + 0.5) < 1e-13
    u = np.ones(3) / np.sqrt(3)
    x, y = pure(u + a), pure(u - a)
    np.testing.assert_allclose(Q.T @ x @ Q, Q.T @ y @ Q, atol=1e-13, rtol=0)
    assert abs(n.collision(x, x)[0, 3] - 1) < 1e-13
    assert abs(n.collision(x, y)[0, 3]) < 1e-13
