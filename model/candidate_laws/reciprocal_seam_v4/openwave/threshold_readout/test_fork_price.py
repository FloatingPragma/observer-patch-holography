"""Check the guide writes, pulse receiver, and an independent stationary prediction."""

import json
from collections import Counter
from math import pi

import numpy as np
from scipy.linalg import expm

from . import fork_price as f


def test_layout_and_replay():
    data = json.loads(f.OUT.read_bytes())
    assert data == f.read()
    s = f.setup()
    counts = Counter({3: -3})
    for amount, path in data["exterior"]:
        assert path[-1] == 3
        counts[path[0]] -= amount
        counts[path[-1]] += amount
    for word, fields in zip(s.words, s.fluxes, strict=True):
        check = counts.copy()
        for (a, b), field in zip(f.EDGES, fields, strict=True):
            check[a] -= field
            check[b] += field
        for i, x in zip(s.owners, word, strict=True):
            check[i] += 1 if x == 1 else -3
        assert not any(check.values())
    assert s.layers == ((0, 2), (1, 3), (4, 5))


def test_stationary_prediction():
    # Independent order basis and rank-one link generators. Compare static
    # derivatives, both directions, without finite averaging or a pulse.
    held = json.loads(f.OUT.read_bytes())
    sites = [4, 0, 8, 7, 6, 20, 78]
    eye = np.eye(7)
    for key, turn in (("registered", pi / 4), ("changed", 3 * pi / 16)):
        rec = held[key]
        d = 4 / 108
        h = np.hypot(turn, d)
        T = (turn * np.sin(h) / h) ** 2
        assert abs(T - rec["direct"] / f.UNIT) < 1e-10
        U = eye.copy()
        for row in [[(4, 7), (20, 78)], [(7, 6), (4, 0)], [(4, 8), (6, 20)]]:
            price = 2 * d * (eye - np.outer(eye[0], eye[0]))
            for a, b in row:
                delta = eye[sites.index(a)] - eye[sites.index(b)]
                price += (turn if b in (0, 8) else pi / 4) * np.outer(delta, delta)
            U = expm(-1j * price) @ U

        def stationary(phi):
            z, v = np.linalg.eig(U @ np.diag(np.exp(-1j * phi * eye[1])))
            q = (-np.angle(z) + 1) % (2 * pi) - 1
            return np.sort(q), abs(v[:, np.argsort(q)]) ** 2

        q, v = stationary(0)
        assert min(np.diff(np.r_[q, q[0] + 2 * pi])) > 0.22
        np.testing.assert_allclose(v[1], v[2], rtol=0, atol=2e-13)
        e = 1e-5
        r = (stationary(e)[1] - stationary(-e)[1]) / (2 * e)
        angle, leaf, hub, own, cross = np.array(
            [f.unpack(row) for row in rec["lines"]]
        ).T
        np.testing.assert_allclose(
            [angle, leaf, hub, own, cross],
            [q, v[1], v[0], r[1], r[2]],
            rtol=0,
            atol=1e-8,
        )
        first = (np.array(rec["lines"])[:, 7] - np.array(rec["lines"])[:, 8]) / (
            2 * f.UNIT
        )
        np.testing.assert_allclose(
            cross, own - first * leaf / (hub * T), atol=2e-9, rtol=0
        )
        np.testing.assert_allclose(f.infer(leaf, hub, own, cross), T, atol=2e-9, rtol=0)
        assert min(leaf) > 0.021 and min(hub) > 0.037 and max(leaf / hub) < 11
        assert max(abs(own - cross) / leaf) < 5.2
        if key == "registered":
            assert cross[0] < -0.055 and cross[1] > 0.291 and cross[2] < -0.164
            mixed = f.infer(*(x[:2].mean() for x in (leaf, hub, own, cross)))
            assert 0.49369 < mixed < 0.4937 and abs(T - mixed) > 0.006


def test_bounds():
    gap = np.sin(0.22 / 2)
    err = 1 / (4 * gap * (96 * gap) ** 8) + f.weights().sum() * 1e-9 + 1e-10
    assert err < 4e-7
    dp = 12e-9 / 0.037
    dj = (2 * err + 5.2e-9) / 0.021
    assert 4 * dp + dj < 0.00004
    assert 2 * err + (11e-9 + dp) / 0.30 + 11e-9 / 0.30**2 < 0.000003


def test_electric_interval():
    def transition(chi):
        w = np.hypot(pi / 4, 4 * chi)
        return (pi / 4 * np.sin(w) / w) ** 2

    data = json.loads(f.OUT.read_text())["registered"]
    for row in data["lines"]:
        t = f.infer(*f.unpack(row)[1:])
        assert transition(0.0101) < t - 0.00004 < t + 0.00004 < transition(0.0084) < 0.5
