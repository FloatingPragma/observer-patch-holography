"""Check the detector on irreducible spin sectors and all 27 input words."""

from itertools import combinations_with_replacement, product
import json

from flint import acb, acb_mat, arb, ctx
import numpy as np
from scipy.linalg import expm

from . import return_clock as r


def adj(x):
    return x.conjugate().transpose()


def eye(n):
    return acb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def spin(s):
    # Two adjacent transpositions on S, M or A.
    if s:
        return (acb_mat([[s]]),) * 2
    t = arb(3).sqrt() / 2
    return acb_mat([[1, 0], [0, -1]]), acb_mat([[-0.5, t], [t, 0.5]])


def gate(s):
    x, y = spin(s)
    n = x.nrows()
    m = 4 * n
    g = arb.pi() / 4
    d = arb(1) / 216
    w = (g**2 + d**2).sqrt()
    j = acb(0, 1)
    a = (-j * (g + d)).exp()
    z = (-2 * j * d).exp()
    u = eye(m)
    for edge in range(3):
        local = acb_mat(m, m)
        for v in range(4):
            for i in range(n):
                b = n * v + i
                if v in (edge, edge + 1):
                    k = 1 if v == edge + 1 else -1
                    f = a * z ** (2 - edge)
                    local[b, b] = f * (w.cos() + j * k * d * w.sin() / w)
                    local[b - k * n, b] = f * j * g * w.sin() / w
                else:
                    swap = (x, y)[edge - int(v < edge)]
                    for h in range(n):
                        local[b, n * v + h] = (
                            z ** (3 - v) * (int(h == i) + j * swap[i, h]) / (1 + j)
                        )
        u = local * u
    return u, n


def interval(s):
    u, n = gate(s)
    m = 4 * n
    p = acb_mat(m, n)
    for i in range(n):
        p[m - n + i, i] = 1
    q = eye(m) - p * adj(p)
    t = q * u
    # Binary summation of R. Repeat the 512-step contraction block for a tail bound.
    future = eye(m)
    for _ in range(9):
        future += adj(t) * future * t
        t = t * t
    assert (adj(t) * t).trace().real < arb("1e-18")

    def mean(a):
        return a.trace().real / n

    def score(v):
        return mean(adj(v) * future * v)

    out = {"every": 3 * score(p)}
    a = p
    for step in (3, 6, 9):
        b = u * a
        a = q * b
        hit = b - a
        out[f"first_{step}"] = mean(adj(hit) * hit)
        if step != 9:
            out[f"omit_{step}"] = out["every"] + 3 * (score(b) - score(a))
            out[f"ignore_{step}"] = out["every"] + 3 * score(hit)
    return out


def test_interval():
    record = json.loads(r.OUT.read_bytes())
    assert r.report() == record
    with ctx.workprec(192):
        symmetric, mixed, alternating = [interval(s) for s in (1, 0, -1)]
        for k, expected in record["slopes_per_switch"].items():
            x, y, z = (a[k] for a in (symmetric, mixed, alternating))
            slope = (4 * y - 2 * x - 2 * z) / 3
            assert abs(slope - expected) < arb("1e-10")
            for group, offset in r.ARMS.items():
                value = (10 * x + 16 * y + z) / 27 + offset * slope
                assert abs(record["arms"][group][k] - value) < arb("1e-10")
        assert record["slopes_per_switch"]["omit_3"] > 0.99
        assert record["slopes_per_switch"]["omit_6"] < -0.49


def test_inclusive_survey_and_first_nine():
    # Direct colour relabellings, including the stocks with coincident colours.
    homes, edges, _ = r.registration()
    words = list(product((1, 2, 3), repeat=3))
    names = np.eye(27).reshape((3,) * 6)
    x = names.swapaxes(0, 1).reshape(27, 27)
    y = names.swapaxes(1, 2).reshape(27, 27)
    a = np.eye(27) + x @ y + y @ x
    b = x + y + x @ y @ x
    change = np.eye(27) / 12 - (a + b) / 40 - (a - b) / 8
    for axis in range(3):
        assert (
            np.max(abs(np.trace(change.reshape((3,) * 6), axis1=axis, axis2=axis + 3)))
            < 1e-15
        )
    measured = np.zeros((3, 2))
    for stock in combinations_with_replacement((1, 2, 3), 3):
        s = r.Sector(edges, dict(zip(homes, (*stock, 0), strict=True)), (0, 0, 0))
        n = len(s.words)
        u = np.eye(n)
        ordered = [tuple(w[s.owners.index(i)] for i in homes) for w in s.words]
        rows = [words.index(tuple(i for i in w if i)) for w in ordered]
        vac = np.array([w.index(0) for w in ordered])
        seen = vac == 3
        blocks = [
            m[np.ix_(rows, rows)] * (vac[:, None] == vac[None, :])
            for m in (np.eye(27) / 27, change)
        ]
        for layer in s.layers:
            k = expm(-1j * s._generator(layer))
            for block in blocks:
                assert np.max(abs(k @ block @ k.conj().T - block)) < 1e-14
            u = k @ u
        for j, block in enumerate(blocks):
            paths = block * seen[:, None]
            for i in range(3):
                paths = u @ paths @ u.conj().T
                measured[i, j] += paths.diagonal()[seen].real.sum()
                paths[seen, :] = 0
                paths[:, seen] = 0
    data = json.loads(r.OUT.read_bytes())
    for i, k in enumerate(("first_3", "first_6", "first_9")):
        assert abs(measured[i, 0] - data["arms"]["blank"][k]) < 1e-10
        assert abs(measured[i, 1] - data["slopes_per_switch"][k]) < 1e-10
