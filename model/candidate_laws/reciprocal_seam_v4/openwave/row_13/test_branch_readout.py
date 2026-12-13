"""Exact certificates for the rounded successful output amplitudes."""

from itertools import combinations, product
import json
from pathlib import Path
import sympy as s

from ...runner import check
from . import branch_readout as b

R = json.loads(Path(b.__file__).with_suffix(".json").read_bytes())


def exact(raw):
    return s.Matrix(raw["real"]) + s.I * s.Matrix(raw["imag"])


X = exact(R["amplitudes"])
ARMS = [X[:, :3], X[:, 3:]]
UNIT = R["amplitude_scale"] ** 2


def tidy(h):
    return h.applyfunc(s.expand)


def positive(h):
    h = tidy(h)
    assert h == h.H
    for k in range(1, h.rows + 1):
        assert h[:k, :k].det(method="domain-ge") > 0


def test_replay_and_order():
    check(b.read(), R)
    data, spaces, ids = b.e.m.sector(12)
    _, _, _, keep = b.e.setup(data, spaces, ids)
    keys = ["".join("0CccUL"[k] for k in w) for w in data[0][keep]]
    assert keys == [a + "00" + z for a, z in product(R["patterns"], repeat=2)]


def test_joint():
    a, z = ARMS
    g = tidy(X.H * X)
    eye = s.eye(6)
    positive(UNIT * eye - 1600 * g)
    positive(10**8 * g - 3734 * UNIT * eye)
    assert (10**8 * g - 3735 * UNIT * eye).det(method="domain-ge") < 0
    diagonal = s.diag(tidy(a.H * a), tidy(z.H * z))
    off = g - diagonal
    positive(76984 * diagonal + 100000 * off)
    assert (76983 * diagonal + 100000 * off).det(method="domain-ge") < 0
    assert (2 * 8191 - 10000) ** 2 * 100 < 100000**2 - 76984**2


def erase(mode, a):
    if mode == "copied":
        return s.diag(*a.diagonal())
    idx = (lambda j, i: 4 * j + i) if mode == "left" else (lambda j, i: 4 * i + j)
    return s.Matrix(4, 4, lambda j, k: sum(a[idx(j, i), idx(k, i)] for i in range(4)))


def observable(mode, raw):
    if mode == "copied":
        return s.diag(*raw)
    h = s.diag(*raw[:4])
    for k, (u, v) in enumerate(combinations(range(4), 2)):
        h[u, v] = raw[4 + 2 * k] + s.I * raw[5 + 2 * k]
        h[v, u] = s.conjugate(h[u, v])
    return h


def test_alternatives():
    limits = {"left": (5078, 5080), "right": (5662, 5664), "copied": (5177, 5179)}
    k = R["detector_scale"]
    for mode, (lo, hi) in limits.items():
        u = R["alternatives"][mode]["witness"]
        h = observable(mode, u["coefficients"])
        for sign in (1, -1):
            if mode == "copied":
                assert all(abs(a) < k for a in h.diagonal())
            else:
                positive(k * s.eye(4) + sign * h)
        # Against every input of either class, this detector gives the lower bound.
        hard = []
        for j, arm in enumerate(ARMS):
            reduced = erase(mode, tidy(arm * arm.H))
            if mode == "copied":
                assert 100 * min(reduced.diagonal()) > reduced.trace()
            else:
                positive(100 * reduced - reduced.trace() * s.eye(4))
            hfull = (
                h
                if mode == "copied"
                else (
                    s.kronecker_product(h, s.eye(4))
                    if mode == "left"
                    else s.kronecker_product(s.eye(4), h)
                )
            )
            positive(arm.H * ((-1) ** j * hfull - (2 * lo - k) * s.eye(16)) * arm)
            v = tidy(arm * exact(u["mixtures"][j]))
            hard.append(erase(mode, tidy(v * v.H)))
        den = (hard[0] + hard[1]).trace()
        d = hard[0] - hard[1]
        if mode == "copied":
            assert k * sum(abs(x) for x in d.diagonal()) < den * (2 * hi - k)
        else:
            cap = exact(u["cap"])
            unit = R["cap_scale"]
            for sign in (1, -1):
                positive(cap * den + sign * unit * d)
            assert k * cap.trace() < (2 * hi - k) * unit


def test_one_way():
    for j, arm in enumerate(ARMS):
        rival = ARMS[1 - j]
        total = s.zeros(3)
        for i in range(0, 16, 4):
            a = rival[i : i + 4, :]
            d = s.Matrix(
                [
                    (-1) ** k
                    * a.extract([r for r in range(4) if r != k], range(3)).det(
                        method="domain-ge"
                    )
                    for k in range(4)
                ]
            ).T
            assert tidy(d * a) == s.zeros(1, 3)
            norm = tidy(d * d.H)[0]
            assert norm > 0
            v = tidy(d * arm[i : i + 4, :])
            total += tidy(v.H * v) / (2 * norm)
        positive(10**7 * total - 38 * UNIT * s.eye(3))
        positive(1000 * total - 14 * arm.H * arm)
