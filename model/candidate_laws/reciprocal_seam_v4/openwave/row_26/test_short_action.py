"""Exact support, colour transport and finite size certificates."""

from fractions import Fraction as F
import json

import numpy as np
from . import short_action as a


def test_stationary_sources():
    obs = a.read()
    assert obs == json.loads(a.OUT.read_bytes())
    s = a.s
    x = np.outer(a.V, a.V)
    trials = {name: np.rint(12 * rho).astype(int) for name, rho in s.launches()}
    assert np.array_equal(
        4 * trials["outer"] + 2 * trials["inner"] - 6 * trials["dephased"], 2 * (x - 1)
    )
    for name, (p, scale), rank in [
        ("signed", a.alternating(), 35),
        ("triples", a.singlets(), 5),
    ]:
        assert p.trace() == rank * scale and np.array_equal(p, p.T)
        assert np.array_equal(p @ p, scale * p)
        for parity in (0, 1):
            y = p
            for swap in s.SWAP[parity::2]:
                y = (y + 1j * y[swap]) / (1 + 1j)
            if name == "signed":
                assert np.array_equal(y, p if parity else -1j * p)
            else:
                for swap in s.SWAP[parity::2]:
                    assert np.array_equal(p[swap], p[:, swap])

        # Direct p from disagreement of colours averaged over the four bases.
        # (I+S)/4 gives the match probability. Pull back each isolated turn.
        def odd(j, rho):
            hit = (rho.trace() + rho[s.SWAP[j]].trace()) / 4
            assert rho.trace() - 2 * hit == int((rho.trace() - 2 * hit).real)
            return F(int((rho.trace() - 2 * hit).real), rank * scale)

        q = [2 * odd(0, p)]
        for j in range(1, 5):
            k = j if j % 2 else j - 1
            swap = s.SWAP[k]
            z = (p + 1j * p[swap]) / (1 + 1j)
            y = (z - 1j * z[:, swap]) / (1 - 1j)
            q.append(odd(k, p) + 2 * odd(2 * j - 1 - k, y))
        q.append(2 * odd(4, p))
        row = obs["trials"][name]
        assert sum(q) == F(row["Q"])
        assert sum(
            int(m) * v for m, v in zip(s.COUNTS[2], q, strict=True)
        ) * 3 / 4 == F(row["D3"])
    assert obs["trials"]["signed"]["D3"] == "146"
    assert obs["trials"]["triples"]["D3"] == "1872/5"


def test_cardinality():
    # Machin's formula and alternating arctangent remainders.
    def partial(k, n):
        return sum(F((-1) ** j, (2 * j + 1) * k ** (2 * j + 1)) for j in range(n))

    lo = 16 * partial(5, 12) - 4 * partial(239, 5)
    hi = 16 * partial(5, 13) - 4 * partial(239, 4)
    # Shorten the denominators for the exponential bounds.
    lower = F(3141592653589793, 10**15)
    upper = lower + F(1, 10**15)
    assert lower < lo < hi < upper
    for row in a.read()["trials"].values():
        d = F(row["D3"])
        rank = row["dimension"]
        answers = row["minimum_answers"]
        for pi, size in [(lower, answers - 1), (upper, answers)]:
            h = pi**2 * d / 144
            term = total = F(1)
            for k in range(1, 101):
                term *= h / k
                total += term
            assert h < 101
            bound = total + term * h / (101 - h)
            rare = F(rank, 729 * (size - 1))
            common = 1 - rare * (size - 1)
            if size == answers:
                assert common / rare > bound
            else:
                assert common / rare < total
