"""A one-launch entropy bound on the six-holder phase and stress scale."""

from fractions import Fraction as F
from itertools import combinations
import json
from math import exp, log, pi
from pathlib import Path

import numpy as np

from . import six_radii as s

OUT = Path(__file__).with_suffix(".json")
N = 729
WORDS = np.indices((3,) * 6).reshape(6, N).T
V = np.array([1, -1, -1, 1, 1, -1])


def alternating():
    """2160 times the projector onto colour-count blocks of signed sums."""
    counts = np.array([(WORDS == k).sum(1) for k in range(3)]).T
    p = np.zeros((N, N), dtype=np.int64)
    for pattern in np.unique(counts, axis=0):
        ids = np.flatnonzero((counts == pattern).all(1))
        for k, n in enumerate(pattern):
            if n:
                v = (WORDS[ids] == k) @ V
                scale, rem = divmod(2160 * 5, 6 * len(ids) * n)
                assert not rem
                p[np.ix_(ids, ids)] += scale * np.outer(v, v)
    return p, 2160


def singlets():
    """Ten products of antisymmetric triples, with no partition label."""

    def sign(positions):
        x, y, z = WORDS[:, positions].T
        return (x - y) * (y - z) * (z - x) // 2

    vectors = []
    for j, k in combinations(range(1, 6), 2):
        group = [0, j, k]
        vectors.append(sign(group) * sign([i for i in range(6) if i not in group]))
    w = np.array(vectors)
    assert np.array_equal((w * w).sum(1), np.full(10, 36))
    return w.T @ w, 72


def record(rank, rates):
    o, m, i = rates
    q = [2 * o, 2 * o + m, o + m + i]
    q += q[::-1]
    d = sum(F(3, 2) * (36 - x * x) * y for x, y in zip(s.X.tolist(), q, strict=True))
    target = pi**2 * float(d) / 144
    ceiling = log((N - rank) * (N - 1) / rank)
    return dict(
        dimension=rank,
        repeats=list(map(str, ((3 - v) / 4 for v in rates))),
        Q=str(sum(q)),
        D3=str(d),
        pressure=str(6 * o),
        ticket_slope=round(log(2) * float(d) / 7200, 10),
        required_slope=round(target, 10),
        snapshot_ceiling=round(ceiling, 10),
        snapshot_scale_ceiling=round(18 * ceiling / (pi * float(d)), 10),
        minimum_answers=2 + int(exp(target) * rank / (N - rank)),
        minimum_positive_bits_lower=round((target - log(N / rank)) / log(2), 10),
    )


def read():
    x = np.outer(V, V)
    trials = dict(s.launches())
    combined = 4 * trials["outer"] + 2 * trials["inner"] - 6 * trials["dephased"]
    assert np.array_equal(np.rint(6 * combined), x - 1)
    out = {"marker": record(1, [F(1, 3), F(0), F(1, 3)])}
    for label, (p, scale) in (("signed", alternating()), ("triples", singlets())):
        rank, rem = divmod(int(p.trace()), scale)
        assert not rem and not p[0].any()
        rates = [
            F(int(p.trace() - p[swap].trace()), 2 * scale * rank) for swap in s.SWAP
        ]
        assert rates == rates[::-1]
        out[label] = record(rank, rates[:3])
    return dict(chart=s.chart(), physical_scale=round(pi / 8, 10), trials=out)


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
