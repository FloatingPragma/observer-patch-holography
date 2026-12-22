"""Recover a contact response from discounted first returns on the emitter's clock."""

import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.stats import nbinom
from sympy import Matrix, Rational, eye

from ...receipts import same
from ..calorimeter import chart
from . import generate, paired

OUT = Path(__file__).with_suffix(".json")
MEAN = 153 / (6 * generate.Q)


def factor(z, stages):
    return (1 + MEAN * (1 - z) / stages) ** (-stages)


def returns(K, g, avoid=()):
    """Score zero for touching any forbidden site before the first return to 0."""
    interior = [j for j in range(1, 20) if j not in avoid]
    B = np.eye(len(interior)) - g * K[np.ix_(interior, interior)]
    return float(g * K[0, interior] @ np.linalg.solve(B, K[interior, 0]))


def likelihood(K, stages, t):
    """Use only the emitter counts. Sum over visits and directions."""
    M = K[1:, 1:]
    enter, leave = K[0, 1:], K[1:, 0]
    if stages == 2:
        zero = np.zeros_like(M)
        M = np.block([[zero, np.eye(19)], [M, zero]])
        enter, leave = np.r_[enter, np.zeros(19)], np.r_[np.zeros(19), leave]
    a = MEAN / stages
    inverse = np.linalg.inv((1 + a) * np.eye(len(M)) - M)
    v = inverse @ leave
    step = a * inverse
    total = np.linalg.solve(np.eye(len(M)) - step, v)
    assert abs(enter @ total - 1) < 1e-12
    assert (
        abs(enter @ np.linalg.solve(np.eye(len(M)) - step, step @ total) - 19 * MEAN)
        < 1e-8
    )
    mass = np.empty(int(t.max()) + 1)
    for i in range(len(mass)):
        mass[i] = enter @ v
        v = step @ v
    assert np.all(mass > 0)
    return np.log(mass[t]), float(mass[0])


def exact(d):
    """Use normalized round trips at g=3/4 to recover the earlier hit matrix."""
    adjacency = Matrix([[int(i == 1) for i in line] for line in d])
    g = Rational(3, 4)
    G = (eye(20) - g * adjacency / 3).inv()
    assert all(G[i, i] == G[0, 0] for i in range(20))
    F = (1 - 1 / G[0, 0]) / g
    mark = [F]
    hit = [Rational(1)]
    for level in range(1, 6):
        j = d[0].index(level)
        assert all(
            G[a, b] == G[0, j] for a in range(20) for b in range(20) if d[a][b] == level
        )
        # Surviving walks in the subgraph deleting j. First visits by subtraction.
        J = G[0, 0] - G[0, j] ** 2 / G[j, j]
        avoid = (1 - 1 / J) / g
        mark.append(F - avoid)
        h = (g * mark[-1] / (1 - g * avoid)) ** Rational(1, 2)
        assert (
            h == G[0, j] / G[0, 0] and h > 0 and h**2 == g * mark[-1] / (1 - g * avoid)
        )
        hit.append(h)
    scores = list(map(str, hit))
    L, mass = chart.recover(scores, d)
    assert L == 3 * eye(20) - adjacency
    # The previously timed arrival and signed-work calculation reads the same graph.
    old = json.loads((chart.HERE / "chart.json").read_text())
    assert old["clock"] == scores and old["journal_sha256"] == chart.JOURNAL
    return dict(scores=list(map(str, mark)), hit=scores, row_sum=mass)


def summary(K, d, t, flags, scale):
    z = 1 - scale / MEAN
    observed = z**t
    est = (observed[:, None] * flags).mean(axis=0)
    g = factor(z, 1)
    g2 = factor(z**2, 1)
    first = returns(K, g)
    second = returns(K, g2)
    levels = np.array(d[0])
    shells = []
    for j in range(1, 6):
        members = np.flatnonzero(levels == j)
        i = members[0]
        score = first - returns(K, g, (i,))
        omit = returns(K, g2, (i,))
        # A single circuit contributes the fraction of the shell it visited.
        # Transitivity within each shell fixes the first member of the pair.
        joint = np.mean([second - 2 * omit + returns(K, g2, (i, k)) for k in members])
        value = float(est[j - 1])
        shells.append(
            dict(
                measured=value,
                forecast=score,
                model_se=sqrt((joint - score**2) / len(t)),
                inverse=sqrt(g * value / (1 - g * (observed.mean() - value))),
            )
        )
    # A direct estimate need not be a stochastic transition matrix.
    empirical = np.array([1.0, *(v["inverse"] for v in shells)])[np.asarray(d)]
    transition = (
        np.eye(20) - (1 - g) * empirical[0].sum() * np.linalg.inv(empirical)
    ) / g
    return dict(
        raw_transition=[float(transition[0, d[0].index(j)]) for j in range(6)],
        z=z,
        g=g,
        measured=float(observed.mean()),
        forecast=first,
        model_se=sqrt((second - first**2) / len(t)),
        two_stages=returns(K, factor(z, 2)),
        shells=shells,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    _, _, _, d = chart.contacts()
    dist = np.array(d)
    K = (dist == 1) / 3
    assert np.array_equal(K, K.T) and np.allclose(K.sum(axis=0), 1)
    flags, times, legs = [], [], []
    for home, path, t, _ in paired.reports():
        flags.append(
            [np.isin(np.flatnonzero(dist[home] == j), path).mean() for j in range(1, 6)]
        )
        times.append(t)
        legs.append(len(path))
    t, n = np.asarray(times), np.asarray(legs)
    # Compare the conditioned clock laws and the marginal law without the path.
    log_ratios = nbinom.logpmf(t, n, 1 / (1 + MEAN)) - nbinom.logpmf(
        t, 2 * n, 1 / (1 + MEAN / 2)
    )
    simple, s0 = likelihood(K, 1, t)
    double, d0 = likelihood(K, 2, t)
    result = dict(
        mean=MEAN,
        count=len(t),
        ticks=int(t.sum()),
        stays=int(n.sum()),
        given_stays=float(log_ratios.sum()),
        emitter_only=float((simple - double).sum()),
        zeros=[int((t == 0).sum()), len(t) * s0, len(t) * d0],
        early=summary(K, d, t, flags, 3.0),
        spatial=summary(K, d, t, flags, 1 / 3),
        recovered=exact(d),
    )
    assert result["given_stays"] > np.log(100)
    return result


def verify():
    actual = collect()
    if not same(actual, json.loads(OUT.read_text())):
        raise ValueError("Return response changed")
    return actual


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
