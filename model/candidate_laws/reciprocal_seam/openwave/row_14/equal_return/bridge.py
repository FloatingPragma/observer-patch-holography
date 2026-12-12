"""Equal exterior work on the complete Level 1 observer graph."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit import support
from model.candidate_laws.reciprocal_seam.openwave.row_14.separated_clock import (
    compare as clock,
)

HERE = Path(__file__).resolve().parent
TAILS = (16, 12, 19, 45)
PORTS = (0, 17, 65)
EXITS = {17: 19, 65: 45}
CARDS = [(1, 23), (23, 1)]
CORE = set(range(80)) - set(TAILS)
BODY = set(clock.PATH) | {20, 37, 78}
ELIGIBLE = sorted(CORE - BODY - set(PORTS))
PHI = {0: -3, 1: -1, 2: 2, 3: -2, 4: -1, 5: 1, 21: 1, 24: 2, 27: 1, 62: 2}
REVERSAL = (3, 1, 25, 27, 24, 2, 5, 7, 4, 8)


def charge(colours=(), lowers=()):
    v = np.zeros(80, dtype=np.int64)
    v[list(colours)] = 1
    v[list(lowers)] = -3
    assert len(set(colours + lowers)) == len(colours + lowers)
    return v


def bank(x, y):
    return charge((2, 8, 18, 24, 62, x), (y,))


def bridge_price(a, b, c, d):
    return (a + b) ** 2 + b * b + c * c + d * d


def port(a, b, c, d):
    return a + b, c, d


def exterior():
    # Zero can be an upper or empty. Replace one upper by a lower.
    changes = []
    for x, y in product(product((0, 1, -3), repeat=4), repeat=2):
        if sorted(x + (-3,)) != sorted(y + (0,)):
            continue
        if bridge_price(*x) == bridge_price(*y):
            changes.append(tuple(u - v for u, v in zip(port(*x), port(*y))))
    assert len(changes) == 11 and all(u <= 0 for u, _, _ in changes)
    return dict(pairs=len(changes), different_drops=sorted(set(changes)))


def certificate(g, m):
    assert {tuple(sorted(e)) for e in nx.bridges(g)} == {
        (0, 16),
        (12, 16),
        (17, 19),
        (45, 65),
    }
    total = sum(bank(*u) for u in CARDS)
    assert np.all(total % 2 == 0)
    r = total // 2 + charge((), (0,))
    L = nx.laplacian_matrix(g.subgraph(CORE), nodelist=sorted(CORE))
    assert np.array_equal(L @ [PHI.get(i, 0) for i in sorted(CORE)], r[sorted(CORE)])
    assert not (set(PHI) & (BODY | set(EXITS)))
    assert all(set(np.flatnonzero(bank(*u))) <= set(ELIGIBLE) for u in CARDS)
    # Voltage contrast on two body sites.
    u = m.exact[:, 7] - m.exact[:, 20]
    v = m.exact[:, 17] - m.exact[:, 65]
    top = sum(sorted(u[ELIGIBLE])[-3:])
    assert top < 0 and u[0] == v[0] == 0
    # A six-colour card would split into two increasing triples.
    triples = {
        (sum(u[i] for i in t), sum(v[i] for i in t)): t
        for t in combinations(ELIGIBLE, 3)
    }
    assert len(triples) == 34155
    for y in ELIGIBLE:
        a, b = 3 * u[y], 3 * v[y]
        for (i, j), s in triples.items():
            t = triples.get((a - i, b - j))
            assert t is None or max(s) >= min(t) or y in s + t
    return dict(
        max_three_contrast=str(F(top, m.den)), pair_queries=len(triples) * len(ELIGIBLE)
    )


def words(data):
    a = []
    for k, name in enumerate(("neutral", "positive")):
        d = data[name]
        S = d["sites"][:9]
        assert set(S) <= BODY and len(set(S)) == 9
        q = [tuple(row["q"]) for row in d["rows"]]
        assert q == list(support.sharp_words(k))
        a.append(np.array(q)[:, :9] @ np.eye(80, dtype=int)[S])
    b = [
        clock.records(k)[:, :10] @ np.eye(80, dtype=int)[list(clock.PATH)]
        for k in (0, 1)
    ]
    return [a, b]


def square(m, a, b=None):
    if b is None:
        b = a
    assert not np.any(a.sum(axis=-1)) and not np.any(b.sum(axis=-1))
    return ((a @ m.exact) * b).sum(axis=-1)


def shots(m, n, p, pilot):
    # Direct whole prices, with empty exterior contacts outside each preparation.
    n0 = square(m, n)
    assert min(n0) > 0
    base = p + charge((), (17,))
    priced = []
    for j, t in EXITS.items():
        q = p + charge((), (j,))
        w = square(m, q)
        drop = q - base
        k = square(m, pilot + drop[0]) - square(m, pilot)
        interaction = 2 * square(m, base - pilot, drop)
        assert np.array_equal(w, square(m, base) + k + interaction)
        for offset in (F(1, 10), F(9, 10)):
            assert (
                offset * 18 * m.den + k > 0
                and min(min(w), min(w - k)) > offset * 18 * m.den
            )
        raw = []
        for u in CARDS:
            r = bank(*u)
            N = n + r + charge((), (12,))
            P = p + r + charge((), (16, t))
            for z in (N, P):
                assert np.all((z == 1).sum(axis=1) == 12) and np.all(
                    (z == -3).sum(axis=1) == 4
                )
                assert np.all(bridge_price(*z[:, TAILS].T) == 18)
            raw.append(square(m, N) - square(m, P))
        assert np.array_equal(sum(raw), 2 * (n0 - w))
        assert np.any(raw[0] != raw[1])
        priced.append((w, raw))
    return n0, priced


def scaled(t):
    return round(t * 10**9)


def means(m, label, n0, prices, weights):
    assert sum(weights) == 1

    def mean(y):
        return sum(int(a) * w for a, w in zip(y, weights, strict=True)) / (18 * m.den)

    w17, w65 = (t[0] for t in prices)
    n = mean(n0)
    assert F(1, 10) < mean(w17) - n < F(9, 10)
    return dict(
        preparation=label,
        neutral=scaled(n),
        positive_with_return=[scaled(mean(w)) for w, _ in prices],
        positive_minimum=[scaled(F(min(w), 18 * m.den)) for w, _ in prices],
        single_card_gaps=[[scaled(mean(d)) for d in raw] for _, raw in prices],
        mean_gaps=[scaled(n - mean(w)) for w, _ in prices],
        positive_port_shift=scaled(mean(w65 - w17)),
        assigned_neutral_minus_positive=[
            scaled(n - mean(w17) + c) for c in (F(1, 10), F(9, 10))
        ],
    )


def survey(g, m, duty):
    paths = clock.paths(g)
    paths = paths[np.isin(paths, list(CORE - set(PORTS))).all(axis=1)]
    D = nx.floyd_warshall_numpy(g, nodelist=range(80))
    keep = np.logical_and.reduce(
        [
            (D[paths[:, i, None], paths] == abs(i - np.arange(10))).all(axis=1)
            for i in (4, 5)
        ]
    )
    assert (len(paths), sum(keep)) == (5009, 1549)
    weights = clock.weight(duty)
    n, p = (clock.costs(paths, m, weights, i) for i in (0, 1))
    G = (n - p)[:, PORTS]
    assert abs(G).min() > 1000 * clock.S
    best = int(np.argmax(G[:, 0]))
    assert tuple(paths[best]) == REVERSAL and keep[best]
    assert (G > 0).sum(axis=0).tolist() == [duty - 1, 0, 0]
    return dict(
        duty_x2=duty,
        positive_per_port=(G > 0).sum(axis=0).tolist(),
        max_gap_x1e16=G.max(axis=0).tolist(),
    )


def run(archive=False):
    clock.r.quiet()
    g, m = clock.input_sphere()
    data, h = support.source(archive)
    assert sorted(map(sorted, g.edges)) == sorted(map(sorted, h.edges))
    a, b = words(data)
    pilot = a[1][0] + charge((), (17,))
    s13 = shots(m, *a, pilot)
    s14 = shots(m, *b, pilot)
    tests = [means(m, "13", *s13, [F(1, 81)] * 81)]
    for d in (2, 1):
        weights = clock.weight(d)
        tests.append(means(m, f"14 duty {d}/2", *s14, [weights[k] for k in clock.KEYS]))
    assert tests[0]["positive_port_shift"] > 0 > tests[1]["positive_port_shift"]
    return dict(
        release="20261203-electric-seams-v1",
        level1_manifest_sha256=support.MANIFEST,
        source13_sha256=support.HASH,
        source14_index=clock.launch.PIN,
        exterior=exterior(),
        bank=certificate(g, m),
        ports=[17, 65],
        pilot_shift_x1e9=scaled(F(s13[1][1][0][0] - s13[1][0][0][0], 18 * m.den)),
        records_x1e9=tests,
        placements=dict(
            ports=PORTS,
            paths=5009,
            profile_preserving=1549,
            largest_at_0=REVERSAL,
            surveys=[survey(g, m, d) for d in (2, 1)],
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    output = json.dumps(run(args.archive), indent=2) + "\n"
    f = HERE / "result.json"
    if args.write:
        f.write_text(output)
    assert output == f.read_text()
    print("Matched bridge work, two-card cancellation and calibrated residual checked.")
