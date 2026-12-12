"""Measure a common charged comparison with fixed stock on each copy."""

import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import networkx as nx
import numpy as np

from ..equal_return import bridge as b

HERE = Path(__file__).resolve().parent
PILOT = (14, 26, 28)
X = (21, 40, 76)
Y = (21, 40, 22)
B = b.charge((0, 12, 16), (45,))
C = b.charge((4, 5, 13), (19,))
UP = (54, 74)
PORTS = (17, 65)


def loose(t):
    return b.charge(tuple(t))


def fields(m, q):
    assert np.all(q.sum(axis=-1) == 0)
    i, j = np.array(sorted(m.graph.edges)).T
    v = q @ m.exact
    return v[..., i] - v[..., j]


def calibrate(m, t, j):
    a = loose(t) + b.charge((), (j,))

    def read(q):
        assert (
            list(sorted(q)) == [-3] * 2 + [0] * 72 + [1] * 6 and not q[list(UP)].any()
        )
        return fields(m, q)

    ab, ac, bc = map(read, (a + B, a + C, B + C))
    assert np.array_equal(ab + ac - bc, 2 * fields(m, a))
    assert np.any(ab + ac != 2 * fields(m, a))
    return (ab + ac - bc) // 2


def scale(v):
    return round(v * 10**9)


class Trial:
    def __init__(self, m, arms, w):
        n, p = arms
        self.m = m
        self.d = lcm(*(v.denominator for v in w))
        self.mass = np.array([int(v * self.d) for v in w], dtype=object)
        assert sum(self.mass) == self.d and min(self.mass) > 0
        assert np.all(p.sum(axis=1) == 3) and np.all(n.sum(axis=1) == 0)
        self.n = int(self.mass @ b.square(m, n))
        self.p = int(self.mass @ ((p @ m.exact) * p).sum(axis=1))
        self.linear = self.mass @ p @ m.exact
        self.unit = 18 * m.den * self.d

    def gap(self, r):
        # Only the balanced difference p-r is squared in the final score.
        assert sum(r) == 3
        return F(
            self.p - self.n + self.d * (r @ self.m.exact @ r) - 2 * self.linear @ r,
            self.unit,
        )

    def mean(self, values):
        return F(self.mass @ values, self.unit)

    def bound(self):
        result = []
        for j in PORTS:
            source = -b.charge((), (j,))
            z = loose(PILOT) - source
            y = F(b.square(self.m, z), 18 * self.m.den)
            result.append(self.gap(source) - y)
        assert min(result) > F(11, 100)
        return list(map(scale, result))

    def translation(self, p):
        r = self.m
        q = np.zeros_like(p)
        q[:, [*b.clock.PATH[1:], 54]] = p[:, list(b.clock.PATH)]
        delta = q - p
        assert np.all(delta.sum(axis=1) == 0)
        for t in [X, Y]:
            old, new = p - loose(t), q - loose(t)
            assert np.array_equal(
                b.square(r, new) - b.square(r, old),
                b.square(r, delta) + 2 * b.square(r, old, delta),
            )
        return scale(self.mean(b.square(r, delta)))


def scan(m, trials):
    # Integer expansion of the price for every unordered three-colour standard.
    dist = nx.floyd_warshall_numpy(m.graph, nodelist=range(80))
    clearance = dist[:, sorted(b.BODY)].min(axis=1)
    assert m.graph.has_edge(76, 22)
    result = []
    for d in (2, 3):
        sites = [u for u in b.ELIGIBLE if clearance[u] >= d]
        assert not set(sites) & (set(np.flatnonzero(B + C)) | set(UP))
        T = np.array(list(combinations(sites, 3)))
        quadratic = m.exact[T[:, :, None], T[:, None, :]].sum(axis=(1, 2))
        gains = np.array(
            [t.p - t.n + t.d * quadratic - 2 * t.linear[T].sum(axis=1) for t in trials]
        ).T
        joint = (gains < 0).all(axis=1)
        both = {tuple(row): v for row, v in zip(T.tolist(), gains, strict=True)}
        changes = 0
        for row, v in both.items():
            if max(v[1:]) >= 0:
                continue
            for x in row:
                for y in set(m.graph[x]) - set(row):
                    other = tuple(sorted(set(row) - {x} | {y}))
                    if other in both and min(both[other][1:]) > 0:
                        changes += 1
        assert not (gains == 0).any()
        if d == 2:
            assert T[joint].tolist() == [[21, 33, 58], [21, 33, 76]] and changes == 343
        else:
            assert gains.min() > 0
        result.append(
            dict(
                distance=d,
                eligible_sites=len(sites),
                triples=len(T),
                positive_lighter=(gains < 0).sum(axis=0).tolist(),
                positive_lighter_together=T[joint].tolist(),
                reversing_one_contact_both_duties=changes,
                min_gap_x1e9=[
                    scale(F(min(v), t.unit))
                    for t, v in zip(trials, gains.T, strict=True)
                ],
            )
        )
    return result


def two_ends(m, trials):
    # Same middle and ranked shell geometry, two independent orientations.
    paths = [
        a + (11, 10, 36, 39) + z
        for a in [(7, 6, 9), (7, 4, 8)]
        for z in [(38, 77, 57), (37, 78, 79)]
    ]
    assert paths[0] == b.clock.PATH
    for t in paths:
        assert nx.is_simple_path(m.graph, t)
        for i in (4, 5):
            d = nx.single_source_shortest_path_length(m.graph, t[i])
            assert [d[v] for v in t] == [abs(i - k) for k in range(10)]
    records = []
    for sector in (0, 1):
        q = b.clock.records(sector)
        cols = []
        for j in PORTS:
            configs = [q @ np.eye(80, dtype=int)[[*path, j]] for path in paths]
            w, x, y, z = configs
            # Predict last opening from the previous three on every word.
            a, b1, c, d = [b.square(m, u) for u in configs]
            effect = 2 * b.square(m, x - w, y - w)
            assert np.array_equal(d, b1 + c - a + effect)
            cols.append(effect)
        assert np.array_equal(*cols)
        records.append([scale(t.mean(cols[0])) for t in trials])
    assert all(abs(a - c) > 10**7 for a, c in zip(*records))
    return records


def run(mounted=False):
    b.clock.r.quiet()
    data, g = b.support.source(mounted)
    h, m = b.clock.input_sphere()
    assert sorted(map(sorted, h.edges)) == sorted(map(sorted, g.edges))
    (n, p), (n14, p14) = b.words(data)
    trials = [Trial(m, (n, p), [F(1, 81)] * 81)]
    for duty in (2, 1):
        w = b.clock.weight(duty)
        trials.append(Trial(m, (n14, p14), [w[k] for k in b.clock.KEYS]))
    assert g.has_edge(b.clock.PATH[-1], 54)
    charges = np.vstack([p, p14])
    for j in PORTS:
        actual = fields(m, charges + b.charge((), (j,)))
        for t in (PILOT, X, Y):
            unit = calibrate(m, t, j)
            assert np.array_equal(actual - unit, fields(m, charges - loose(t)))
    gap = []
    for i in [0, 1, 15, 16]:
        r = (i * loose(X).astype(object) + (16 - i) * loose(Y).astype(object)) * F(
            1, 16
        )
        v = [t.gap(r) for t in trials]
        assert all((z > 0) == (i < 8) for z in v[1:])
        gap.append(dict(weight_X_16=i, gaps_x1e9=list(map(scale, v))))
    a = loose(PILOT) + b.charge((), (17,))
    assert F(b.square(m, a), 18 * m.den) < F(9, 10)
    return dict(
        release=data["release"],
        manifest_sha256=b.support.MANIFEST,
        source_sha256=b.support.HASH,
        index_sha256=b.clock.launch.PIN,
        order=["13", "14 full", "14 half"],
        ports=PORTS,
        pilot=PILOT,
        pilot_complete_x1e9=[
            scale(F(b.square(m, loose(PILOT) + b.charge((), (j,))), 18 * m.den))
            for j in PORTS
        ],
        lower_bound_x1e9=[t.bound() for t in trials],
        X=X,
        Y=Y,
        positive_minus_neutral=gap,
        positive_shift_x1e9=[t.translation(p14) for t in trials[1:]],
        end_effects_N_P_x1e9=two_ends(m, trials[1:]),
        sweep=scan(m, trials),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = json.dumps(run(args.archive), indent=2) + "\n"
    dest = HERE / "result.json"
    if args.write:
        dest.write_text(out)
    assert dest.read_text() == out
    print("Reproduced charged calibrations and all separated standards.")
