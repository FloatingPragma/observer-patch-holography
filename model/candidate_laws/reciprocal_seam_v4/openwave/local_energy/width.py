"""Minimum extra independent seam pairs losing the local neighbour test."""

from itertools import combinations, product
from math import comb, lcm, prod

import numpy as np
import sympy as sp

from ...research.free_records.box import cli
from ...source import RELEASE, check_chart
from ..joint_field.vacuum import source

BASE = ((10, 11), (10, 13))

P = 1000003


def chart_data():
    c = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    d = np.zeros((len(c.seams), c.faces), dtype=np.int64)
    for j, face in enumerate(c.curl):
        for i, x in face.items():
            d[i, j] = x
    assert all(sorted(e[e != 0]) in ([], [-1, 1]) for e in d)
    t = [1 / (9 * a) for a in c.areas]
    scale = lcm(*(v.denominator for v in t))
    weights = np.array([int(x * scale) for x in t])
    assert c.faces == 27 and len(c.seams) == 105 and scale == 976140
    assert max(weights) <= scale and sp.isprime(P)
    matrix = (d.T @ d) * weights
    vectors = np.stack([d, d @ matrix.T], axis=1)
    return c, vectors, scale


def reduce(g):
    # Schur complement of a successful 2x2 pivot, modulo P.
    a, b, d = map(int, (g[0, 0], g[0, 1], g[1, 1]))
    det = (a * d - b * b) % P
    assert det
    inv = np.array([[d, -b], [-b, a]]) * pow(det, -1, P) % P
    y = g[2:, :2]
    return (g[2:, 2:] - (y @ inv % P) @ y.T) % P


def pivots(g):
    return (
        g[::2, ::2].diagonal() * g[1::2, 1::2].diagonal() - g[::2, 1::2].diagonal() ** 2
    ) % P


def screen(vectors, start):
    a = vectors[start].reshape(2 * len(start), -1) % P
    g = reduce(reduce(a @ a.T % P))
    failed = [[], [], []]
    for i, t in enumerate(pivots(g)):
        if not t:
            failed[0].append((i,))
            continue
        r = reduce(g[2 * i :, 2 * i :])
        for j, u in enumerate(pivots(r)):
            if not u:
                failed[1].append((i, i + j + 1))
                continue
            z = reduce(r[2 * j :, 2 * j :])
            failed[2].extend(
                (i, i + j + 1, int(i + j + k + 2))
                for k in np.flatnonzero(pivots(z) == 0)
            )
    return failed


def read(mounted=False):
    setup = check_chart(mounted)
    c, vectors, scale = chart_data()
    base = [c.index[e] for e in BASE]
    pools = {}
    bridges = 0
    for i in range(len(vectors)):
        edge = tuple(np.flatnonzero(vectors[i, 0]))
        if edge:
            pools.setdefault(edge, []).append(i)
        else:
            bridges += 1
    groups = [pool for pool in pools.values() if not set(base).intersection(pool)]
    start = base + [pool[0] for pool in groups]
    assert len(start) == len(pools)
    failed = screen(vectors, start)
    # A failed prefix can stop enumeration only after exact verification
    # that the transverse columns themselves are already dependent.
    deficient = set()
    exceptions = []
    for group in failed:
        for trial in group:
            ix = base + [start[i + 2] for i in trial]
            d = vectors[ix]
            if sp.Matrix(d[:, 0]).rank() < len(ix):
                deficient.add(trial)
                continue
            assert len(trial) == 3
            for subset in product(*(groups[i] for i in trial)):
                links = base + list(subset)
                x = vectors[links]
                full = sp.Matrix(np.hstack([x[:, i].T for i in (0, 1)]))
                n = len(links)
                full[:, n:] /= scale
                assert full[:, :n].rank() == n
                null = full.nullspace()
                assert len(null) == 1
                exceptions.append(
                    dict(
                        extra=[list(c.seams[j]) for j in subset],
                        rank=int(full.rank()),
                        relation=[str(v) for v in null[0]],
                    )
                )
    stats = []
    for count in range(4):
        independent = total = 0
        for trial in combinations(range(len(groups)), count):
            if any(
                part in deficient
                for k in range(1, count + 1)
                for part in combinations(trial, k)
            ):
                continue
            independent += 1
            total += prod(len(groups[i]) for i in trial)
        stats.append(
            dict(
                extra=count,
                raw=comb(len(vectors) - 2, count),
                independent=total,
                distinct=independent,
                modular_flags=0 if not count else len(failed[count - 1]),
                losses=0 if count < 3 else len(exceptions),
            )
        )
    assert len(exceptions) == 2
    return dict(
        release=RELEASE,
        manifest_sha256=setup["manifest_sha256"],
        seed=setup["seed"],
        base=list(map(list, BASE)),
        bridges=bridges,
        directions=len(start),
        scale=scale,
        prime=P,
        counts=stats,
        losses=exceptions,
    )


if __name__ == "__main__":
    cli(read, __file__)
