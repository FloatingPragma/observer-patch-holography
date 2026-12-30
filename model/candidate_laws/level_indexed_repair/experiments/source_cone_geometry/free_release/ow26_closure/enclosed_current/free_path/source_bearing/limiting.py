"""Certify every source-pair bearing with both ends of the common ingress grounded."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
FORK = run_path(str(HERE / "forks.py"))
SCALE = 2**48


def with_collector(panel):
    names = panel["names"]
    n = len(names)
    assert len(set(names)) == n and panel["sink"] not in names
    near = [list(row) for row in panel["near"]]
    assert len(near) == n and all(len(row) == 3 for row in near)
    near.append([u for u, row in enumerate(near) for v in row if v == n])
    assert all(
        near[v].count(u) == row.count(v) for u, row in enumerate(near) for v in row
    )
    edges = [(u, v) for u, row in enumerate(near) for v in row]
    ii, jj = zip(*edges, strict=True)
    adjacency = coo_matrix(
        (np.ones(len(edges)), (ii, jj)), shape=(n + 1, n + 1)
    ).tocsc()
    lap = diags([len(row) for row in near], format="csc", dtype=float) - adjacency
    return dict(zip(names, range(n), strict=True)), near, lap


def pinned_measure(near, lap, pins):
    live = [u for u in range(len(near)) if u not in pins]
    solve = splu(lap[live][:, live].tocsc()).solve

    def integer_proposal(rhs, scale):
        full = [0] * len(near)
        for u, value in zip(live, solve(rhs), strict=True):
            full[u] = int(round(scale * value))
        return full

    def residual(full, u):
        return len(near[u]) * full[u] - sum(full[v] for v in near[u])

    # A strictly positive comparison barrier also rules out a disconnected
    # component without access to the pins. All validation below is integer.
    barrier = integer_proposal(np.ones(len(live)), 2 + max(map(len, near)))
    assert min(barrier[u] for u in live) > 0
    assert min(residual(barrier, u) for u in live) >= 1
    index = {u: i for i, u in enumerate(live)}

    @lru_cache(maxsize=None)
    def certify(s, t):
        rhs = np.zeros(len(live))
        rhs[index[s]], rhs[index[t]] = 1, -1
        column = integer_proposal(rhs, SCALE)
        err = max(
            abs(residual(column, u) - SCALE * ((u == s) - (u == t))) for u in live
        )

        def interval(u):
            return tuple(
                Fraction(column[u] + sign * err * barrier[u], SCALE) for sign in (-1, 1)
            )

        return interval

    return certify


def sign(interval):
    lo, hi = interval
    if lo == hi == 0:
        return 0
    assert lo > 0 or hi < 0, "Increase certificate precision to resolve this bearing."
    return 1 if lo > 0 else -1


def report():
    forks, omitted, panels = FORK["first_forks"]()
    counters = defaultdict(Counter)
    results = {}
    for level, panel in panels.items():
        ix, near, lap = with_collector(panel)
        prepared = {}
        for case, (a, j, u, v) in forks.items():
            key, _, _, s, t = case
            if key.split("/")[0] != level:
                continue
            pins = tuple(sorted((ix[a], ix[j])))
            if pins not in prepared:
                prepared[pins] = pinned_measure(near, lap, pins)
            get = prepared[pins](ix[s], ix[t])
            bounds = (get(ix[u]), get(ix[v]))
            signs = tuple(map(sign, bounds))
            assert tuple(i == 0 for i in signs) == (u == a, v == a)
            counters[level][signs] += 1
            if case in FORK["CASES"]:
                assert signs == FORK["CASES"][case][1]
                results[case] = bounds
    assert len(results) == len(FORK["CASES"])
    assert len(forks) == sum(t.total() for t in counters.values())
    print("Omissions", dict(omitted))
    for lv, counts in counters.items():
        print(lv, dict(sorted(counts.items())))
    for case, intervals in sorted(results.items()):
        print(
            case, [(round(float(lo), 7), round(float(hi), 7)) for lo, hi in intervals]
        )
    return counters


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    report()
