"""Enclose the grounded work ranges on the two actual marked-clock survey charts.

SciPy proposes a Green barrier and ten columns. Acceptance uses integer
residuals, a maximum principle and outward-rounded rational square roots.
"""

from collections import deque
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.sparse import csr_matrix, eye
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
SCALE = 10**12


def sqrt_interval(lo, hi):
    assert 0 < lo <= hi
    lower, upper = (isqrt(x.numerator * SCALE**2 // x.denominator) for x in (lo, hi))
    return F(lower, SCALE), F(upper + 1, SCALE)


def calibration(width):
    cut, ids, _, _ = LAB["prepare"](width, 1, "direct")
    graph = cut.near[: cut.a.sink]
    size = len(graph)
    for sense, arm in ((1, "mirror"), (-1, "direct"), (-1, "mirror")):
        other, names, _, _ = LAB["prepare"](width, sense, arm)
        assert names == ids and np.array_equal(graph, other.near[: other.a.sink])
        del other
    inland = graph < size
    row, port = np.nonzero(inland)
    adjacency = csr_matrix(
        (np.ones(len(row), dtype=np.int64), (row, graph[row, port])), shape=(size, size)
    )
    assert (adjacency - adjacency.T).nnz == 0
    reached = set(map(int, np.flatnonzero(~inland.all(axis=1))))
    frontier = deque(reached)
    while frontier:
        for v in graph[frontier.popleft()]:
            if v != size and int(v) not in reached:
                reached.add(int(v))
                frontier.append(int(v))
    assert len(reached) == size
    path = np.array([ids[u] for u in LAB["COAST"]])
    assert len(path) == len(set(path)) == 10
    assert all(v in graph[u] for u, v in zip(path, path[1:]))

    lap = 3 * eye(size, dtype=np.int64, format="csr") - adjacency
    rhs = np.zeros((size, len(path) + 1), dtype=np.int64)
    rhs[:, 0] = 1
    rhs[path, np.arange(1, len(path) + 1)] = 1
    guess = splu(lap.astype(float).tocsc()).solve(rhs.astype(float))
    rounded = np.rint(SCALE * guess)
    assert np.max(np.abs(rounded)) < 10**15
    integer = rounded.astype(np.int64)
    # Each row involves at most six unit summands counting multiplicity;
    # the checked magnitude also bounds every intermediate int64 result.
    tested = lap @ integer
    lower = int(tested[:, 0].min())
    assert lower > 0 and np.all(integer[:, 0] > 0)
    green_norm = F(int(integer[:, 0].max()), lower)
    residual = int(np.max(np.abs(SCALE * rhs[:, 1:] - tested[:, 1:])))
    col_error = green_norm * residual / SCALE
    assert green_norm < 69 and col_error < F(14, 10**11)
    tab = integer[path, 1:]
    entries = {}
    for i, j in [*zip(range(9), range(1, 10)), (0, 9), (0, 8)]:
        d = F(int(tab[i, i] + tab[j, j] - tab[i, j] - tab[j, i]), SCALE)
        assert d - 4 * col_error > F(13, 20)
        entries[i, j] = sqrt_interval(d - 4 * col_error, d + 4 * col_error)
    for end in (9, 8):
        edges = [entries[i, i + 1] for i in range(end)]
        route = (sum(e[0] for e in edges), sum(e[1] for e in edges))
        chord = entries[0, end]
        for label, interval in (("routed", route), ("chord", chord)):
            print(
                width,
                "V-W" if end == 9 else "V-S",
                label,
                tuple(round(float(v), 11) for v in interval),
            )
    print(
        width,
        "registers",
        size,
        "Green row-sum bound",
        float(green_norm),
        "column error",
        float(col_error),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for collar in (8, 9):
        calibration(collar)
    eta = F(16 * 69, 20000) / F(13, 20)
    squared_length_cap = (1 + eta) / (1 - eta)
    assert squared_length_cap == F(1763, 1487)
    assert squared_length_cap * F(75, 56) ** 2 < F(15, 7)
