"""Bound the two payment rates on the full reciprocal graph by integer residuals."""

from pathlib import Path
import sys
from fractions import Fraction

HERE = Path(__file__).resolve().parent
SCALE = 10**13


def enclosures(mesh):
    near = mesh.near.tolist()
    sink = mesh.sink
    ids = [u for u in range(sink) if mesh.active[u]]
    assert len(ids) == 6426
    assert all(
        v == sink or (u % 2 != v % 2 and near[v].count(u) == 1)
        for u in ids
        for v in near[u]
    )
    seen = {135}
    todo = [135]
    while todo:
        for v in near[todo.pop()]:
            if v != sink and v not in seen:
                seen.add(v)
                todo.append(v)
    assert seen == set(ids) and any(sink in near[u] for u in ids)
    # Approximate solutions by relaxation. Only the final integer inequalities matter.
    edges = [(u, *near[u]) for u in ids]

    def solve(source):
        g = [0] * (sink + 1)
        work = [
            (u, i, j, k, SCALE if source in (None, u) else 0) for u, i, j, k in edges
        ]
        for _ in range(330):
            for u, i, j, k, target in work:
                diff = target + g[i] + g[j] + g[k] - 3 * g[u]
                g[u] += (19 * diff + 15) // 30
        err = max(
            abs(target + g[i] + g[j] + g[k] - 3 * g[u]) for u, i, j, k, target in work
        )
        return g, err

    z, err = solve(None)

    assert min(z) >= 0 and err < SCALE
    bound = (max(z) + SCALE - err - 1) // (SCALE - err)
    assert bound == 233 and all(
        z[u] < v * (SCALE - err) for u, v in ((170, 190), (135, 180), (44, 213))
    )

    def column(source):
        g, residual = solve(source)

        return [(v - residual * bound, v + residual * bound) for v in g]

    return column(135), column(170)


def check():
    sys.path.insert(0, str(HERE.parents[8]))
    from opening import prepare

    b, a = enclosures(prepare(202, seed=1477))
    floors = {
        0: 10378,
        5: 10427,
        12: 10061,
        14: 10846,
        25: 9767,
        27: 10008,
        29: 11033,
        31: 11041,
        44: 9348,
        46: 10599,
        50: 11714,
        71: 10722,
    }
    assert len(set(floors.values())) == 12
    for s, k in floors.items():
        assert 0 < k * a[s][1] < 10000 * b[s][0]
        assert 10000 * b[s][1] < (k + 1) * a[s][0]
        assert not k <= 11500 <= k + 1
    assert 393 * SCALE < 1000 * a[44][0]
    assert 1000 * b[44][1] < 368 * SCALE
    # Conservative obstruction on a finite prefix, including all outside readers.
    n, t = 640000, 50000
    r = Fraction(368, 393)
    e = 40 * (720 + 760 * r) + 5 * 46
    assert n * Fraction(393, 1000) - 760 >= 2 + 5 * t
    entries = 6 * 213 * n + 24 * 6426 * 233
    assert entries == 853854192
    assert 5 * (46 - 40 * r) * (t * t // 4) > e * t + 26 * entries
    print(
        "12 disjoint B/A intervals. At 44 even all readers fail by", n, "unit grants."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
