"""Exact grounded additive meters on complete reference spheres, using only integers."""

from functools import cache
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LEVELS = runpy.run_path(str(HERE.parents[2] / "levels.py"))


@cache
def neighbours(level, home):
    return tuple(LEVELS["door"](level, 2 * home, k)[0] // 2 for k in range(3))


def geometry(level):
    size = 20 * 4**level
    protected = LEVELS["protected"](level)
    drains = {h for h in range(139, size, 257) if h not in protected}
    if not drains:
        drains = {max(set(range(size)) - protected)}
    graph = {h: neighbours(level, h) for h in range(size) if h not in drains}
    return graph, drains


def add(a, b, c, d):
    """Bit masks of the 1 and 2 coordinates of a sum modulo three."""
    vacant1 = ~(a | b)
    vacant2 = ~(c | d)
    return (a & vacant2) | (c & vacant1) | (b & d), (b & vacant2) | (d & vacant1) | (
        a & c
    )


def kernel(graph):
    homes = sorted(graph)
    index = {u: i for i, u in enumerate(homes)}
    pivots = {}
    for u in homes:
        a = sum(1 << index[v] for v in graph[u] if v in index)
        b = 0
        while a | b:
            col = ((a | b) & -(a | b)).bit_length() - 1
            if col not in pivots:
                pivots[col] = (a, b) if a >> col & 1 else (b, a)
                break
            c, d = pivots[col]
            a, b = add(a, b, d, c) if a >> col & 1 else add(a, b, c, d)
    result = []
    for free in sorted(set(range(len(homes))) - pivots.keys()):
        x, y = 1 << free, 0
        for j in sorted(pivots, reverse=True):
            a, b = pivots[j]
            dot = (
                (a & x).bit_count()
                + (b & y).bit_count()
                - (a & y).bit_count()
                - (b & x).bit_count()
            ) % 3
            if dot == 1:
                y |= 1 << j
            if dot == 2:
                x |= 1 << j
        mode = {h: ((x >> j) & 1) - ((y >> j) & 1) for j, h in enumerate(homes)}
        assert all(sum(mode.get(v, 0) for v in row) % 3 == 0 for row in graph.values())
        result.append(mode)
    return result


def compact_extensions(level, graph, basis, rebased):
    """Dimension of small modes surviving zero extension on the two named embeddings."""
    width = 4**level
    pairs = {}
    conditions = []

    def is_collector(h):
        return LEVELS["drains"](202, 2 * h)

    for h in graph:
        new = (h // width) * 4**202 + h % width if rebased else h
        if is_collector(new):
            conditions.append([m[h] % 3 for m in basis])
        for v in neighbours(202, new):
            pairs.setdefault(v, []).append(h)
    for v, old_homes in pairs.items():
        if not is_collector(v):
            conditions.append([sum(m[h] for h in old_homes) % 3 for m in basis])
    pivots = {}
    for row in conditions:
        for j, c in enumerate(row):
            if not c:
                continue
            if j not in pivots:
                pivots[j] = [(c * x) % 3 for x in row]
                break
            row[:] = [(x - c * y) % 3 for x, y in zip(row, pivots[j], strict=True)]
    return len(basis) - len(pivots)


def longest(graph, q, sign):
    """All simple paths of the equal-coefficient two-lane working graph."""
    adjacency = {
        2 * h + j: [2 * v + 1 - j for v in graph[h] if v in q and q[v] == sign]
        for h in graph
        if q[h] == sign
        for j in (0, 1)
    }
    best = []

    def extend(path, seen):
        nonlocal best
        if len(path) > len(best):
            best = path.copy()
        for v in adjacency[path[-1]]:
            if v in seen:
                continue
            seen.add(v)
            path.append(v)
            extend(path, seen)
            path.pop()
            seen.remove(v)

    for u in adjacency:
        extend([u], {u})
    return best


def short_witness(level, graph, basis):
    # Coefficients in the displayed solver's free-column basis, and home paths.
    examples = (
        ((1, 1, 0, 1), (5, 9, 15), (4, 3, 10)),
        ((0, 1, 0, 2), (44, 25, 27), (21, 30, 31)),
        ((0, 1, 1, 0), (36, 8, 11), (22, 28, 31)),
        ((1, 0, 0, 0, 0, 0, 0, 0, 0, 0), (20, 328, 331), (8, 132, 176)),
    )
    weights, plus, minus = examples[level]
    q = {
        h: sum(c * m[h] for c, m in zip(weights, basis, strict=True)) % 3 for h in graph
    }
    assert all(sum(q.get(v, 0) for v in vs) % 3 == 0 for vs in graph.values())
    for sign, path in [(1, plus), (2, minus)]:
        assert len(set(path)) == 3 and all(q[h] == sign for h in path)
        assert all(v in graph[u] for u, v in zip(path, path[1:]))
    return plus, minus


def study():
    for a in range(3):
        for b in range(3):
            c = (a + b) % 3
            assert add(int(a == 1), int(a == 2), int(b == 1), int(b == 2)) == (
                int(c == 1),
                int(c == 2),
            )
    four = None
    for level, dimension in enumerate((4, 4, 4, 10, 1)):
        graph, drains = geometry(level)
        basis = kernel(graph)
        assert len(basis) == dimension
        extensions = [compact_extensions(level, graph, basis, r) for r in [False, True]]
        assert extensions == [0, 0]
        print(
            f"Level {level}: {len(graph)} working homes, {len(drains)} collectors, rank {len(graph) - dimension}, one-lane nullity {dimension}, 202 zero-extension dimensions {extensions}."
        )
        if level < 4:
            short_witness(level, graph, basis)
        if level == 4:
            (q,) = basis
            assert q[6] == 1 and sum(bool(x) for x in q.values()) == 3426
            four = graph, drains, q
    return four


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    graph, _, q = study()
    for s in (-1, 0, 1):
        print(s, longest(graph, q, s))
