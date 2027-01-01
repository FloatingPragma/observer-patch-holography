"""Exact limiting calendar for the ten Level 4 intake books. No optimization library."""
from collections import deque
from functools import cache
from itertools import permutations
from pathlib import Path
from runpy import run_path

LAW = Path(__file__).resolve().parents[2]
G = run_path(str(LAW / "experiments/particle_identification/echo_comparison/rounds/calendars.py"))
ZERO = (0,)*6
# Coefficients from constant through degree five, modulo X^6 + D(X).
D = (-64, -136, -124, -58, -11, 3)
BASE = 10**15
LO, HI = 4389141635660029, 4389141635660030
P = {
    194: (64, 136, 108, 32, 0, 4),
    50: (64, 120, 82, 21, 7, 5),
    0: (0, 0, 16, 34, 20, 2),
    25: (0, 0, 0, 0, 16, 2),
    7: (0, 0, 0, 16, 18, 2),
    8: (0, 32, 84, 74, 8, 0),
    32: (-128, -240, -164, -24, 26, 12),
    200: (128, 304, 316, 170, 38, -6),
}
W = (
    (64, 136, 108, 32, 0, 4),
    (0, 64, 144, 128, 48, 0),
    (0, -16, 0, 48, 32, 0),
    (0, 32, 72, 64, 24, 0),
    (0, 32, 80, 56, 8, 0),
    (0, 32, 72, 64, 24, 0),
    (0, -16, -40, -32, 0, 8),
    (128, 272, 244, 106, 14, -6),
)


def scale(p, n):
    return tuple(x*n for x in p)


def times_root(p):
    return tuple(a-p[-1]*b for a, b in zip((0,)+p[:-1], D))


@cache
def add(p, q):
    return tuple(a+b for a, b in zip(p, q))


@cache
def neg(p):
    return scale(p, -1)


@cache
def positive(p):
    if p == ZERO:
        return False
    low = sum(x*(LO if x >= 0 else HI)**k*BASE**(5-k) for k, x in enumerate(p))
    if low > 0:
        return True
    high = sum(x*(HI if x >= 0 else LO)**k*BASE**(5-k) for k, x in enumerate(p))
    assert high < 0, "uncertified polynomial sign"
    return False


def check_loops(col):
    def sextic(t):
        return sum(x*t**k*BASE**(6-k) for k, x in enumerate(D+(1,)))

    assert sextic(LO) < 0 < sextic(HI)
    assert all(map(positive, W)) and all(map(positive, P.values()))
    dual = dict.fromkeys(P, ZERO)
    arrows = set()
    for loop, w in zip(G["LOOPS"], W, strict=True):
        total = ZERO
        for (u, i, j), (v, k, _) in zip(loop, loop[1:]+loop[:1]):
            assert col[u, v][j] >= i
            arrows.add((u, i, v, j))
            gap = k-j
            total = add(total, scale(P[v] if gap >= 0 else times_root(P[v]), gap))
            dual[v] = add(dual[v], scale(w if gap >= 0 else times_root(w), gap))
        assert total == ZERO
    assert set(dual.values()) == {ZERO}
    return arrows


def chart(cuts, col, periods, arrows):
    # A close earlier on the same book has a lower date. For an increase
    # of a foreign mark add a weak arrow. Dropping backward edges yields
    # the graph in which a strict linear extension will break all ties.
    graph = {(u, i): [] for u in periods for i in range(1, len(cuts[u]))}
    degree = dict.fromkeys(graph, 0)
    for u, p in periods.items():
        assert positive(p)
        for i in range(1, len(cuts[u])-1):
            graph[u, i].append(((u, i+1), p))
            degree[u, i+1] += 1
            graph[u, i+1].append(((u, i), neg(times_root(p))))
    for u, v in permutations(periods, 2):
        for j, i in enumerate(col[u, v]):
            if j and i > col[u, v][j-1]:
                graph[u, i].append(((v, j), ZERO))
                degree[v, j] += 1

    queue = deque(x for x in graph if degree[x] == 0)
    visited = 0
    while queue:
        x = queue.popleft()
        visited += 1
        for y, w in graph[x]:
            if w == ZERO or positive(w):
                degree[y] -= 1
                if degree[y] == 0:
                    queue.append(y)
    assert visited == len(graph) == 12722

    dates = dict.fromkeys(graph, ZERO)
    queue = deque(sorted(graph, key=lambda x: x[1]))
    pending = set(graph)
    steps = 0
    while queue:
        x = queue.popleft()
        pending.remove(x)
        steps += 1
        assert steps < 100000
        for y, w in graph[x]:
            t = add(dates[x], w)
            if positive(add(t, neg(dates[y]))):
                dates[y] = t
                if y not in pending:
                    queue.append(y)
                    pending.add(y)
    assert sum(map(len, graph.values())) == 95189
    for x in graph:
        for y, w in graph[x]:
            assert not positive(add(add(dates[x], w), neg(dates[y])))
    for u, i, v, j in arrows:
        assert dates[u, i] == dates[v, j]
    assert cuts[0][1434:1438] == [3425, 3426, 3427, 3428]
    gap = [add(dates[0, j+1], neg(dates[0, j])) for j in range(1434, 1437)]
    assert gap == [times_root(periods[0]), periods[0], periods[0]]
    print(len(graph), "closes,", sum(map(len, graph.values())), "bounds,", len(arrows), "forced ties")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cuts, col = G["books"]()
    arrows = check_loops(col)
    assert len(arrows) == 28
    periods = {u: scale(p, 10**6) for u, p in P.items()}
    for u in (151, 781):
        periods[u] = scale(P[25], G["PERIOD"][u])
    assert periods.keys() == cuts.keys()
    chart(cuts, col, periods, arrows)
    print("Strictly feasible above the positive root in", LO, HI, "over", BASE)
