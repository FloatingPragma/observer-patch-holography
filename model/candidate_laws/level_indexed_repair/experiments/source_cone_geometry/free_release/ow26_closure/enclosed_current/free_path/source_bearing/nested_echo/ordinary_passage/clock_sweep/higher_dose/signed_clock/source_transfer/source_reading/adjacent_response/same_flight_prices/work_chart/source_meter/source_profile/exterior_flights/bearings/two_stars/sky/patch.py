"""Bound a three-direction work Gram matrix from contacts paid in both directions."""

from collections import Counter
from fractions import Fraction as Q
import gzip
from itertools import combinations
import json
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
CENTER, AXES = 18, (7, 35, 9)
LEFT, RIGHT, ROUTED = "3,3,0,0,0", "4,1,1,0,0", "4,0,1,0,1"


def paid_graph():
    archive = json.loads(gzip.decompress((HERE.parent / "repeated/books.json.gz").read_bytes()))
    roster = archive["roster"]
    arms = {name: case["train"] for name, case in archive["pairs"].items()}
    assert set(arms) == {LEFT, RIGHT, ROUTED} and arms[LEFT] == arms[ROUTED]
    shared = []
    for name, arm in arms.items():
        counts = Counter()
        sky = []
        credit = arm["opening18"]
        assert len(arm["shots"]) == 128
        for j, shot in enumerate(arm["shots"]):
            buyer = (7, 20)[j % 2]
            assert shot["grant"][::2] == [buyer, 1]
            outgoing, incoming = Counter(), Counter()
            first = None
            for home, word in shot["books"].items():
                for op in bytes.fromhex(word):
                    assert 0 <= op < 6
                    peer = roster[home][op // 3][op % 3]
                    if op < 3:
                        if peer == 6452:  # Collector. No bilateral ticket.
                            continue
                        outgoing[int(home), peer] += 1
                    else:
                        incoming[peer, int(home)] += 1
                        if int(home) == CENTER:
                            credit += 1
                            if first is None:
                                first = (peer, credit)
            assert incoming == outgoing
            assert credit == shot["credit18"]
            if j < 2:
                sky.append(first)
            counts.update(incoming)
        assert sky == ([(35, 56), (9, 58)] if name == RIGHT else [(7, 54), (9, 58)])
        shared.append({(u, v) for u, v in counts if counts[v, u]})
    # No connection inferred just because two homes were listed as neighbours.
    common = set.intersection(*shared)
    adjacent = {}
    for u, v in common:
        adjacent.setdefault(u, set()).add(v)
    keep = set()
    todo = {CENTER}
    while todo:
        u = todo.pop()
        keep.add(u)
        todo.update(adjacent[u] - keep)
    assert adjacent[CENTER] == set(AXES)
    assert all(0 < len(adjacent[u]) <= 3 and u not in adjacent[u] for u in keep)
    return {u: adjacent[u] for u in keep}


def work_matrix(graph, grounded):
    """Exact contrast response by sparse symmetric elimination on [L B; B' 0]."""
    pins = {u for u, peers in graph.items() if len(peers) < 3} if grounded else {CENTER}
    assert pins and not pins.intersection(AXES)
    live = set(graph) - pins
    labels = (-1, -2, -3)
    rows = {i: {} for i in (*live, *labels)}
    for u in live:
        rows[u][u] = Q(len(graph[u]))
        for v in graph[u] & live:
            rows[u][v] = Q(-1)
    for a, home in zip(labels, AXES):
        rows[a][home] = rows[home][a] = Q(1)
        if CENTER in live:
            rows[a][CENTER] = rows[CENTER][a] = Q(-1)
    while live:
        u = min(live, key=lambda i: (len(rows[i]), i))
        live.remove(u)
        links = rows.pop(u)
        pivot = links.pop(u)
        assert pivot > 0
        for i, x in links.items():
            del rows[i][u]
            factor = x / pivot
            for j, y in links.items():
                new = rows[i].get(j, 0) - factor * y
                if new:
                    rows[i][j] = new
                else:
                    rows[i].pop(j, None)
    return [[-rows[i].get(j, Q(0)) for j in labels] for i in labels]


def positive(a):
    assert all(a[i][j] == a[j][i] for i in range(3) for j in range(3))
    x, y, z = (a[i][i] for i in range(3))
    p, q, r = a[0][1], a[0][2], a[1][2]
    return x > 0 and x*y > p*p and x*y*z + 2*p*q*r > x*r*r + y*q*q + z*p*p


def bounds(low, high, i, j):
    """Bound M_ij, rounding the square root upward with integer arithmetic."""
    mid = (low[i][j] + high[i][j]) / 2
    rad2 = (high[i][i] - low[i][i]) * (high[j][j] - low[j][j]) / 4
    scale = 10**12
    rad = Q(1 + isqrt(int(rad2 * scale**2)), scale)
    assert rad**2 > rad2 and mid > rad
    return mid - rad, mid + rad


def check():
    graph = paid_graph()
    print("Homes, reciprocal pairs, homes with an open port",
          len(graph), sum(map(len, graph.values()))//2, sum(len(x) < 3 for x in graph.values()))
    assert (len(graph), sum(map(len, graph.values())), sum(len(x) < 3 for x in graph.values())) == (229, 618, 54)
    low = work_matrix(graph, True)
    high = work_matrix(graph, False)
    assert positive(low) and positive(high)
    gap = [[high[i][j] - low[i][j] for j in range(3)] for i in range(3)]
    # The three axes exhaust the centre's ports, so both matrices fix (1,1,1).
    assert all(sum(row) == 1 for a in (low, high) for row in a)
    assert all(sum(row) == 0 for row in gap)
    assert gap[0][0] > 0 and gap[0][0]*gap[1][1] > gap[0][1]**2
    print("Diagonal brackets", [(float(low[i][i]), float(high[i][i])) for i in range(3)])
    assert low[0][0] > high[1][1]
    # Each entry may have this much further absolute error, in the same units.
    error = Q(1, 5000)
    shifted = [[low[i][j] - (3*error if i == j else 0)
                for j in range(3)] for i in range(3)]
    assert positive(shifted)
    targets = {(0, 1): (227, 268), (0, 2): (170, 226), (1, 2): (228, 270)}
    for i, j in combinations(range(3), 2):
        a, b = bounds(low, high, i, j)
        start, stop = [Q(x, 1000) for x in targets[i, j]]
        assert a > error and min(low[i][i], low[j][j]) > error
        assert (a - error)**2 > start**2 * (high[i][i] + error) * (high[j][j] + error)
        assert (b + error)**2 < stop**2 * (low[i][i] - error) * (low[j][j] - error)
        print(AXES[i], AXES[j], "cosine strictly between", start, "and", stop)
    return low, high


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
