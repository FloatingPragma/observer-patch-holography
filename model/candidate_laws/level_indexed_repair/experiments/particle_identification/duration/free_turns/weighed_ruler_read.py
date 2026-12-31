"""What transit times can the calibrated network and the work lengths share?"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import pairwise
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "weighed_time.py"))
R, N, K = W["R"], W["N"], W["K"]
PPM = 10**6
EXTREME = {
    6: (28158, [32676943, 32676940, 32674355, 32674358, 32674353, 32676936]),
    12: (15396, [32674318, 32674313, 32676880, 32676887, 32676882,
                 32674317, 32674328, 32674335, 32674330, 32674315]),
}


def purchases():
    data = R["load"]("weighed_ruler.json.gz",
                     "68c01fe0c790867337614299e0de5aeff1204e9a86534acea4a9537c72ca69e8")
    chart = {int(k): pair for k, pair in data["chart"].items()}
    reference = W["archive"]()["chart"]
    old = R["load"]("bond.json.gz", "528d173c1248b95cd4238e9143caff463e65e33235765082def9c3e8f5fa4fd1")
    runs = old["0"]["runs"]
    parked = runs[f"flight/{N}/9"]
    flying = runs["flight/0/9"]
    assert not parked["books"] and parked["sink"] == flying["sink"]+1
    sites = {}
    for key, (balance, door) in parked["residents"].items():
        assert balance == 1 and flying["residents"][key] == [1+int(int(key) == N), door]
        assert chart[int(key)] == reference[key]
        sites[int(key)] = door
    assert len(sites) == len(flying["residents"]) == 122
    path = R["follow"](chart, flying["books"], N)
    replies = [i for i, contact in enumerate(pairwise(path), 1) if contact == (K, N)]
    assert len(path) == 1093 and len(replies) == 9
    edges = {tuple(sorted(e)) for e in pairwise(path[replies[-2]:replies[-1]+1])}
    assert len(edges) == 163 and {u for e in edges for u in e} == set(sites)
    assert set(data["panels"]) == {f"{d}/{u}" for d in (6, 12) for u in sites}
    for dose in (6, 12):
        counts = {}
        for buyer in sites:
            books = data["panels"][f"{dose}/{buyer}"]
            R["local_clocks"](chart, books)
            assert str(buyer) in books
            counts[buyer] = Counter()
            for name, tape in books.items():
                u = int(name)
                balance = int(u in sites) + dose*int(u == buyer)
                for op in bytes.fromhex(tape):
                    if op < 3:
                        if u in sites and counts[buyer][u] == 0:
                            assert op == sites[u]
                        counts[buyer][u] += 1
                        balance -= 1
                    else:
                        balance += 1
                    assert balance >= 1
                assert balance == 1
        yield dose, {(u, v): counts[u][u]+counts[v][v]-counts[u][v]-counts[v][u]
                     for u, v in edges}


def hexagons(edges):
    """Enumerate simple rings once, starting at their least address."""
    adj = defaultdict(set)
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)

    def visit(path):
        if len(path) == 6:
            if path[0] in adj[path[-1]] and path[1] < path[-1]:
                yield path
            return
        for v in sorted(adj[path[-1]]):
            if v > path[0] and v not in path:
                yield from visit(path+[v])

    for first in sorted(adj):
        yield from visit([first])


def weights(num, ring):
    return [num[tuple(sorted(e))] for e in pairwise(ring+ring[:1])]


def equalities(num, dose):
    """Solve the alternating-sum conditions without presupposing monotonicity."""
    basis, ordered = {}, []
    count = 0
    for ring in hexagons(num):
        count += 1
        seq = weights(num, ring)
        a, b = sorted(seq[::2]), sorted(seq[1::2])
        small, large = sorted((a, b))
        if a != b and all(x <= y for x, y in zip(small, large, strict=True)):
            ordered.append(seq)
        diff = Counter(a)
        diff.subtract(b)
        row = {j: Fraction(v) for j, v in diff.items() if v}
        while row:
            j = max(row)
            pivot = row[j]
            if j not in basis:
                basis[j] = {k: v/pivot for k, v in row.items()}
                break
            for k, v in basis[j].items():
                row[k] = row.get(k, 0) - pivot*v
                if row[k] == 0:
                    del row[k]
    assert count == 42
    assert len(ordered) == {6: 22, 12: 28}[dose]
    assert ordered[0] == {6: [11, 13, 12, 11, 11, 11], 12: [24, 24, 20, 23, 24, 25]}[dose]
    levels = set(num.values())
    assert levels == {6: {8, 10, 11, 12, 13, 14}, 12: set(range(20, 27))}[dose]
    # The all-ones vector on nonmaximal levels spans the remaining nullspace.
    assert len(basis) == len(levels)-2
    assert all(max(levels) not in row and sum(row.values()) == 0 for row in basis.values())
    largest = {e for e, value in num.items() if value == max(levels)}
    degree = Counter(v for e in num for v in e)
    assert len(largest) == {6: 2, 12: 1}[dose]
    assert all(min(degree[x], degree[y]) == 1 for x, y in largest)
    return largest


def check_error(num, dose):
    """One loop certifies the lower bound. Node potentials attain the upper."""
    lower, loop = EXTREME[dose]
    upper = lower+1
    lo = {n: isqrt(n*10**24) for n in set(num.values())}
    hi = {n: x + int(x*x < n*10**24) for n, x in lo.items()}
    legs = weights(num, loop)
    assert max(sum((PPM-lower)*lo[n] for n in legs[i::2]) -
               sum((PPM+lower)*hi[n] for n in legs[1-i::2]) for i in (0, 1)) > 0

    # Find potentials whose differences meet even the inward-rounded limits.
    bounds = []
    for (u, v), n in num.items():
        if u % 2:
            u, v = v, u
        assert u % 2 == 0 and v % 2 == 1
        bounds.extend([(v, u, (PPM+upper)*lo[n]), (u, v, -(PPM-upper)*hi[n])])
    x = {u: 0 for edge in num for u in edge}
    for _ in x:
        for u, v, delta in bounds:
            x[v] = min(x[v], x[u]+delta)
    assert all(x[v]-x[u] <= delta for u, v, delta in bounds)


def main():
    leaves = []
    for dose, num in purchases():
        leaves.append(equalities(num, dose))
        check_error(num, dose)
    assert leaves[0].isdisjoint(leaves[1])
    print("Fixed handling forces equal transit times on every nonmaximal work length.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
