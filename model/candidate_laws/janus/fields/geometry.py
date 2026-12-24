"""Order and incidence checks. No larger actuator or new law."""

from collections import Counter
from heapq import heappush, heappop
import json
from .readings import decode, distance, HERE

from ...hinge.screen import Screen


def dependencies(g, T):
    """Directed reply, receipt and collection dependencies in home-major order."""
    for h, row in enumerate(g):
        for t in range(1, T + 1):
            a = h * T + t - 1
            if t <= 3:
                following = [a + 1, row[t - 1] * T + 3]
            elif t < T:
                following = [i * T + t for i in [h, *row]]
            else:
                following = []
            for b in following:
                yield a, b


def embedding(case, *, past=None):
    g = decode(case["seals"])
    d = distance(g)
    n = len(g)
    T = 4 + max(d[0].values())
    assert len(case["arrivals"]) == n
    for h, batches in enumerate(case["arrivals"]):
        assert len(batches) == T - 3 == 1 + max(d[h].values())
        for r, batch in enumerate(batches):
            assert sorted(batch) == [i for i in range(n) if d[h][i] == r]
    graph = [[] for _ in range(T * n)]
    for a, b in dependencies(g, T):
        diff = b % T - a % T
        assert diff > 0
        graph[a].append((b, diff))
        graph[b].append((a, diff))
    totals = Counter()
    min_gap = T * 100

    def smaller(i, u, j, v):
        if u == v:
            return False
        if v <= 3:
            return i == j
        if u <= 3:
            return min(d[j][s] for s in [i, *g[i][u - 1 :]]) <= v - 4
        return u + d[i][j] <= v

    for a in range(n * T):
        i, u = divmod(a, T)
        best = {a: 0}
        todo = [(0, a)]
        while todo:
            time, b = heappop(todo)
            if time != best[b]:
                continue
            for c, w in graph[b]:
                if c not in best or time + w < best[c]:
                    best[c] = time + w
                    heappush(todo, (best[c], c))
        assert len(best) == n * T
        for b, span in best.items():
            j, v = divmod(b, T)
            if v < u or (v == u and j <= i):
                continue
            delta = v - u
            ordered = smaller(i, u + 1, j, v + 1)
            if past is not None:
                assert ordered == bool(past[b] & (1 << a))
            if ordered:
                assert span == delta
                gap = delta * (T + 2) - span * (T + 1)
                totals["ordered"] += 1
            else:
                assert span >= delta + 2
                gap = span * (T + 1) - delta * (T + 2)
                totals["unrelated"] += 1
            assert gap >= 1
            min_gap = min(min_gap, gap)
    assert sum(totals.values()) == n * T * (n * T - 1) // 2
    return dict(
        n=n,
        T=T,
        vertices=n * T,
        edges=sum(map(len, graph)) // 2,
        **totals,
        denominator=T + 2,
        margin_numerator=min_gap,
    )


def addresses(L):
    K = 2**L
    faces = [((0, 0), (K, 0), (0, K))]

    def mid(p, q):
        return ((p[0] + q[0]) // 2, (p[1] + q[1]) // 2)

    for _ in range(L):
        updated = []
        for a, b, c in faces:
            x, y, z = mid(a, b), mid(b, c), mid(c, a)
            updated.extend(((a, x, z), (b, y, x), (c, z, y), (x, y, z)))
        faces = updated
    return {
        (sum(x for x, y in f), sum(y for x, y in f)): h for h, f in enumerate(faces)
    }


def limit(L):
    s = Screen(L)
    K = 2**L
    assert s.n_homes == 20 * K * K
    ix = addresses(L)
    pairs = {}
    for (x, y), index in ix.items():
        r = x % 3
        assert y % 3 == r and r in (1, 2)
        a, b = x // 3, y // 3
        corners = {(a + 1, b), (a, b + 1), (a + int(r == 2), b + int(r == 2))}
        for v in s.homes[index]:
            pairs[v] = pairs.get(v, corners) & corners
    assert all(pairs.values())

    def up(i, j):
        return ix[3 * i + 1, 3 * j + 1]

    def explore(origin, steps):
        D = {origin: 0}
        queue = [origin]
        for i in queue:
            if D[i] >= steps:
                continue
            for j in s.across[i]:
                if j not in D:
                    D[j] = D[i] + 1
                    queue.append(j)
        return D

    k = K // 8
    r = 2 * k
    centre = up(2 * k, 2 * k)
    x, y, xy, xmy = [
        up(2 * k + i, 2 * k + j) for i, j in ((k, 0), (0, k), (k, k), (k, -k))
    ]
    D = explore(centre, 2 * r)
    assert (D[x], D[y], D[xy], D[xmy]) == (r, r, 2 * r, r)
    disk = {i for i in D if D[i] <= r}
    moved = explore(x, r)
    seam = explore(up(2 * k, 0), r)
    assert any(i >= K * K for i in seam)
    assert len(seam) == len(disk) == len(moved) == 1 + 3 * r * (r + 1) // 2
    intersection = len(disk.intersection(moved))
    assert Counter(seam.values()) == Counter(
        {0: 1, **{i: 3 * i for i in range(1, r + 1)}}
    )
    diamond = sum(2 * r + 1 - 2 * D[i] for i in disk)
    assert diamond == (2 * r + 1) * (1 + r * (r + 1) // 2)
    return dict(
        K=K,
        homes=s.n_homes,
        hops=r,
        ball=len(disk),
        seam=len(seam),
        intersection=intersection,
        variance=len(disk) / s.n_homes,
        covariance=intersection / s.n_homes,
        diamond=diamond,
        size_ratio=diamond / (2 * r) ** 3,
        parallelogram_ratio=(D[xy] ** 2 + D[xmy] ** 2) / (2 * (D[x] ** 2 + D[y] ** 2)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    cases = json.loads((HERE / "books.json").read_text())["runs"]
    finite = [embedding(cases[i]) for i in (0, 2)]
    for row in finite:
        print(row)
    limits = []
    for level in range(3, 8):
        row = limit(level)
        print(row)
        assert row["parallelogram_ratio"] == 5 / 4
        assert row["intersection"] == 2 * (row["hops"] // 2) ** 2 + row["hops"] + 1
        limits.append(row)
    (HERE / "geometry.json").write_text(
        json.dumps(dict(orders=finite, limits=limits), indent=2) + "\n"
    )
