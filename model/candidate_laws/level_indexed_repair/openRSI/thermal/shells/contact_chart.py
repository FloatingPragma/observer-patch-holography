"""A unit contact chart derived by following six-sided faces."""

CENTER = 1338
DOSES = (1024, 16384)
RINGS = (4, 6, 8, 10)
E = ((2, 0), (-1, 1), (-1, -1))


def add(a, b, s=1):
    return (a[0] + s * b[0], a[1] + s * b[1])


def chart(links, c, depth):
    X = {c: (0, 0)}

    def place(u, x):
        assert X.setdefault(u, x) == x

    for v, e in zip(links[c], E, strict=True):
        place(v, e)
    from itertools import combinations

    d = {c: 0}
    curr = [c]
    for i in range(depth):
        nxt = []
        for u in curr:
            for v in links[u]:
                if v not in d:
                    d[v] = i + 1
                    nxt.append(v)
            if i + 3 > depth:
                continue
            for v, w in combinations(links[u], 2):
                A = add(X[v], X[u], -1)
                B = add(X[w], X[u], -1)
                C = add(A, B)
                ((p, q, r),) = [
                    (p, q, r)
                    for p in links[v]
                    if p != u
                    for r in links[w]
                    if r != u
                    for q in links[p]
                    if q in links[r] and q not in (u, w, v)
                ]
                place(p, add(X[v], C))
                place(q, add(X[p], B))
                place(r, add(X[w], C))
        curr = nxt
    d = {u: i for u, i in d.items() if i < depth}
    X = {u: x for u, x in X.items() if u in d}
    assert len(set(X.values())) == len(X)
    assert X.keys() == d.keys()
    for u, x in X.items():
        if d[u] < depth - 1:
            assert {add(X[v], x, -1) for v in links[u]} == {
                (a * (-1) ** d[u], b * (-1) ** d[u]) for a, b in E
            }
    return X, d


def norm(x):
    a, b = x
    assert (a * a + 3 * b * b) % 4 == 0
    return (a * a + 3 * b * b) // 4


def disk(links):
    X, d = chart(links, CENTER, 20)
    donors = sorted(u for u, x in X.items() if norm(x) == 3)
    launch = sorted(u for u, x in X.items() if norm(x) in {r * r for r in RINGS})
    assert len(donors) == 6 and len(launch) == 15 and len(X) == 571
    return X, d, donors, launch
