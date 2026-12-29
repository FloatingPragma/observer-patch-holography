"""Verify independently priced hands, funding, and the full local signed difference."""


def signed(x):
    return (x + 1) % 3 - 1


def check(data, route, steps, ids, rows, q, forms):
    j = data["start"]
    path = data["path"]
    assert path == route[j : j + len(path)]

    def decode(sample, u):
        cost, (uf, vf, w, r, issue, got) = sample
        assert cost in (0, 1) and issue > 0 and ids[uf] == u
        k = w & 7
        v = rows[u][k]
        if vf is None:
            assert v == 6452 and r is None and got is None
        else:
            assert (
                ids[vf] == v
                and (r & 7) == 3 + sorted(rows[v]).index(u)
                and r >> 3 == w >> 3
                and got > 0
            )
        return 2 - cost, k

    def value(u, n, k):
        return signed(q[u] * n + sum(q[u] - q.get(v, 0) for v in rows[u][:k]))

    base = {int(u): decode(s, int(u)) for u, s in data["quiet"].items()}
    assert set(base) == set(path) and all(n == 1 for n, k in base.values())
    current = dict(base)
    total = len(base)
    for i, v in enumerate(path):
        if i:
            u = path[i - 1]
            n, k = current[u]
            assert n == 2 and steps[j + i - 1][2] & 7 == k
            current[u] = 1, (k + 1) % 3
        assert current[v][0] == 1
        current[v] = 2, current[v][1]
        cuts = data["cuts"][str(i)]
        assert set(map(int, cuts)) == (set(path) if i in (0, len(path) - 1) else {v, u})
        for key, s in cuts.items():
            assert decode(s, int(key)) == current[int(key)]
            if int(key) == v:
                assert s[1] == steps[j + i]
        delta = {t: signed(value(t, *current[t]) - value(t, *base[t])) for t in base}
        assert {t: n for t, n in delta.items() if n} == ({v: q[v]} if q[v] else {})
        if not q[v]:
            assert all(not forms[t] for t in path)
        total += len(cuts)
    return total
