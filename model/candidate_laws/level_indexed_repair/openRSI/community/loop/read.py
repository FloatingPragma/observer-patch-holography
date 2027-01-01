"""Check both conditioning experiments and directional readings on one release."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from gzip import decompress
from hashlib import sha256
import json
from math import gcd
from operator import itemgetter
from pathlib import Path

HERE = Path(__file__).resolve().parent
N = 1566624
SKIP = 512
RING = (0, 1, 2, 3, 4, 5)
NEIGHBOURS = {3: (2, 4, 12), 6: (1, 7, 8)}
EXTRA = (0, 1, 5)
CORE = range(15)
XYZ = range(3)


def chart():
    r = json.loads((HERE / "orders.json").read_bytes())
    assert (r["level"], r["seed"], r["priority"]) == (202, 1492, False)
    ids = r["ids"]
    assert ids == [0, 3, 10, 25, 12, 5, 8, 19, 21, 36, 23, 40, 42, 14, 29, 7, 18, 9, 2]
    assert (
        r["stock"] == [1] * 18 + [76000001]
        and r["inlet_entrances"] == 1698139
        and r["overlaps"] == 0
    )
    d = [[ids.index(j) if j != r["sink"] else 19 for j in line] for line in r["doors"]]
    slots = [
        {ids.index(j): k + 3 for k, j in enumerate(line) if j >= 0}
        for line in r["incoming"]
    ]
    edges = [(i, (i + 1) % 6) for i in RING] + [
        (1, 6),
        (6, 7),
        (6, 8),
        (8, 9),
        (2, 10),
        (10, 11),
        (3, 12),
        (5, 13),
        (13, 14),
        (0, 15),
        (15, 16),
        (16, 17),
        (17, 18),
    ]
    for i, row in enumerate(d):
        peers = sorted(a + b - i for a, b in edges if a == i or b == i)
        assert len(row) == 3 and sorted(j for j in row if j < 19) == peers == sorted(
            slots[i]
        )
    return d, slots, r


def compare_two(d, seen, weights):
    # Positions. The last nine doors include eight specified exits.
    for target, choices in [(5, [12]), (15, [2, 12])]:
        pays = [target, 0, 1, 12, 3, 4, 7] + [19] * 8

        def possible(v):
            pays[3] = v
            code = sum(
                row.index(dst) * w
                for row, dst, w in zip(d[:15], pays, weights, strict=True)
            )
            return seen[code]

        assert sorted(v for v in d[3] if possible(v)) == choices


def reports(d, slots, r):
    blob = decompress((HERE / "reports.gz").read_bytes())
    assert (
        sha256(blob).hexdigest()
        == "ad861ecf6dee9ff0c8df675ee517a571d9cbaf1a6aa519c001a7fb0782d05b1e"
    )
    tapes = []
    pos = 0
    for i in CORE:
        size = int.from_bytes(blob[pos : pos + 4], "little")
        w = blob[pos + 4 : pos + 4 + size]
        pos += 4 + size
        assert sha256(w).hexdigest() == r["all_tapes"][i]
        tapes.append(iter(w))
    assert pos == len(blob)
    last = [(k - 1) % 3 for k in r["first"][:15]]
    weights = [3**i for i in CORE]
    code = sum(x * y for x, y in zip(last, weights, strict=True))
    seen = bytearray(3**15)
    # At each centre retain only the local reports and the three
    # other workers needed to trace a possible return around the ring.
    x = Counter()
    y = Counter()
    left = itemgetter(3, 2, 4, 12, *EXTRA)
    right = itemgetter(6, 1, 7, 8, *EXTRA)
    used = set()
    initial = None
    for k in range(r["inlet_entrances"]):
        if k == SKIP:
            assert len(used) == 15
            initial = last.copy()
            for start in CORE:
                v = start
                path = set()
                while v < 15:
                    assert v not in path
                    path.add(v)
                    v = d[v][last[v]]
        if SKIP <= k < SKIP + N:
            assert not seen[code]
            seen[code] = 1
            x[left(last)] += 1
            y[right(last)] += 1
        if k == SKIP + N:
            assert last == initial
        u, v = 15, 0
        while v < 15:
            if k < SKIP:
                used.add(v)
            assert next(tapes[v]) == slots[v][u]
            z = next(tapes[v])
            assert z == (last[v] + 1) % 3
            code += weights[v] * (z - last[v])
            last[v] = z
            u, v = v, d[v][z]
    assert all(next(w, None) is None for w in tapes)
    assert sum(seen) == x.total() == y.total() == N
    compare_two(d, seen, weights)
    return {3: x, 6: y}, last


def work(d, slots, r, last):
    # Recover the full work response to each purchased column from differences
    # between matched records. Inlet funding includes the observed feeder returns.
    tests = r["purchases"]
    assert [t[0] for t in tests] == [-1, 0, 1, 2, 3, 4, 6, 7, 8, 12, 0]
    response = {}
    for index, (j, paid, counts) in enumerate(tests):
        assert len(counts) == 19 and all(
            len(row) == 6 and min(row) >= 0 for row in counts
        )
        for u, row in enumerate(counts):
            direct = (paid if u == 0 else 0) + (N if j > 0 and u == j else 0)
            assert sum(row[:3]) == sum(row[3:]) + direct
            if u < 15:
                q, z = divmod(sum(row[:3]), 3)
                assert row[:3] == [q + ((k - last[u] - 1) % 3 < z) for k in XYZ]
            for v, s in slots[u].items():
                assert row[s] == counts[v][d[v].index(u)]
        inlet = paid + counts[0][slots[0][15]]
        if index == 0:
            assert inlet == 1
            base = counts
            continue
        delta = [[counts[i][t] - base[i][t] for t in XYZ] for i in CORE]
        if index == len(tests) - 1:
            assert paid == tests[1][1] - 1
            assert inlet == N - 1 and sum(len(set(z)) != 1 for z in delta) == 9
            print(
                "Control, net inlet",
                inlet,
                "unequal turns",
                sum(len(set(z)) != 1 for z in delta),
            )
            continue
        assert inlet == N + 1 and all(len(set(z)) == 1 for z in delta)
        response[j] = [
            row[0] - (response[0][i] if j else 0) for i, row in enumerate(delta)
        ]
        assert all(
            3 * response[j][i] - sum(response[j][v] for v in d[i] if v < 15)
            == N * (i == j)
            for i in CORE
        )
    assert gcd(N, response[0][0]) == 1
    assert all(response[j][k] == response[k][j] for j in response for k in response)
    return {
        c: [
            [
                F(response[j][i] - response[c][i] - response[j][c] + response[c][c], N)
                for j in ns
            ]
            for i in ns
        ]
        for c, ns in NEIGHBOURS.items()
    }


def cofactor(g):
    def entry(i, j):
        a, b = (i + 1) % 3, (i + 2) % 3
        p, q = (j + 1) % 3, (j + 2) % 3
        return g[a][p] * g[b][q] - g[a][q] * g[b][p]

    return [[entry(i, j) for j in XYZ] for i in XYZ]


def counts(d, c, hist):
    ns = NEIGHBOURS[c]
    m = Counter()
    cf = Counter()
    naive = Counter()
    marked = Counter()
    blocked = Counter()
    menu = Counter()
    wrong = 0
    for reports, n in hist.items():
        pay = {i: d[i][door] for i, door in zip((c, *ns, *EXTRA), reports, strict=True)}
        primary = ns.index(pay[c])
        paths = []
        local = []
        for i, v in enumerate(ns):
            local.append(i if pay[v] == c else primary)
            if i == primary:
                paths.append(i)
                continue
            # Follow the directed last issues until reaching the centre or
            # leaving the branch. The latter path reaches it via its own payee.
            u = v
            while u in pay and pay[u] != c:
                u = pay[u]
            paths.append(ns.index(u) if u in pay else primary)
        assert all(paths[k] == k for k in paths)
        for j in XYZ:
            m[paths[j], j] += n
            naive[local[j], j] += n
        wrong += n * (paths != local)
        marks = {i for i in XYZ if paths[i] == i}
        marked[len(marks)] += n
        if len(marks) == 3:
            for i in XYZ:
                cf[i, i] += n
        elif len(marks) == 2:
            (i,) = set(XYZ) - marks
            cf[i, i] += n
            cf[i, paths[i]] -= n
        k = 4 - len(marks)
        missing = tuple(i for i in XYZ if paths[i] != primary and paths[i] != i)
        assert len(missing) <= 1
        if missing:
            blocked[missing[0]] += n
        menu[k - len(missing)] += n
    return m, cf, naive, wrong, marked, blocked, menu


def volume(d):
    a = [[F(3 * (i == j) - (j in d[i])) for j in CORE] for i in CORE]
    det = F(1)
    for j in CORE:
        p = a[j][j]
        assert p > 0
        det *= p
        for i in range(j + 1, 15):
            f = a[i][j] / p
            a[i] = [x - f * y for x, y in zip(a[i], a[j], strict=True)]
    assert det == N


SCALE = 10**15


def series(x):
    return 2 * sum(x**k / k for k in range(1, 32, 2))


LOG2 = series(F(1, 3))


@cache
def log_lower(n):
    k = n.bit_length() - 1
    assert 1 <= n <= N and k <= 20
    return int(SCALE * (k * LOG2 + series(F(n - 2**k, n + 2**k))))


def entropy(hist, extra, uniform=False):
    groups = defaultdict(Counter)
    for r, n in hist.items():
        groups[r[1:4], extra(r)][r[0]] += n
    result = 0
    for row in groups.values():
        if uniform:
            assert len(set(row.values())) == 1
        result += sum(n * (log_lower(row.total()) - log_lower(n)) for n in row.values())
    return result


def decimal(z):
    # Absolute error < 10^-12 in conditional entropy.
    a = F(z, N * SCALE)
    e = F(1, 10**12)
    lo = int((a - e) * 10**9)
    assert lo == int((a + e) * 10**9)
    return lo


def check(c, d, h, g):
    m, cf, naive, wrong, marked, blocked, menu = counts(d, c, h)
    co = cofactor(g)
    for i in XYZ:
        assert sum(g[i]) == 1
        for j in XYZ:
            assert m[i, j] == N * g[i][j] and cf[i, j] == N * co[i][j]
    v = N * sum(g[0][j] * co[0][j] for j in XYZ)
    q = N * sum(co[i][i] for i in XYZ)
    assert v == marked[3] == 242208
    assert q == marked[2] + 3 * v == (1478112 if c == 3 else 1481250)
    assert blocked == ({0: 7040, 1: 7040} if c == 3 else {})
    assert wrong == sum(blocked.values())
    assert (m == naive) == (c == 6)
    assert naive[2, 0] - naive[0, 2] == wrong // 2
    assert menu == {1: v + wrong, 2: marked[2] - wrong, 3: marked[1]}
    near = entropy(h, lambda r: None)
    single = [entropy(h, lambda r: r[4] == k) for k in XYZ]
    more = [entropy(h, itemgetter(k)) for k in (5, 6)] + [
        entropy(h, lambda p: p[4] == 1 and p[6] == 0)
    ]
    assert [decimal(z) for z in more] == (
        [733630654, 733600992, 733022234] if c == 3 else [733453068] * 3
    )
    remote = entropy(h, itemgetter(4))
    bit = entropy(h, lambda r: r[4] == (0 if d[NEIGHBOURS[c][0]][r[1]] == c else 1))
    full = entropy(h, lambda r: r[4:], uniform=True)
    assert abs(full - sum(n * log_lower(k) for k, n in menu.items())) < N * 1000
    # Exact equality of conditional distributions in each merged cell.
    panels = defaultdict(Counter)
    for r, n in h.items():
        panels[r[1:5]][r[0]] += n
    for (a, b, e, t), row in panels.items():
        test = 0 if d[NEIGHBOURS[c][0]][a] == c else 1
        if t != test and (other := panels.get((a, b, e, 3 - t - test))):
            assert all(row[k] * other.total() == other[k] * row.total() for k in XYZ)
    pattern = [decimal(z) for z in [near, *single, remote, bit, full]]
    assert pattern == (
        [733973826, 733526118, 733527931, 733635688, 733153026, 733153026, 728035583]
        if c == 3
        else [733453068] * 7
    )
    print(
        c,
        "V and Q times N",
        int(v),
        int(q),
        "blocked",
        wrong,
        "entropy x 1e9, floored",
        pattern,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    d, slots, r = chart()
    volume(d)
    hs, last = reports(d, slots, r)
    g = work(d, slots, r, last)
    for c, h in hs.items():
        check(c, d, h, g[c])
