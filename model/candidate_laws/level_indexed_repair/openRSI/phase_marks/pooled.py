"""Two work measurements with a deliberately unfinished exposure."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "doors.py"))
IDS = D["IDS"]
HALVES = ((19, 8, 21, 3), (40, 23, 38, 10))
OUT, INNER, DONORS = (19, 40), (8, 23), (21, 38, 10, 3)
PANELS = (OUT, INNER, OUT + INNER)
NEAR = {
    u: tuple((IDS + (42,))[j] for j in row)
    for u, row in zip(IDS, D["LINKS"], strict=True)
}


def read(s, sites):
    return tuple(sum(x >= 3 for x in bytes.fromhex(s[IDS.index(u)])) for u in sites)


def indexed(rows, sites):
    return tuple(read(row, sites) for row in rows)


def design():
    table, _ = D["alphabet"]()
    step = {}
    for h in table.values():
        g = (0, 0, 0, 0, 0, 1, 0, 0)
        k, z = D["advance"](h, g)
        step[h] = (k, tuple(x - int(i == 5) for i, x in enumerate(z)))
    prior = {}
    terminal = {}
    for sites in PANELS:
        pre, post = {}, {}
        n = 32 if sites == OUT else 24
        for h in step:
            k, word = h, []
            for _ in range(72):
                k, p = step[k]
                word.append(tuple(p[IDS.index(i)] for i in sites))
            pre[tuple(word)] = k
            phase = tuple(h[IDS.index(i)] for i in sites)
            post[phase, tuple(word[:n])] = h
        assert len(pre) == len(post) == 2080
        prior[sites], terminal[sites] = pre, post
    return prior, terminal, table


def turns(n, h, k):
    q, r = divmod(n + h - k, 3)
    assert r == 0
    return q


def work(before, after, sites, measured, peers=None):
    """Recover issues from receipts and the two ends of each payment cycle."""
    h, k = (dict(zip(IDS, x, strict=True)) for x in (before, after))
    clocks = dict(zip(sites, measured, strict=True))

    def prefix(u, v):
        j = NEAR[u].index(v)
        return int(k[u] > j) - int(h[u] > j)

    def issues(u, t):
        return 3 * t + k[u] - h[u]

    # For either reader fix the turn numbers of the four unfunded sites.
    t = {u: turns(r, h[u], k[u]) for u, r in clocks.items()}
    pair = []
    for a, b, p, q in HALVES:
        if b not in t:
            t[b] = clocks[a] - prefix(b, a)
            clocks[b] = issues(b, t[b])
        r = t[b] + prefix(b, a)
        if a not in t:
            t[a] = turns(r, h[a], k[a])
            clocks[a] = r
        assert clocks[a] == r
        pair.append(clocks[b] - t[a] - prefix(a, b) - prefix(p, b) - prefix(q, b))

    def correction(u):
        return k[u] - h[u] - sum(prefix(v, u) for v in NEAR[u] if v != 42)

    halves = []
    for i, (_, b, p, q) in enumerate(HALVES):
        halves.append(
            3 * pair[i] - 2 * t[b] - pair[1 - i] + correction(p) + correction(q)
        )
        if peers is not None:
            t[p] = peers[i] - prefix(p, b)
            t[q] = pair[i] - t[p]
    profile = None
    if peers is not None:
        profile = tuple(
            3 * t[u] + correction(u) - sum(t[v] for v in NEAR[u] if v != 42)
            for u in DONORS
        )
        assert halves == [profile[0] + profile[3], profile[1] + profile[2]]
    return halves, profile, clocks


def forecast(tables, sites, prior, observed, post, r, peers=None):
    before = tables[0][sites][prior]
    phase = tuple(
        (before[IDS.index(u)] + v) % 3 for u, v in zip(sites, observed, strict=True)
    )
    n = 32 if sites == OUT else 24
    after = tables[1][sites][phase, post[:n]]
    halves, profile, clocks = work(before, after, sites, observed, peers)
    halves[1] -= r
    if profile is not None:
        a, b, c, d = profile
        profile = [a, b, c - r, d]
    return halves, profile, clocks


def silent(prior, table):
    # A grant to the named worker reaches collection with no working recipient.
    h = table[640, 1]
    probe = (0, 0, 0, 0, 0, 1, 0, 0)
    for i in range(5):
        for u in (21, 38, 3) if i == 0 else (10,) if i == 4 else ():
            g = tuple(int(x == u) for x in IDS)
            k, paid = D["advance"](h, g)
            assert paid == g and NEAR[u][h[IDS.index(u)]] == 42
            # If the first new probe overlaps that unit, all other sites
            # have the same counts and the same next doors after clearance.
            for j in range(8):
                p = tuple(int(v == j) for v in range(8))
                a, na = D["advance"](k, p)
                b, nb = D["advance"](h, tuple(x + y for x, y in zip(g, p, strict=True)))
                assert a == b and nb == tuple(x + y for x, y in zip(na, g, strict=True))
        h, counts = D["advance"](h, probe)
        for z, w in zip(counts, prior[i], strict=True):
            assert sum(c < 3 for c in bytes.fromhex(w)) == z
    assert prior[4] == ["", "", "", "", "", "01", "", ""]


def check():
    tables = design()
    digest = "97d281612c329c37bb33665a6139d1f1b05c967dec862d8e101543a0830bfb7b"
    data = D["loads"](HERE / "pooled.json.gz", digest)
    meter = run_path(str(HERE / "balance_meter.py"))
    assert [key for key, *_ in data] == [
        [pr, 0, 0, 0, 113, 118] for pr in (False, True)
    ]
    for key, prior, cases in data:
        assert [r for r, *_ in cases] == [40, 41, 40, 41, 48, 49, 48, 49]
        assert len(prior) == 72
        silent(prior, tables[2])
        assert (
            tables[0][OUT][indexed(prior, OUT)] == tables[2][(640 + 72 * 483) % 1040, 1]
        )
        reports = []
        for r, truth, marks, record, post in cases:
            assert len(post) == 72 - r
            w = meter["T"]["decode"](key, record)
            peers = w[8].count(21), w[23].count(38)
            outer = read(record, OUT)
            inner = read(record, INNER)
            suffix = indexed(post, OUT + INNER)
            reports.append((outer, inner, peers, suffix))
            for sites in PANELS:
                if len(post) < (32 if sites == OUT else 24):
                    continue
                halves, profile, clocks = forecast(
                    tables,
                    sites,
                    indexed(prior, sites),
                    read(record, sites),
                    indexed(post, sites),
                    r,
                    None if sites == OUT else peers,
                )
                a, b, c, d = truth
                assert halves == [a + d, b + c]
                if sites != OUT:
                    assert profile == truth
                assert tuple(clocks[u] for u in OUT + INNER) == outer + inner
            # At the first interruption unfinished work is positive.
            paid = 0
            for u, j in zip(IDS, marks, strict=True):
                paid += w[u][:j].count(-42)
            assert sum(marks) > 0 and paid < sum(truth)
            assert tuple(sum(1 if x < 0 else -1 for x in w[u]) for u in DONORS) == (
                truth[0],
                truth[1],
                truth[2] + r,
                truth[3],
            )
        for i in (0, 2, 4, 6):
            a, b = reports[i : i + 2]
            assert a[:3] == b[:3] and a[3][:-1] == b[3]
        for i in (0, 2):
            assert reports[i][0] == (11, 14)
        for i in (4, 6):
            assert reports[i][:3] == ((11, 17), (35, 50), (12, 14))
        for a, b in zip(*[reports[i][3] for i in (1, 3)], strict=True):
            assert a[:2] == b[:2]
        assert reports[5] == reports[7]
        assert [reports[i][-1][-1][:2] for i in (0, 2)] == [(0, 1), (0, 0)]
        assert [reports[i][-1][-1][2:] for i in (4, 6)] == [(0, 1), (1, 1)]
        for i in (0, 7):
            assert cases[1][3][i] == cases[3][3][i]
            assert [row[i] for row in cases[1][4]] == [row[i] for row in cases[3][4]]
        assert cases[5][3][IDS.index(23)] != cases[7][3][IDS.index(23)]
        print(key, "both terminal thresholds met. All shorter controls tied.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
