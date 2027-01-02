"""Full-bank envelope comparisons through the pre-reply G decision at S3."""

from pathlib import Path
from collections import Counter, defaultdict
from dataclasses import replace
from runpy import run_path

dep = run_path(str(Path(__file__).resolve().with_name("stamps.py")))
OLD, K, trials = dep["OLD"], dep["K"], dep["trials"]


def execute(make, a, seats, rev, arch, word):
    b = make(a)
    u, c, z, h, v, d, w = seats[:7]
    op = word[0]
    moves = []
    offered = []
    symbolic = defaultdict(list)

    def send(pays, ordinary=False):
        off = Counter()
        for j in pays:
            k = (int(b.hand[j]) + off[j]) % 3
            q = int(b.near[j, k])
            off[j] += 1
            moves.append((j, q))
            if (j, q) == (h, z):
                offered.append(int(b.page[h, 4]))
            symbolic[j].append(k)
            if q != b.a.sink:
                symbolic[q].append(3 + list(b.priority[q]).index(j))
        if ordinary:
            b.advance(limit=1, reverse=rev)
        else:
            OLD["mounted"](K, b, pays)

    for t in range(12):
        limits = {}
        if t == 10 or (t == 6 and op in "TJ"):
            limits[z] = 2
        if t == 10 or (t == 6 and op in "LJ"):
            limits[w] = 1
        mark = len(b.words(z))
        markw = len(b.words(w))
        send(OLD["permissions"](b, t % 2, limits), t not in (6, 7, 10, 11))
        if (
            t == 7
            and op in "TJ"
            and 3 + list(b.priority[z]).index(c) in b.words(z)[mark:] % 8
        ):
            send((z, h))
        if (
            t == 7
            and op in "LJ"
            and 3 + list(b.priority[w]).index(d) in b.words(w)[markw:] % 8
        ):
            send((w, c))
    for j, p in symbolic.items():
        assert bytes(p) == bytes(b.words(j) % 8)
    cuts, books, _ = arch[word]
    for j, q in enumerate(seats):
        assert bytes(b.words(q) % 8) == bytes.fromhex(books[j])[: cuts[12][j]]
    return b, offered[-1], [edge for edge in moves if edge[1] != a.sink]


def trace(moves, z):
    """All static labels, all possible designated sources and symbolic pages."""
    anc = {}
    clk = defaultdict(dict)
    pages = defaultdict(dict)

    def ids(j):
        return anc.get(j, frozenset((j,)))

    obs = []
    for h, v in moves:
        if z in (h, v):
            obs.append((h, v, ids(h), dict(clk[h]), tuple(pages[h])))
        before = ids(v)
        anc[v] = before | ids(h)
        for q, stamp in clk[h].items():
            clk[v][q] = max(clk[v].get(q, 0), stamp)
        clk[v][v] = clk[v].get(v, 0) + 1
        if anc[v] != before:
            pages[v][v, clk[v][v], before, anc[v]] = True
        pages[v].update(pages[h])
    return obs, tuple(pages[z])


def shadow(f, t, h, v):
    """A difference hidden by H's own prior seal, for arbitrary masks."""
    if f == t:
        return
    (extra,) = set(t) - set(f)
    assert tuple(x for x in t if x != extra) == f
    j, n, pre, post = extra
    assert (j, n) == (v, 7) and h in pre
    cur = frozenset((h,))
    for _, _, a, b in sorted(
        (row for row in t[: t.index(extra)] if row[0] == h), key=lambda r: r[1]
    ):
        assert a == cur
        cur = b
        if cur == post:
            return
    raise AssertionError("Missing earlier H original")


def check():
    stats = Counter()
    for key, i, make, a, seats, rev, arch in trials():
        u, c, z, h, v, d, w = seats[:7]
        tags = (
            (1610, 1998, 1974, 1744) if a.level == 5 else (65210, 65166, 62726, 64146)
        )
        loc = {2 * int(home): 2 * j for j, home in enumerate(a.names)}
        sources = [loc[t] for t in tags]
        assert sources[1] == v and a.active[sources].all()
        mask = a.mask.copy()
        mask[sources] = (1, 2, 4, 8)
        a = replace(a, sources=sources, mask=mask)
        runs = {op: execute(make, a, seats, rev, arch, op + "G") for op in "FTLJ"}
        for op, (b, _, _) in runs.items():
            receipts = [
                int(o) // 8
                for o in b.words(w)
                if int(o) % 8 == 3 + list(b.priority[w]).index(c)
            ]
            assert len(receipts) == 3
            x = int(not (receipts[-1] & 8))
            assert x == ((i in (14, 54)) if op in "FT" else (i in (1, 3)))
            stats["W from C"] += 1
            if key.endswith("/1"):
                author = (int(b.page[z, 0]) & 0xFFFFFFFF) - 1
                assert author in (v, h)
                y = int(author == h)
                assert y == ((i in (3, 54)) if op in "FL" else (i in (1, 14)))
                stats["B from retained page"] += 1
        f, t = runs["F"], runs["T"]
        assert bytes(f[0].words(z)) == bytes(t[0].words(z))
        (F, p), (T, q) = [trace(moves, z) for _, _, moves in (f, t)]
        marks = set()
        start = None
        for r, s in zip(F, T, strict=True):
            assert r[:3] == s[:3]
            d = {j for j in r[3].keys() | s[3].keys() if r[3].get(j) != s[3].get(j)}
            assert d <= {v} and not d.intersection((0, a.bea))
            if d:
                pair = r[3][v], s[3][v]
                marks.add(pair)
                if start is None:
                    start = r[:2]
        assert start == (h, z) and marks == {(6, 5 if i in (1, 14) else 7)}

        stats["mask and default reader collisions"] += 1
        blind = i in (3, 54) and key.endswith("/0")
        assert (f[1] != t[1]) == (not blind)
        assert (f[0].page[z, 0] != t[0].page[z, 0]) == (not blind)
        if blind:
            for r, s in zip(F, T, strict=True):
                shadow(r[4], s[4], h, v)
            shadow(p, q, h, v)
            stats["all pages equal"] += 1
        else:
            stats["fixed tag separations"] += 1
    assert tuple(
        stats[k]
        for k in (
            "W from C",
            "B from retained page",
            "mask and default reader collisions",
            "all pages equal",
            "fixed tag separations",
        )
    ) == (96, 48, 24, 6, 18)
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
