"""Funding histories consistent with specified readings, without grant labels."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOOK = run_path(str(HERE / "books.py"))
D = BOOK["D"]
IDS, LINKS = D["IDS"], D["LINKS"]
TURNS = (6, 18, 9, 9, 18, 39, 39, 6)
ADMISSIONS = (0, 0, 0, 0, 0, 1, 1, 0)


def verify(h, slots, side, lane, n):
    """Independent eight-book service, ending after the two empty visits."""
    slots = [slots[u] for u in IDS]
    balance = [x * n for x in ADMISSIONS]
    target, totals = D["advance"](h, balance)
    hands = list(h)
    words = [bytearray() for _ in IDS]
    idle = steps = 0
    while idle < 2:
        steps += 1
        assert steps <= 2 * sum(totals) + 2
        posts = [[] for _ in IDS]
        paid = False
        for i in range(8):
            if side[i] != lane:
                continue
            for _ in range(min(balance[i], 3)):
                paid = True
                door = hands[i]
                words[i].append(door)
                hands[i] = (door + 1) % 3
                balance[i] -= 1
                j = LINKS[i][door]
                if j != 8:
                    assert side[j] != lane
                    posts[j].append(slots[j].index(IDS[i]) + 3)
        for j, mail in enumerate(posts):
            words[j].extend(sorted(mail))
            balance[j] += len(mail)
        idle = 0 if paid else idle + 1
        lane ^= 1
    assert not any(balance) and target == tuple(hands)
    assert tuple(sum(b < 3 for b in w) for w in words) == totals
    return lane, tuple(map(bytes, words))


def graphs():
    orig = BOOK["archives"]()
    data = D["loads"](
        HERE / "bursts.json.gz",
        "580ed789164d5f43360bd77d4c19783694a652e85ac9f9f000d0c376093d0199",
    )
    prior = D["loads"](
        HERE / "cycles.json.gz",
        "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc",
    )
    assert [tuple(row[0]) for row in data] == BOOK["KEYS"]
    for (key, side, arcs), (old, _, cycles) in zip(data, prior, strict=True):
        assert key == old and side == [1, 0] * 4
        pr, _, _, c, _, _ = key
        slots = D["PLAN"]["slots"](pr)
        h = orig[tuple(key)]
        hands = [
            D["advance"](h, tuple(d * x for x in ADMISSIONS))[0] for d in range(41)
        ]
        start = (0, arcs[0][1])
        g = defaultdict(dict)
        reachable = {start}
        for d, s, n, t, raw in arcs:
            assert (d, s) in reachable and 1 <= n <= 40 - d
            end = d + n, t
            reachable.add(end)
            words = tuple(map(bytes.fromhex, raw))
            assert verify(hands[d], slots, side, s, n) == (t, words)
            assert n not in g[d, s]
            g[d, s][n] = end, words
        for v in reachable:
            assert set(g[v]) == set(range(1, 41 - v[0]))
        v = start
        for reference in cycles:
            v, words = g[v][1]
            assert list(map(bytes.hex, words)) == reference
        assert v[0] == 40
        yield c, pr, start, g


def follow(g, start, splits):
    books = [b""] * 8
    for k in splits:
        start, words = g[start][k]
        books = [a + b for a, b in zip(books, words, strict=True)]
    return tuple(books)


def marks(w, prev=None):
    return bytes(
        j == 1 and (w[i - 1] if i else prev) == 0 for i, j in enumerate(w) if j < 3
    )


def hits(w):
    return [i + 1 for i, x in enumerate(marks(w)) if x]


def fits(g, start, cap, question, indices=()):
    # Read the target in order along each path. Remember the preceding
    # contact for a mark which might straddle two admissions.
    dest = follow(g, start, (1,) * cap)

    def read(words, prev):
        if question == "marks":
            return (marks(words[5], prev),)
        if question == "payers":
            return tuple(bytes(x for x in words[i] if x >= 3) for i in indices)
        return tuple(words[i] for i in indices)

    ref = read(dest, None)
    paths = defaultdict(Counter)
    paths[start, (0,) * len(ref), None][0] = 1
    for v in sorted(g):
        if v[0] >= cap:
            break
        for tag in [t for t in paths if t[0] == v]:
            _, pos, prev = tag
            for n, (end, words) in g[v].items():
                if end[0] > cap:
                    continue
                w = read(words, prev)
                if not all(
                    r.startswith(a, p) for r, a, p in zip(ref, w, pos, strict=True)
                ):
                    continue
                after = words[5][-1] if question == "marks" else None
                loc = tuple(i + len(a) for i, a in zip(pos, w, strict=True))
                for k, b in paths[tag].items():
                    paths[end, loc, after][k + 1] += b
    return sum(
        (
            x
            for (v, p, _), x in paths.items()
            if v[0] == cap and p == tuple(map(len, ref))
        ),
        Counter(),
    )


def forecast(words, pr):
    slots = D["PLAN"]["slots"](pr)
    names = (*IDS, 42)
    w = {
        v: tuple(-names[LINKS[i][x]] if x < 3 else slots[v][x - 3] for x in words[i])
        for i, v in enumerate(IDS)
    }

    def gap(site, src, rank, dest):
        z = w[site]
        a = [j for j, y in enumerate(z) if y == src][rank - 1]
        b = z.index(dest, a + 1)
        return a, b, sum(y > 0 for y in z[a + 1 : b + 1])

    _, p, x = gap(23, 40, 1, 38)
    q, _, y = gap(8, 19, 3, 21)
    for u, v in ((23, 38), (38, 21), (21, 8)):
        k = w[u].index(-v, p + 1)
        n = w[u][:k].count(-v)
        p = [j for j, z in enumerate(w[v]) if z == u][n]
    return x, y, p + 1, q + 1


def check():
    for c, pr, start, g in graphs():
        assert start == (0, 1 - c)
        size = sum(map(len, g.values()))
        assert size == (956, 992)[c]
        singles = (1,) * 40
        standard = follow(g, start, singles)
        pulse = follow(g, start, (40,))
        for words in (standard, pulse):
            assert tuple(sum(x < 3 for x in w) for w in words) == tuple(
                2 * n for n in TURNS
            )
        # Compare ordered sign and slot, omitting all command, grant and lane labels.
        assert forecast(standard, pr) == (3, 1, 11, 45)
        assert forecast(pulse, pr) == (5, 3, 26 - pr, 46 - pr)
        assert forecast(follow(g, start, (1,) * 20 + (20,)), pr) == (3, 3, 11, 46 - pr)
        assert forecast(follow(g, start, (20,) + (1,) * 20), pr) == (5, 1, 26 - pr, 45)
        if c == 0:
            assert hits(standard[5]) == [6, 45]
            assert hits(pulse[5]) == list(range(3, 76, 3))
            assert hits(follow(g, start, (2, 1, 17))[5]) == [6]
            assert hits(follow(g, start, (2, 1, 19, 1, 17))[5]) == [6, 45]
        else:
            assert not hits(pulse[5])
        for cap in (20, 40):
            assert sum(fits(g, start, cap, "full").values()) == 2 ** (cap - 1)
            full = fits(g, start, cap, "full", range(8))
            assert full == (
                Counter({19: 1, 20: 1}) if cap == 20 else Counter({38: 1, 39: 2, 40: 1})
            )
            # Exhibit all ways to merge just one neighbouring pair per 20.
            joint = (1,) * (2 + c) + (2,) + (1,) * (16 - c)
            unit = (1,) * 20
            assert all(
                follow(g, start, x + y) == standard
                for x in (unit, joint)
                for y in (unit, joint)
            )
            if c == 0:
                for name, question, sites, expected in (
                    ("marks", "marks", (), [(3, 598), (5, 537004)]),
                    ("23", "full", [4], [(4, 122880), (8, 15099494400)]),
                    ("10", "full", [5], [(13, 128), (26, 16384)]),
                    ("3", "full", [6], [(17, 8), (34, 64)]),
                    ("six", "full", [0, 1, 2, 3, 4, 7], [(5, 67584), (10, 4567597056)]),
                ):
                    counts = fits(g, start, cap, question, sites)
                    assert (min(counts), sum(counts.values())) == expected[
                        cap // 20 - 1
                    ], name
        print(
            "Preparation, reverse, transitions, prediction, control",
            c,
            pr,
            size,
            forecast(standard, pr),
            forecast(pulse, pr),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
