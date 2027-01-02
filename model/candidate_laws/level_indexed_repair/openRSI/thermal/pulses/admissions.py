"""Sharp admission estimates from one local receipt book on opening 1486."""

from collections import deque
from pathlib import Path
from runpy import run_path

S = run_path(str(Path(__file__).resolve().parents[1] / "standalone.py"))
D = S["DOORS"]
PEER = {38: 21, 21: 38}
X = {38: 3, 21: 10}


def counts(site, word, rev=False):
    code = 3 + S["SLOTS"][rev, site].index(PEER[site])
    p = word.count(code)
    return p, sum(v >= 3 for v in word) - p


def key(p, q):
    return (144 * p - 42 * q) % 9, (-64 * p + 62 * q) % 9


def limits(start, site):
    # Closed finite graph. At every repeated vertex check the path sum.
    queue = deque([start])
    known = {start: (0, 0)}
    while queue:
        h = queue.popleft()
        for u in (3, 10):
            hand = dict(zip(D, h, strict=True))
            p, q = counts(site, S["pay"](hand, u)[site])
            nxt = tuple(hand.values())
            x, y = known[h]
            v = (
                x + 144 * p - 42 * q - 9 * (u == X[site]),
                y - 64 * p + 62 * q - 9 * (u != X[site]),
            )
            if nxt not in known:
                known[nxt] = v
                queue.append(nxt)
            assert known[nxt] == v
    assert len(known) == 2080
    ans = {}
    for x, y in known.values():
        r = x % 9, y % 9
        lower, h = ans.get(r, (x + y, x + y))
        ans[r] = min(lower, x + y), max(h, x + y)
    assert len(ans) == 27
    assert max(b - a for a, b in ans.values()) == 126
    assert max(map(sum, known.values())) - min(map(sum, known.values())) == 145
    return ans


def differences(table, tag=None):
    out = {}
    for (a, b), (lower, h) in table.items():
        if tag is not None and (-b % 9) // 3 != tag:
            continue
        for (c, d), (u, v) in table.items():
            r = (c - a) % 9, (d - b) % 9
            m, n = out.get(r, (u - h, v - lower))
            out[r] = min(m, u - h), max(n, v - lower)
    assert len(out) == 27 and max(h - lower for lower, h in out.values()) == (
        270 if tag is None else 252
    )
    return out


def estimate(table, p, q):
    lower, h = table[key(p, q)]
    center = 80 * p + 20 * q
    assert (center - h) % 9 == (center - lower) % 9 == 0
    low, high = (center - h) // 9, (center - lower) // 9
    return max(0, low), max(0, (low + high) // 2), high


def write(hand, orders, site, rev):
    return b"".join(S["pay"](hand, u, rev)[site] for u in orders)


# Purchases at y then x up to the earlier cut. x=3 at 38 and x=10 at 21.
PREFIX = {38: ((21, 5), (0, 20), (0, 52)), 21: ((53, 8), (12, 3), (11, 38))}
# Two tapes with the same interval report. Each run alternates donors.
# Begin with x. A leading zero selects y first.
TRIANGLES = {
    38: (
        (0, 1, (49, 19, 20), (0, 1, 32, 19, 6)),
        (2, 0, (0, 1, 14, 59, 28), (0, 60, 2, 1, 9)),
        (2, 1, (0, 1, 14, 18, 55), (0, 20, 38)),
    ),
    21: (
        (0, 1, (0, 4, 25, 56, 17), (0, 5, 8, 56, 3)),
        (0, 2, (35, 19, 34), (0, 1, 18, 18, 4, 1, 16)),
        (1, 2, (35, 19, 34), (0, 1, 18, 18, 4, 1, 16)),
    ),
}


def tag(site, word, rev):
    return (sum(counts(site, word, rev)) % 9) // 3


def witnesses(command, site, rev, table, interval, conditioned):
    # Paired prehistories. The extra 14 purchases never reach the meter.
    x = X[site]
    y = 13 - x
    prefixes = []
    for ny, nx in PREFIX[site]:
        shift = command if site == 38 else -command
        grants = [y] * (ny + shift) + [x] * (nx - shift)
        hand = dict(zip(D, S["START"][command], strict=True))
        before = write(hand, grants, site, rev)
        earlier = hand.copy()
        assert write(hand, [x] * 14, site, rev) == b""
        assert estimate(table, *counts(site, before, rev)) == (
            len(grants),
            len(grants) + 7,
            len(grants) + 14,
        )
        prefixes.append((before, earlier, hand))
    assert {tag(site, b, rev) for b, _, _ in prefixes} == {0, 1, 2}

    # Earlier and later 14-unit silences can enclose the same nonempty word.
    before, first, last = prefixes[0]
    hand = last.copy()
    word = write(hand, [x] * 1026, site, rev)
    assert hand == first and word
    assert write(hand, [x] * 14, site, rev) == b"" and hand == last
    assert estimate(conditioned[tag(site, before, rev)], *counts(site, word, rev)) == (
        1026,
        1040,
        1054,
    )

    # Any deterministic two-valued summary identifies two of these three histories.
    edges = set()
    for i, j, long, short in TRIANGLES[site]:
        edges.add(tuple(sorted((i, j))))
        assert sum(long) - sum(short) == 30
        readings = []
        for idx, h, blocks in ((i, 1, long), (j, 2, short)):
            hand = prefixes[idx][h].copy()
            program = [
                (x if n % 2 == 0 else y) for n, b in enumerate(blocks) for _ in range(b)
            ]
            word = write(hand, program, site, rev)
            readings.append(word)
            assert estimate(interval, *counts(site, word, rev)) == (
                sum(short),
                sum(short) + 15,
                sum(long),
            )
        assert readings[0] == readings[1]
    assert edges == {(0, 1), (0, 2), (1, 2)}


def check():
    common = None
    for command, start in enumerate(S["START"]):
        for site in (38, 21):
            table = limits(start, site)
            exposed = differences(table)
            if common is None:
                common = exposed
            assert exposed == common
            conditioned = [differences(table, j) for j in range(3)]
            for rev in (False, True):
                witnesses(command, site, rev, table, exposed, conditioned)
    print(
        "Both commands and both receivers. Each graph covers 2080 vertices and 4160 edges."
    )
    print(
        "Sharp errors from launch, all earlier entries, three symbols, two symbols or none",
        7,
        14,
        14,
        15,
        15,
    )
    print("24 pairs of matching interval words. 24 silent stretches of 14 grants.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
