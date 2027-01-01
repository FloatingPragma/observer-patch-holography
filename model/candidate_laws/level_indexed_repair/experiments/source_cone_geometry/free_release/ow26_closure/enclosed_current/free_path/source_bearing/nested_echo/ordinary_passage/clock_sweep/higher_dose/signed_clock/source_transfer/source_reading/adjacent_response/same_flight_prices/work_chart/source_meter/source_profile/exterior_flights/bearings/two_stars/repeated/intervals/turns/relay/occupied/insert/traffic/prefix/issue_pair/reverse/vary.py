"""Test the new seven local charts on the U57 records and vary one flight."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "adjust.py"))
U = D["UNIT"]
C = D["C"]
FOLLOW = "be22f0d30d65ab0327c33bb47f6d4b4894131f6133e4ee530d1fe45c62c6223e"


def followers():
    R = D["B"]["R"]
    root = HERE.parents[1]
    old = R["load"](root.parent / "books.json.gz", R["T"]["DIGEST"])
    left, right = R["load"](root / "loop_work/earlier.json.gz", FOLLOW).values()
    assert left == right
    p, q = old.values()
    assert p["roster"] == q["roster"]
    for key, row in left.items():
        e, x, y = map(int, key.split("/"))
        w = bytes.fromhex(row["words"]["29"])
        before = row["initial"]["29"]
        book = row["journal"]["29"]
        assert book[before + 1 + x]["clock"]["credit"] == 240 + x
        receipt = next(
            v
            for i, c, v in D["A"]["contacts"](row["words"], p["roster"], 16)
            if i == 6 * 58 + e + 2
        )
        u, i = receipt
        assert u == 29 and w[i - x : i + 1 + y] == bytes([3] * x + [4] + [5] * y)
        local = dict(D["chart"](29, w))
        assert w[i + 1 + y] == 1 and local[i + 1 + y] - local[i] == 5 * U - 1
        yield p["roster"], e, row


def solve(roster, e, row, delta):
    # Each fixed value is a receipt time, possibly inferred from a dated send.
    # For this reciprocal edge both readings move by exactly delta.
    fixed, _ = D["dates"](roster, row)
    words = row["words"]
    assert roster["7"][1][1] == 16 and roster["16"][1][0] == 7
    keep = {}
    for u, c in ((7, 4), (16, 3)):
        w = bytes.fromhex(words[str(u)])
        for i, t in D["chart"](u, w):
            if w[i] == c:
                assert fixed[u, i] == t
                keep[u, i] = t + delta
    adjusted = {}
    for (u, i), v in fixed.items():
        edge = (u == 7 and bytes.fromhex(words["7"])[i] == 4) or (
            u == 16 and bytes.fromhex(words["16"])[i] == 3
        )
        adjusted[u, i] = v + delta * edge
    assert keep.items() <= adjusted.items()
    # 7's interval from 16 to 18 and the interval from 18 to the return to 16.
    w7 = bytes.fromhex(words["7"])
    t7 = dict(D["chart"](7, w7))
    changes = 0
    for i, t in t7.items():
        if w7[i] == 4 and i + 2 in t7:
            assert w7[i + 1 : i + 3] == bytes([5, 1])
            assert adjusted[7, i + 1] - adjusted[7, i] == U - delta
            assert t7[i + 2] - t7[i + 1] == 3 * U
            changes += 1
    assert changes == 72
    extra = {(18, 35): U // 2 - 1, (35, 18): U // 2 - 1, (7, 16): delta, (16, 7): delta}
    graph = C["graph"](
        row, roster, e, fixed=adjusted, scale=U // 2, flight_excess=extra
    )
    assert C["solve"](graph, 3 * U // 2 + 1, 3 * U // 2 + 1, True)
    return len(graph[0]) - row["loss"]


def check():
    counts = Counter()
    for r, e, row in followers():
        for d in (0, U - 1):
            counts[d] += solve(r, e, row, d)
    print(counts, flush=True)
    assert counts == {0: 304232, U - 1: 304232}
    # The first endpoint for these earlier lists is checked in adjust.py.
    for r, e, row in D["B"]["panel"]():
        counts["earlier"] += solve(r, e, row, U - 1)
    assert counts["earlier"] == 2784198
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
