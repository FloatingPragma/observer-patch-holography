"""Test a common relative phase and delay with evenly spaced issues at 19 and 40."""

from collections import Counter
from pathlib import Path
from runpy import run_path
from bisect import bisect_left

from gzip import decompress
from hashlib import sha256
import json

R = run_path(str(Path(__file__).resolve().with_name("relay.py")))
D = R["D"]
E = R["E"]
witness = R["witness"]


def external(arms):
    raw = decompress((arms / "twins/sales.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "9a11d95b3ef015d5f965db12afe111080bf92bb548ad245a40b07c66c5dd8bd2"
    )
    for pr, _, _, first, lines, _, _ in json.loads(raw):
        assert all(x.startswith(y) for x, y in zip(lines, first, strict=True))
        yield (
            "donated",
            pr,
            tuple(
                bytes.fromhex(x[len(y) :]) for x, y in zip(lines, first, strict=True)
            ),
        )
    raw = decompress((arms / "lattice/pairs.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "c58b13897990a7d4bfcd5bac0079ff21fc9c04a719529fe4d7284df9c1c36394"
    )
    for pr, _, _, _, lines in json.loads(raw):
        yield "lattice", pr, tuple(map(bytes.fromhex, lines))


def triangle(books, paid):
    # T=3000. Three weak vertices plus a strict point.
    for p, d, gap in ((2000, 0, 0), (3000, 0, 0), (2500, 500, 0), (2500, 100, 1)):
        dates = witness(books, paid, d, gap, lead=p)
        for u, offset in ((0, 0), (7, p)):
            issues = [dates[u][i] for i, op in enumerate(books[u]) if op < 3]
            assert all(b - a == 1000 for a, b in zip(issues, issues[1:]))
            working = [dates[u][i] for i, op in enumerate(books[u]) if op == 2]
            assert len(issues) == 3 * len(working)
            assert all(x == 6000 + 3000 * i - offset for i, x in enumerate(working, 1))


def bounds(pr, plan, books, paid):
    # The local indices below are zero based. Each row of paid is a list
    # of (receiver entry, sender index, sender entry) in receipt order.
    if pr and tuple(plan) == (8, 8, 8, 8, 38, 38, 38, 3):
        assert paid[4][:2] == [(0, 7, 1), (1, 3, 1)]
        assert paid[2][:2] == [(0, 3, 2), (1, 1, 0)]
        assert paid[0][0] == (0, 1, 2)
        assert books[0][1] == 0 and books[7][1] == 2
        return "lower"
    if not pr and tuple(plan) == (8, 8, 8, 21, 23, 10, 3, 3):
        assert paid[1][1] == (4, 0, 3)
        assert paid[6][1:3] == [(4, 1, 6), (5, 5, 3)]
        assert paid[4][1] == (3, 5, 4) and paid[4][3] == (5, 7, 4)
        assert books[0].index(2) == 3 and books[7].index(2, 2) == 4
        return "upper"
    return "other"


def gaps(books, paid, front):
    j = R["pair"](paid, books, front)[1][-1]
    r, u, c = paid[7][j - 1]
    assert u == 4
    turns = [i for i, x in enumerate(books[7]) if x == 2]
    t = bisect_left(turns, r)
    bt = 6000 + 3000 * t - 2500
    for d in (100, 200):
        dates = witness(books, paid, d, 1, (c, bt, 750 + d, 1350 + d), lead=2500)
        assert dates[4][c] - dates[4][c - 1] == 600
        assert dates[4][c + 1] - dates[4][c] == 1650
        assert dates[7][turns[t]] - dates[7][r] == 1650 - 2 * d


def check():
    seen = Counter()
    half = Counter()
    assert R["ids"] == (19, 8, 21, 38, 23, 10, 3, 40)
    for pr, plan, _, raw, front, _ in E["load"]():
        books = tuple(map(bytes.fromhex, raw))
        paid = D["routes"](pr, books)
        seen[bounds(pr, plan, books, paid)] += 1
        try:
            witness(books, paid, 1, 1, lead=1500)
        except AssertionError as exc:
            # A propagated lower bound exceeds a fixed sponsor date.
            assert isinstance(exc.args[0], tuple) and len(exc.args[0]) == 5
            half[False] += 1
        else:
            half[True] += 1
        triangle(books, paid)
        if E["word"](books[0]) == "4222":
            gaps(books, paid, front)
            seen["two gaps"] += 1
    assert seen == {"lower": 1, "upper": 1, "other": 280, "two gaps": 40}
    assert half == {True: 274, False: 8}
    print("Original triangle and interval controls", seen)
    arms = Path(E["__file__"]).resolve().parent
    fresh = Counter()
    for menu, pr, books in external(arms):
        triangle(books, D["routes"](pr, books))
        fresh[menu, pr] += 1
    assert fresh == {
        (menu, pr): n
        for menu, n in (("donated", 81), ("lattice", 256))
        for pr in (False, True)
    }
    print("Transferred common timing region", fresh)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
