"""Recover branch probabilities and distinguishability from actual local entries."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
R, SRC = OLD["R"], OLD["SRC"]
verify = run_path(str(HERE / "verify.py"))["verify"]
DIGEST = "9aa4abbcd4ebe27a6def0aad020d5d31efcc111d0ce4f405b0a04bd0d496bd29"
PAIRS = ((0, False, 0, True), (1, False, 2, False), (4, False, 7, False))


def variation(a, b):
    return (
        sum(abs(F(a[k], a.total()) - F(b[k], b.total())) for k in a.keys() | b.keys())
        / 2
    )


def distances(books):
    return tuple(variation(books[a, i], books[b, j]) for a, i, b, j in PAIRS)


def sign_word(local):
    w = bytes.fromhex(local)
    assert [b % 8 >= 3 for b in w] == [True, True, False, True, False]
    return (2 * int(w[0] // 8 == 7) + int(w[1] // 8 == 7), R["observe"](w))


def predict(straight, d=0):
    # Input only the observed counts on each branch, plus the optional D mean.
    assert all(
        sum(straight[k, c] for c in (-1, 1)) * 4 == straight.total() for k in range(4)
    )
    z, m, left, other = [
        F(straight[k, 1] - straight[k, -1], straight.total() // 4) for k in range(4)
    ]
    assert left == other
    expected = Counter()
    for branch, mean in enumerate((z, left, -z - m - d, -z - m - d)):
        for sign in (-1, 1):
            expected[branch, sign] = straight.total() * (1 + sign * mean) / 8
            assert expected[branch, sign] >= 0
    return expected


def orientations(pool):
    rows = Counter(pool)
    for (v, t), n in rows.items():
        assert v in (1, 2, 5, 6, 7)
        for mask in (3, 5, 6):
            assert rows[v, t ^ mask] == n


def table(panel, base, pools):
    products = R["audit"](base)
    for (v, _, flip), row in products.items():
        if not flip and v in (1, 2, 5, 6, 7):
            assert row[0] + row[3] + row[4] + row[7] == 0
    root = str(base["root"])
    trials = panel["trials"]
    # Read only the five signed entries. Check that each branch and product
    # has one book including the retained mask-3 page, in either gate order.
    decode = {}
    local = {}
    for (v, t), turn, hold in product(product(range(8), repeat=2), range(2), range(2)):
        key = f"{v}{t}{turn}{hold}"
        first, second, third = trials[key]
        w = third[0][root]
        branch, c = sign_word(w)
        assert first[0][root] == w[:2] and second[0][root] == w[:6]
        history = (w, first[1], second[1], third[1])
        assert decode.setdefault((hold, branch, c), history) == history
        local[v, t, turn, hold] = w
        straight = (0, 0 if hold else 4, 1, 1)[branch]
        assert c == products[v, t, turn][straight]
        if branch == 0:
            assert w == trials[f"{v}{t}00"][-1][0][root]
    assert len(decode) == 16
    summaries = {}
    for turn, hold in product(range(2), repeat=2):
        books = {
            key: Counter(local[v, t, turn, hold] for v, t in pool)
            for key, pool in pools.items()
        }
        summaries[turn, hold] = books
        for words in books.values():
            assert len({w[:6] for w in words}) == 4
            assert set(Counter(w[:6] for w in words.elements()).values()) == {
                words.total() // 4
            }

    def summary(pool, turn=0):
        return Counter(sign_word(local[v, t, turn, 0]) for v, t in pool)

    fails = {}
    for key, pool in pools.items():
        orientations(pool)
        early, late = summary(pool), summary(pool, 1)
        forecast = predict(early)
        d = F(sum(products[v, t, 0][3] for v, t in pool), len(pool))
        if forecast != late:
            fails[key] = variation(forecast, late)
        assert predict(early, d) == late
    assert fails == {
        (f"slow{i}", neg): F(1, 8) for i in (2, 3) for neg in (False, True)
    }
    ordinary = summary(pools[1, False])
    turned = summary(pools[1, False], 1)
    assert (ordinary[0, 1], turned[0, 1], ordinary[1, 1], turned[1, 1]) == (2, 2, 5, 8)

    assert [ordinary[k, 1] for k in range(4)] == [2, 5, 8, 8]
    assert [turned[k, 1] for k in range(4)] == [2, 8, 5, 5]
    if root == "32674306":
        assert decode[0, 1, 1][0] == "1b3c383d39"
        assert decode[0, 1, -1][0] == "1b3c382d39"

    # Same complete straight histogram, allowed splits. D separates.
    def uniform(splits):
        return [(v, t) for v in splits for t in range(8) if t.bit_count() % 2 == 0]

    for left, right, sep in (([5], [7], True), ([0, 6], [2, 4], False)):
        u, v = uniform(left), uniform(right)
        assert summary(u) == summary(v) and variation(
            summary(u, 1), summary(v, 1)
        ) == F(1, 2)

        def direct(pool):
            return Counter(base["records"][f"{a}{b}03"][root] for a, b in pool)

        assert variation(direct(u), direct(v)) == int(sep)
    return summaries, local


def bound(books, base, pools):
    for s in range(8):
        hist = {
            key: Counter(
                base["records"][f"{v}{t}0{s}"][str(base["root"])] for v, t in pool
            )
            for key, pool in pools.items()
        }
        x, y, z = distances(hist)
        assert y == F(3, 4) * int(s in (1, 2))
        assert z == F(3, 4) * int(s in (4, 7))
        assert x == [1, F(1, 2), F(1, 2), 0, F(1, 2), F(1, 2), F(1, 2), F(1, 2)][s]
        assert x + F(2, 3) * (y + z) <= 1
    for (turn, hold), hist in books.items():
        result = distances(hist)
        a, b = (F(3, 8), F(3, 16))
        if hold:
            b = 0
        assert result == ((F(3, 4) if hold else F(5, 8)), *((b, a) if turn else (a, b)))
        x, y, z = result
        assert x + F(2, 3) * (y + z) == 1


def run():
    panels = SRC["archive"](HERE / "books.json.gz", DIGEST)
    pools = {}
    for name, pool in OLD["pools"]().items():
        pools[name, False] = pool
        pools[name, True] = [(v, t ^ 1) for v, t in pool]
    count = 0
    for base, panel in zip(SRC["A"]["archive"](), panels, strict=True):
        count += verify(base, panel, R)
        books, _ = table(panel, base, pools)
        bound(books, base, pools)
        print(
            base["mount"],
            "straight, turned, control:",
            *(distances(books[key]) for key in ((0, 0), (1, 0), (0, 1))),
        )
    assert count == 60704
    print(
        "Verified", count, "payments over 768 histories. Forecast 48/60, with D 60/60."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
