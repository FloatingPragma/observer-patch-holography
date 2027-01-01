"""Infer the split census without consulting a writer or a controller."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORIENT = run_path(str(HERE.parent / "orientations.py"))
J = ORIENT["J"]
verify = run_path(str(HERE / "verify.py"))["verify"]
bound = run_path(str(HERE.parent / "splits/all_weights/check.py"))["bound"]
DIGEST = "f2a9e2ef47218fb839049c2ea14f860310918534654fc4cb3f4e9caa368155e4"
ALL = range(8)
PAIRS = (3, 5, 6)
sign = ORIENT["sign"]


def moments(hist):
    return tuple(
        F(sum(n * sign(h & x) for x, n in hist.items()), hist.total()) for h in ALL
    )


def invert(containment):
    result = {}
    for v in ALL:
        mass = sum(sign(h ^ v) * containment[h] for h in ALL if h & v == v)
        if mass:
            result[v] = mass
    assert all(p > 0 for p in result.values()) and sum(result.values()) == 1
    return result


def full(books):
    # books[c] contains only the frequencies of the eight junction answers.
    rows = [moments(books[c]) for c in ALL]
    return invert([sum(sign(h & c) * rows[c][h] for c in ALL) / 8 for h in ALL])


def two(positive, negative, straight):
    # Arbitrarily biased initial signs are permitted.
    a, b = moments(positive), moments(negative)
    m = [(a[h] + sign(h) * b[h]) / 2 for h in ALL]
    controls = [moments(row) for row in straight]
    assert len(controls) == 8
    for h in PAIRS:
        correction = sum(row[h] for row in controls) / 8
        m[h] -= correction
        m[7] -= correction
    if 1 - m[1] - m[2] + m[3] != 0:
        return None
    return invert(m)


def read(lab, saved):
    u = str(lab["root"])
    doors = (5, 3, 4) if u == "1028" else (4, 3, 5)
    sensor = {}
    straight = {}
    for v, x, c in product(ALL, repeat=3):
        trial = saved["trials"][f"{v}{x}"][str(c)]
        y = ORIENT["bits"](trial["after"][u], doors)
        sensor[v, x, c] = y
        assert y == (c & v) | (x & ~v)
        word = lab["records"][f"{v}{x}0{c}"][u]
        straight[v, x, c] = ORIENT["bits"](word, doors)
        assert straight[v, x, c] == x ^ (v & c)
    return sensor, straight


def panel(table, pool):
    return [Counter(table[v, x, c] for v, x in pool) for c in ALL]


def distribution(pool):
    return {v: F(n, len(pool)) for v, n in Counter(v for v, _ in pool).items()}


def audit(sensor, straight):
    for v, x in product(ALL, repeat=2):
        a = panel(sensor, [(v, x)])
        b = panel(straight, [(v, x)])
        assert full(a) == {v: 1}
        assert two(a[0], a[7], b) == ({v: 1} if v & 3 else None)
    pools = J["pools"]()
    seen = {}
    for label, source in pools.items():
        for pole in (source, J["SRC"]["opposite"](source)):
            a = panel(sensor, pole)
            b = panel(straight, pole)
            f = full(a)
            assert f == two(a[0], a[7], b) == distribution(pole)
            assert set(f) == set(ORIENT["SPLITS"])
            assert bound(tuple(f[v] for v in ORIENT["SPLITS"])) <= 1
            assert a[0][0] == seen.setdefault(label, a[0][0])
            # No local decision. Always fund the first member.
            assert full([b[0]] * 8) == {0: 1}
        both = source + J["SRC"]["opposite"](source)
        for row in panel(straight, both):
            assert row == {i: len(both) // 8 for i in ALL}
    assert (seen[0], seen[1], seen["T"]) == (22, 17, 33)
    return seen


def check():
    books = J["SRC"]["archive"](HERE / "books.json.gz", DIGEST)
    old = J["SRC"]["A"]["archive"]()
    payments = 0
    first = None
    for lab, saved in zip(old, books, strict=True):
        J["R"]["audit"](lab)
        payments += verify(lab, saved, J["R"])
        table = read(lab, saved)
        if first is None:
            first = table
        assert table == first
        print(lab["mount"], audit(*table))
    print(payments)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
