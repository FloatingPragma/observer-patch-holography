"""Compare one buyer sign with the first pair's private split in the very same trial."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

PREP = run_path(
    str(Path(__file__).resolve().parents[1] / "measurement/clock/prepare.py")
)
SOURCE = PREP["J"]["SRC"]
PAIRS = tuple(product((1, -1), repeat=2))
EXPECTED = (
    (8, 24, 0, 0),
    (0, 0, 24, 8),
    (8, 0, 24, 0),
    (0, 24, 0, 8),
)


def private_sign(books, home):
    first = bytes.fromhex(books[str(home)])[0]
    mask, op = divmod(first, 8)
    assert op >= 3 and mask in (3, 5, 7)
    return -1 if mask == 7 else 1


def joint(lab, books):
    pair = lab["cells"][0]
    sign = PREP["J"]["R"]["observe"](bytes.fromhex(books[str(lab["root"])]))
    return sign, sign * private_sign(books, pair["u"]) * private_sign(books, pair["v"])


def exterior_control(lab, pools):
    """Keep every archived book outside the 39 preparation readers, at fixed setting."""
    private = {
        str(u)
        for cell in lab["cells"]
        for key, u in cell.items()
        if key not in ("x", "y")
    }
    assert len(private) == 39

    def exterior(v, x):
        books = lab["records"][f"{v}{x}00"]
        return tuple(sorted((h, word) for h, word in books.items() if h not in private))

    # Only the first signs can reach the exterior on a straight setting-0 release.
    views = {}
    for v, x in product(range(8), repeat=2):
        view = exterior(v, x)
        assert views.setdefault(x, view) == view
    assert len(set(views.values())) == 8
    first = lab["cells"][0]
    for v, expected in [(1, -1), (2, 1)]:
        books = lab["records"][f"{v}000"]
        assert private_sign(books, first["u"]) == 1
        assert private_sign(books, first["v"]) == expected
    assert exterior(1, 0) == exterior(2, 0)

    def public(pool):
        return Counter(exterior(v, x) for v, x in pool)

    def positives(pool):
        return sum(joint(lab, lab["records"][f"{v}{x}00"])[1] == 1 for v, x in pool)

    assert public(pools[1]) == public(pools[2])
    assert (positives(pools[1]), positives(pools[2])) == (32, 8)
    mixture = pools[0] + 3 * SOURCE["opposite"](pools[0])
    assert public(4 * pools[1]) == public(mixture)
    assert positives(mixture) == 80


def check():
    # The four amplitude rows have rank three. Omit the common 1/2 and
    # scale the middle two coordinates by 1/sqrt(3) for the rank check.
    support = [tuple(int(n != 0) for n in row) for row in EXPECTED]
    assert all(a + b == c + d for a, b, c, d in zip(*support, strict=True))
    assert all(
        tuple(t * m for t, m in zip(row, (8, 24, 24, 8), strict=True)) == goal
        for row, goal in zip(support, EXPECTED, strict=True)
    )
    # The two L rows have setting-0 positive counts 8 and 24. For each
    # possible refinement of that sign, check the best L guess at the
    # four deterministic corners. A random refinement is their mixture.
    assert (
        max(
            8 * x + 24 * y + 24 * (1 - x) + 8 * (1 - y)
            for x, y in product((0, 1), repeat=2)
        )
        == 48
    )
    pools = PREP["J"]["pools"]()
    labs = SOURCE["A"]["archive"]()
    assert [lab["root"] for lab in labs] == [1028, 32674306, 32674306]
    for lab in labs:
        exterior_control(lab, pools)
        buyer = str(lab["root"])
        pair = lab["cells"][0]
        uv = (pair["u"], pair["v"])
        rows = []
        for key in (0, 1):
            for pool in (pools[key], SOURCE["opposite"](pools[key])):
                counts = Counter()
                for v, x in pool:
                    books = lab["records"][f"{v}{x}00"]
                    a, b = joint(lab, books)
                    counts[a, b] += 1
                    # Control on a separate setting, never used to construct b.
                    other = lab["records"][f"{v}{x}01"]
                    assert b == PREP["J"]["R"]["observe"](bytes.fromhex(other[buyer]))
                rows.append(tuple(counts[p] for p in PAIRS))
        assert tuple(rows) == EXPECTED
        print("Buyer", buyer, "pair", uv, rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
