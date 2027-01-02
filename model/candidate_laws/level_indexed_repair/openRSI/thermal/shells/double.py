"""Local sums over complementary exposures and a conditional optical calibration."""

from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "headline.py"))
A, E = F(5, 13), F(4, 5)
SLOPES = (A, -A, A / 7, -A / 7)  # 19, 40, 38, 21
STATIONS = (19, 40, 38, 21)


def counts(rev, cmd, params, hands, words):
    x, y, h, k, _ = params
    assert list(H["S"]["START"][cmd]) == hands
    books = {u: bytes.fromhex(w) for u, w in zip(H["D"], words, strict=True)}
    incoming = {u: H["incoming"](books, rev, u) for u in books}
    labels, _ = H["observe"](rev, words)
    assert labels == [x, y, h, k]
    z = F(x - y, 1040)
    a = incoming[8][21]
    b = incoming[23][38]
    assert a == 78 + 15 * z + F(3 * h + k, 8)
    assert b == 78 - 15 * z + F(h + 3 * k, 8)
    n = [incoming[u].total() for u in STATIONS]
    assert n == [
        156 + 60 * z,
        156 - 60 * z,
        234 - 45 * z + F(3 * h + k, 8),
        234 + 45 * z + F(h + 3 * k, 8),
    ]
    for u, book in books.items():
        assert book.count(0) == book.count(1) == book.count(2)
        assert len(book) == sum(book.count(i) for i in range(6))
    return n + [a, b]


def pairs(data):
    total = 0
    for (x, h, k, mode), first in data.items():
        if h:
            continue
        y = 1040 - x
        second = data[x, x, y - k, mode]
        rows = [p + q for p, q in zip(first, second, strict=True)]
        z = F(x - y, 1040)
        assert rows == [
            312 + 120 * z,
            312 - 120 * z,
            728 + 40 * z,
            728 - 40 * z,
            416 + 160 * z,
            416 - 160 * z,
        ]
        if k == 0:
            # Same donor amounts X,Y and same size, repeated placement.
            assert 2 * first[2] == 468 - 90 * z != rows[2]
            if z == E:
                assert (2 * first[2], rows[2]) == (396, 760)
        total += 1
    return total


def books():
    rows = H["R"]["read"](
        HERE / "records.json.gz",
        "524cd66d2fde74619ebc322d0f2f0a3bbd6e9504af5a5c301a29a76c96b2619a",
    )
    assert [row[0] for row in rows] == [
        [f, 0, 0, c, 113, 118] for f, c in product((False, True), (0, 1))
    ]
    total = 0
    for (rev, _, _, cmd, *_), *records in rows:
        assert [r[0] for r in records] == list(H["exposures"]())
        data = {}
        for p, hands, words in records:
            x, _, h, k, mode = p
            data[x, h, k, mode] = counts(rev, cmd, p, hands, words)
        total += pairs(data)
        # The balanced COMPLEMENT is a deduction, absent from the six new mixes.
        for lane in (False, True):
            middle = {}
            for h, k, mode in product((0, 520), (0, 520), H["PLAN"]["modes"]):
                params = [520, 520, h, k, mode]
                run = H["regenerate"](lane, rev, cmd, params)
                middle[520, h, k, mode] = counts(rev, cmd, params, *run)
            assert pairs(middle) == 4
    assert total == 96
    print(
        total,
        "complementary pairs from 192 archived blocks. Balanced arithmetic checked separately.",
    )


def exact_root(v):
    root = F(isqrt(v.numerator), isqrt(v.denominator))
    assert root**2 == v
    return root


def solve(rows, rhs):
    det = H["det"]
    assert det(rows) != 0
    return [
        det(
            [
                [rhs[i] if j == c else x for j, x in enumerate(row)]
                for i, row in enumerate(rows)
            ]
        )
        / det(rows)
        for c in range(3)
    ]


def optics():
    # Synthetic examples from README. Only two clock ratios and one
    # sine ratio at zero are passed to the inversion.
    for c in (2, 3):
        r = [2 / (c - b) for b in (F(5, 3), F(-5, 23), F(5, 81), F(-5, 101))]

        def mass(z):
            return (2 + z) / (1 + c * (2 + z))

        lapse = [1 - 2 * mass(F(0)) / v for v in r]
        n2, u2 = [v / lapse[0] for v in lapse[1:3]]
        s2 = n2 * (r[0] / r[1]) ** 2
        k = exact_root(n2 / s2)
        d = n2 * k
        assert d < F(9, 17) or d > F(17, 9)
        b = A * (1 + d) / (1 - d)
        t = (b - A) / (b - A / 7) / u2
        radii = [F(1), k, t]
        rows = [[2, v**3, 2 / (b - a)] for v, a in zip(radii, SLOPES[:3], strict=True)]
        m0, lam, jump = solve(rows, radii)
        assert radii == [v / r[0] for v in r[:3]]
        assert lam == 0 and b == F(c, 1 + 2 * c)
        gs = {}
        for i in range(-4, 5):
            z = F(i, 5)
            m = m0 + jump * z / (1 + b * z)
            assert m == mass(z) / r[0]
            gs[z] = [m / v**2 - lam * v for v in radii]
        for j in range(3):
            left, right = gs[0][j] - gs[-E][j], gs[E][j] - gs[0][j]
            assert left / right == (1 + E * b) / (1 - E * b)
            assert (gs[E][0] - gs[0][0]) / right == radii[j] ** 2
        print(
            "Synthetic model",
            c,
            "B",
            b,
            "release step ratio",
            (1 + E * b) / (1 - E * b),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    books()
    optics()
