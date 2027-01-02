"""Check the flag laws and all three-copy transports in FLAG_LAWS.md."""

from fractions import Fraction as Q
from gzip import decompress
from json import loads
from math import comb
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("corners.py")))

# Coefficients per support of size 0,1,2,3. Divide by the weighted sum.
LAWS = (
    (4, 3, 3, 2),
    (35, 25, 24, 18),
    (202, 159, 138, 107),
    (6, 6, 4, 4),
    (192, 172, 123, 123),
)


def denom(q):
    return sum(comb(3, i) * v for i, v in enumerate(q))


def coordinates(q):
    a, b, c, d = q
    signed = (a - 3 * b + 3 * c - d, 2 * (b - 2 * c + d), 4 * (c - d), 8 * d)
    assert C["total"](signed) == denom(q)
    # Use the existing checker with the same target for each signed record.
    for z in C["RECORDS"]:
        f = z.count(0)
        assert C["row_mass"](signed, z) == 8 * (2**f) * q[3 - f]
    return signed


def mix(p, h, g, weights):
    assert sum(weights[:3]) == 1 - h - g and sum(weights[3:]) == g
    assert all(w > 0 for w in weights)
    for i in range(4):
        actual = h / 8 + sum(
            w * Q(q[i], denom(q)) for w, q in zip(weights, LAWS, strict=True)
        )
        assert actual == p**i * (1 - p) ** (3 - i)


# One more dual. The terms are quarter-units in the order used by corners.py.
EXTRA = (
    [17, 20, 22, 25, 26, 33, 38, 39, 45, 47, 52, 55, 57, 61, 63],
    {
        "002": [1, 1, 0, 0, -1, 1, -1, 0, -1],
        "012": [2, 0, -2],
        "020": [1, 1, 0, -1, 0, -1, 0, -1, 1],
        "021": [2, -2, 0],
        "102": [2, -2, 0],
        "112": [4],
        "120": [2, -2, 0],
        "121": [4],
        "122": [4],
        "200": [1, 0, -1, 0, -1, -1, -1, -1, 0],
        "201": [2, 0, -2],
        "202": [2, -2, 0],
        "210": [2, 0, -2],
        "212": [4],
        "220": [2, -2, 0],
        "221": [4],
        "222": [4],
    },
)
DUALS = {
    (5, 197): ((0, 3, 4, 3), 9),
    (65, 160): ((0, 3, 8, 6), 15),
    (69, 145): ((0, 3, 5, 3), 10),
}


def verify_dual(key, m):
    weights, bound = DUALS[key]
    cover, terms = EXTRA if key == (65, 160) else C["DUALS"][key][:2]
    assert len(set(cover)) == len(cover) == bound
    assert set(cover) <= set(range(64))
    assert C["two_constants"](m) == (key == (69, 145))
    totals = [0] * 4
    for word, v in terms.items():
        z = tuple(map(int, word))
        chars = C["WALSH"][z]
        assert len(v) == len(chars) + 1
        for i in C["ELIGIBLE"][z, m[z]]:
            test = v[0] + sum(a * row[i] for a, row in zip(v[1:], chars, strict=True))
            assert test <= 4 * int(i in cover)
        totals[3 - z.count(0)] += v[0] * (2 ** z.count(0))
    assert totals == [4 * x for x in weights]


def face(two):
    lo = Q(4771786398 if two else 4638911241, 10**10)
    hi = lo + Q(1, 10**10)
    h, g = (Q(1, 2), Q(1, 4)) if two else (Q(1, 4), Q(3, 16))
    b = 1 - h - g

    def value(x, y, z):
        return 21 * x + 32 * y + 24 * z if two else 3 * x + 4 * y + 3 * z

    target = Q(293, 4) if two else Q(743, 80)
    for j, row in enumerate(LAWS):
        q = [Q(8 * x, denom(row)) for x in row]
        if two and j != 2:
            assert value(*q[1:]) == (69 if j < 3 else 70)
        if not two and j != 4:
            assert value(*q[1:]) == (9 if j < 3 else Q(46, 5))

    def product(p):
        return [8 * p**i * (1 - p) ** (3 - i) for i in range(1, 4)]

    def polynomial(p):
        return 8 * p * (21 - 10 * p + 13 * p * p if two else 3 - 2 * p + 2 * p * p)

    assert polynomial(lo) < target < polynomial(hi)
    # On the root interval q1 is decreasing and q2 increasing. Each
    # allocation is affine in these coordinates, so check the rectangle.
    for x, _, _ in map(product, (lo, hi)):
        for _, y, _ in map(product, (lo, hi)):
            if two:
                s = (Q(21, 20) - x) * Q(75, 4)
                r = 25 * (Q(19, 20) + s / 50 - y)
                weights = (b - r, r, 0, g - s, s)
            else:
                s = (x - h - b - Q(6, 5) * g) * Q(50, 3)
                r = 25 * (h + b + Q(4, 5) * g - Q(2, 25) * s - y)
                weights = (b - r - s, r, s, g, 0)
            assert min(weights) >= 0 and sum(weights[:3]) == b and sum(weights[3:]) == g
            z1, z2, z3 = [
                h
                + sum(
                    w * Q(8 * row[i], denom(row))
                    for w, row in zip(weights, LAWS, strict=True)
                )
                for i in range(1, 4)
            ]
            assert (z1, z2) == (x, y)
            assert value(z1, z2, z3) == target
    for p in (lo, hi):
        assert value(*product(p)) == polynomial(p)
    print(lo, "< rate <", hi)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for q in LAWS:
        assert q[0] >= q[1] >= q[2] >= q[3] > 0
    assert all(min(coordinates(q)) < 0 for q in LAWS)
    mix(
        Q(115, 241),
        Q(1, 2),
        Q(1, 4),
        [
            Q(124986889, 503910756),
            Q(446075, 251955378),
            Q(49325, 251955378),
            Q(7124411, 55990084),
            Q(3436555, 27995042),
        ],
    )
    mix(
        Q(167, 360),
        Q(1, 4),
        Q(3, 16),
        [
            Q(125549, 2099520),
            Q(32069, 2099520),
            Q(511681, 1049760),
            Q(1351, 7290),
            Q(127, 58320),
        ],
    )
    data = loads(
        decompress(Path(__file__).with_name("signed_weights.json.gz").read_bytes())
    )
    targets = [coordinates(q) for q in LAWS]
    face(True)
    face(False)
    seen = set()
    count = special = 0
    for (i, j, m), (a, b, *rows) in zip(C["cases"](), data, strict=True):
        assert (i, j) == (a, b)
        if (i, j) in DUALS:
            verify_dual((i, j), m)
            seen.add((i, j))
        extra = C["two_constants"](m)
        special += int(extra)
        for row, c in zip(rows, targets if extra else targets[:3], strict=True):
            C["check"](c, m, row)
            count += 1
    assert seen == set(DUALS)
    assert len(data) == 4142 and special == 680 and count == 13786
    print(
        count,
        "transports verified. Two indices through 115/241, arbitrary finite indices through 167/360.",
    )


if __name__ == "__main__":
    main()
