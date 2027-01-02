"""Check the four activation distributions used by the three-copy bound."""

from fractions import Fraction as Q
from gzip import decompress
from json import loads
from pathlib import Path

from runpy import run_path

base = run_path(str(Path(__file__).with_name("compressed.py")))
COPIES, ELIGIBLE, RECORDS, WALSH, ZERO, cases = (
    base[name] for name in ("COPIES", "ELIGIBLE", "RECORDS", "WALSH", "ZERO", "cases")
)


# Integer weights for each subset of sizes 0, 1, 2, 3.
CORNERS = [
    (0, 0, 1, 7),  # All lists
    (0, 0, 1, 8),  # At least two constant demands on three successes
    (0, 11, 39, 510),
    (11, 0, 189, 1622),
]


def two_constants(m):
    return sum(len({m[z][h] for z in m if all(z)}) == 1 for h in COPIES) >= 2


def total(c):
    empty, single, pair, full = c
    return empty + 3 * single + 3 * pair + full


def row_mass(c, z):
    empty, single, pair, full = c
    return (
        full,
        2 * full + 4 * pair,
        4 * full + 16 * pair + 16 * single,
        8 * full + 48 * pair + 96 * single + 64 * empty,
    )[z.count(0)]


def check(c, m, values):
    den, *weights = values
    assert den > 0 and len(weights) == 152
    assert all(type(t) is int and t >= 0 for t in values)
    residual = [total(c) * den] * 64
    for z in reversed(RECORDS):
        ids = ELIGIBLE[z, m[z]]
        if z == ZERO:
            assert not weights and min(residual) >= 0
            x = residual
        else:
            x = weights[-len(ids) :]
            del weights[-len(ids) :]
            for i, value in zip(ids, x):
                residual[i] -= value
        assert sum(x) == den * row_mass(c, z)
        for chars in WALSH[z]:
            assert sum(value * chars[i] for i, value in zip(ids, x)) == 0


# Multipliers in units of 1/4. On each record use the constant followed by
# the nonconstant failed-coordinate products in the order of compressed.py.
DUALS = {
    (5, 197): (
        [5, 6, 9, 10, 41, 53, 54, 61, 63],
        {
            "002": [1, 0, -1, 0, 1, -1, 1, -1, 0],
            "020": [1, 0, -1, 0, 0, 0, 1, 0, -1],
            "022": [2, 0, 2],
            "100": [1, 0, -1, 0, 0, 0, -1, 0, 1],
            "102": [2, 0, -2],
            "110": [2, 0, -2],
            "112": [4],
            "220": [2, -2, 0],
            "221": [4],
            "222": [4],
        },
        [0, 12, 20, 10],
    ),
    (69, 145): (
        [4, 6, 8, 10, 36, 38, 48, 55, 56, 59],
        {
            "001": [1, 0, -1, 0, -1, -1, 1, 1, 0],
            "011": [0, -2, 2],
            "020": [1, 1, 0, 1, 1, 0, 0, 0, 0],
            "021": [2, 2, 0],
            "100": [1, 1, 0, 0, 0, 0, -1, -1, 0],
            "101": [2, 0, -2],
            "120": [2, 2, 0],
            "121": [4],
            "202": [2, 0, -2],
            "210": [2, 0, 2],
            "211": [4],
            "222": [4],
        },
        [0, 12, 22, 11],
    ),
}


def check_dual(key, m):
    cover, coeffs, expected = DUALS[key]
    assert len(set(cover)) == len(cover) == expected[-1] - 1
    assert two_constants(m) == (key == (69, 145))
    sums = [0] * 4
    for word, coeff in coeffs.items():
        z = tuple(map(int, word))
        assert len(coeff) == 1 + len(WALSH[z])
        for i in ELIGIBLE[z, m[z]]:
            value = coeff[0] + sum(a * x[i] for a, x in zip(coeff[1:], WALSH[z]))
            assert value <= 4 * int(i in cover)
        for k in range(4):
            unit = [int(h == k) for h in range(4)]
            sums[k] += row_mass(unit, z) * coeff[0]
    assert sums == [4 * x for x in expected]


def root_check():
    lo, hi = Q(4760369624, 10**10), Q(4760369625, 10**10)

    def gap(p):
        t = 1 - 2 * p
        return 40 * t * (11 - t + t * t) - 21

    assert gap(lo) > 0 > gap(hi)
    t = 1 - 2 * lo
    assert 240 * t * t + 800 * t**3 < 1
    for i, c in enumerate(CORNERS):
        e, s, a, _ = c
        assert min(c) >= 0
        if i:
            assert 11 * (a + e) + 21 * s == total(c)
        else:
            assert 10 * (a + e) + 18 * s == total(c)
    assert Q(CORNERS[2][1], total(CORNERS[2])) == Q(1, 60)
    assert Q(CORNERS[3][0], total(CORNERS[3])) == Q(1, 200)
    # Compare per-subset masses with the target independent activation.
    # Cubic polynomials are fixed by their values at these four points.
    for t in map(Q, range(4)):
        a, b = 240 * (1 - t) * t * t, 800 * t**3
        for j in range(4):
            b0, g0, g1, g2 = (Q(c[j], total(c)) for c in CORNERS)
            mix = (2 * int(j == 3) + b0 + (1 - a - b) * g0 + a * g1 + b * g2) / 4
            residual = (1 - t) ** j * t ** (3 - j) - mix
            assert residual == [0, 0, 1, -3][j] * (40 * t * (11 - t + t * t) - 21) / 440
    print("0.4760369624 < P < 0.4760369625")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    root_check()
    data = loads(decompress(Path(__file__).with_name("corners.json.gz").read_bytes()))
    family = list(cases())
    assert len(family) == len(data) == 4142
    specials = 0
    seen = set()
    for (a, b, *rows), (i, j, m) in zip(data, family):
        assert (i, j) == (a, b)
        active = CORNERS if two_constants(m) else CORNERS[:1]
        specials += int(two_constants(m))
        assert len(rows) == len(active)
        for c, row in zip(active, rows):
            check(c, m, row)
        if (i, j) in DUALS:
            check_dual((i, j), m)
            seen.add((i, j))
    assert seen == set(DUALS)
    assert specials == 680
    print(f"{len(data)} general lists, {specials} special lists, both duals verified.")


if __name__ == "__main__":
    main()
