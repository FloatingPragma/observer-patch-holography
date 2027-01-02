"""Compare a common massive equation and local clocks on every three-reader record."""

from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

LAB = run_path(str(Path(__file__).with_name("read.py")))
POINTS = ((1, 0), (0, 0), (0, 1))
CORNERS = (*POINTS, (1, 1))
HARMONICS = {(0, 0): 1, (1, 0): 5, (0, 1): 5, (1, 1): 7}


def parity(j):
    return 1 if j % 2 == 0 else -1


def scaled_cosine(m):
    """sqrt(2) cos(m pi/4) for odd m."""
    assert m % 2
    return 1 if m % 8 in (1, 7) else -1


def odd_grid(z, mode, tick):
    # cos(pi (l x + r y - h (t/T-1/4))) / cos(pi h/4)
    h = HARMONICS[mode]
    j = sum(p * w for p, w in zip(z, mode, strict=True))
    return scaled_cosine(4 * j + h * (1 - 2 * tick)) * scaled_cosine(h)


def solve(pair):
    a = tuple(F(x + y, 2) for x, y in pair)
    b = tuple(F(x - y, 2) for x, y in pair)
    corner = a[0] * a[1] * a[2]
    coeff = {
        mode: sum(
            v * odd_grid(z, mode, 0) for z, v in zip(CORNERS, (*a, corner), strict=True)
        )
        / 4
        for mode in HARMONICS
    }
    # cos(k x), sin(k x), sin(k y) map the three even amplitudes
    # at the measured points to b. Check the inverse symbolically in
    # 1 and cos(k), retaining the coefficient of sin(k) as a product.
    left, centre, right = b
    even = []
    for x, y in POINTS:
        # sin(k) times the sine amplitudes are left-centre*cos(k)
        # and right-centre. At integer coordinates 0 or 1, cos(k x)
        # is 1-x+x*cos(k), sin(k x) equals x*sin(k).
        even.append(
            (
                centre * (1 - x) + x * left + y * (right - centre),
                centre * x - x * centre,
            )
        )
    assert tuple(z[0] for z in even) == b
    assert all(y == 0 for x, y in even)
    return a, tuple(x for x, _ in even), coeff


def check():
    # Minimum shell solution conditional on primary reversals, square
    # projections, unit rest harmonic and one spatial half-turn per arm.
    options = []
    for j in range(3, 6, 2):
        h2 = 2 * j * j - 1
        if isqrt(h2) ** 2 == h2:
            options.append((j, isqrt(h2)))
    assert options == [(5, 7)]
    assert all(h * h == 1 + 24 * (x * x + y * y) for (x, y), h in HARMONICS.items())
    assert 2**2 == 1 + 24 * F(1, 8)
    raw = LAB["decompress"](LAB["FILE"].read_bytes())
    assert LAB["sha256"](raw).hexdigest() == LAB["DIGEST"]
    data = LAB["loads"](raw)
    later = 0
    pure = 0
    difference = set()
    for direction in (0, 1):
        rows = data[f"202/{direction}"]
        assert set(rows) == {"".join(p) for p in product("-bfo", repeat=3)}
        for label, (_, pages, _) in rows.items():
            signs = [LAB["contacts"](pages, *r) for r in LAB["READERS"]]
            a, b, coeff = solve([s[:2] for s in signs])
            for z, x, y, series in zip(POINTS, a, b, signs, strict=True):
                for i, observed in enumerate(series):
                    kg = sum(
                        weight * odd_grid(z, mode, i) for mode, weight in coeff.items()
                    ) + y * parity(i)
                    local = x * parity(i // 2) + y * parity(i)
                    assert kg == observed == local
                    later += i >= 2
            # At t=T/4 the even arm is zero. Express the central reading
            # in units of sqrt(2), using the same phase convention.
            quarter = sum(v * scaled_cosine(HARMONICS[m]) for m, v in coeff.items())
            assert quarter == a[0] * a[1] * a[2]
            if all(a):
                assert sum(v != 0 for v in coeff.values()) == 1
                pure += 1
                if quarter != a[1]:
                    difference.add(label)
    assert later == 3840 and pure == 16
    assert difference == {"off", "ffo", "oof", "foo"}
    print(
        later,
        "later signs agree with both descriptions. Opposite quarter readings:",
        sorted(difference),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
