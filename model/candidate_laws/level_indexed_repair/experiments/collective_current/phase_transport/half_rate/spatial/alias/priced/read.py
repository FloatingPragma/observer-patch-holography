"""One affine work fit. Check its dispersion, sampled predictions and two-dose obstruction."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[1]
JOBS = BASE / "capital/extended/forecast/transfer/balance/ten/read.py"
FIT = run_path(str(BASE / "fit.py"))
W = run_path(str(BASE / "work.py"))
R = run_path(str(BASE.parents[1] / "work_ruler/collars/read.py"))


def gram(values, dose):
    # Symmetric matrix represented by left, mixed and right entries.
    a, b, h = [F(192 * x, dose) for x in values]
    return a, (a + b - h) / 2, b


def det(m):
    x, y, z = m
    return x * z - y * y


def survey():
    W["check"]()
    rows, _, _ = R["audit"]()
    bounded, full = [tuple(gram(rows[r][d], d) for d in (96, 192)) for r in (28, 150)]
    first, second = bounded
    assert first == (754, 270, 754) and second == (750, 269, 750)
    # Example in unscaled work units. K = wave vector divided by pi.
    c2 = F(121, 36)
    k2 = 8 / c2
    assert k2 == F(288, 121)
    assert [1 + c2 * k2 * u for u in (0, 1, 3)] == [1, 9, 25]
    projected = (F(4, 3) / k2, -F(2, 3) / k2, F(4, 3) / k2)
    assert projected[0] == F(121, 216)
    assert all(
        x / 576 - p == F(647, 864) for x, p in zip(first, projected, strict=True)
    )
    full_source = run_path(str(R["HERE"].parent / "full_screen/measure.py"))
    load = full_source["load"]
    folder = full_source["HERE"]
    row = load(folder / "purchase-4096-220.json.gz")
    assert all(
        col["artificial"] == 0 and col["lastFiredShell"] < 220
        for col in row["runs"].values()
    )
    prices, _ = full_source["paid_comparison"](
        row, 4096, load(folder / "ordered-4096.json.gz")
    )
    lm, lr, mr = full_source["PAIRS"]
    g = (prices[lm], (prices[lm] + prices[mr] - prices[lr]) / 2, prices[mr])
    assert tuple(12288 * x for x in g) == (16046, 5725, 16045)
    assert full == ((758, 277, 756), (755, 270, 747))
    # 36864 is a common denominator of 576 and 12288.
    # Check the previous exact large-budget certificate and all held prices.
    readings = full_source["audit"]()
    left, outer, right = full_source["PREDICTIONS"]
    for dose, measured in [
        (d, {lm: F(x, 3 * d), lr: F(z, 3 * d), mr: F(y, 3 * d)})
        for d, (x, y, z) in rows[150].items()
    ] + [
        (n, prices) for (n, r), prices in readings.items() if (n, r) != (2097152, 220)
    ]:
        for pair, (lo, hi, fee) in zip(
            full_source["PAIRS"], (left, outer, right), strict=True
        ):
            # Every possible limiting value in the certificate lies within
            # the corresponding error of this measurement.
            assert (
                measured[pair] - F(fee, dose)
                <= lo
                <= hi
                <= measured[pair] + F(fee, dose)
            )
    lo, hi = F("1.83290") ** 2, F("1.83300") ** 2
    plus = left[0] + right[0] - outer[1] / 2 - lo / 12
    minus = outer[0] / 2 - lo / 4
    cross = (right[1] - left[0]) / 2
    assert right[0] > left[1] and min(plus, minus) > 0 and plus * minus > cross**2
    assert outer[1] / 2 - hi / 4 < 0
    print("One limiting ruler, no dose-by-dose refit: 1.83290 < cT < 1.83300")
    fine = tuple(36864 * x for x in g)
    for coarse in full:
        parity_test(tuple(64 * x for x in coarse), fine)
    parity_test(first, second)
    print("Bounded and full Gram matrices in 1/576 work units", bounded, full)
    print("Whole screen at 4096 grants", g)


def parity_test(first, second):
    assert all(int(x) == x for x in first + second)
    assert all(x % 2 == 0 for x in first) and det(second) % 2 == 1
    # For odd a and positive n, A=[[a+n,-n],[-n,a+n]] has odd determinant.
    # M mod 2 is the identity. Verify the two possible reductions for A.
    for parity in (0, 1):
        A = (1 + parity, -parity, 1 + parity)

        def polynomial(m):
            x, y, z = m
            left, w, r = A
            return tuple(
                int(v % 2) for v in (det(m), 2 * y * w - x * r - z * left, det(A))
            )

        f, g = polynomial(first), polynomial(second)
        assert f == (0, 0, 1) and g[0] == g[-1] == 1
        # With f=s^2, the mod-2 resultant is g(0)^2 even when g has a linear term.


def check():
    bills = run_path(str(JOBS))["check"]()
    lab = FIT["LAB"]
    cos = FIT["scaled_cosine"]
    signs = 0
    differs = set()
    harmonics = {}
    for scan, choices in product((0, 1), product("fo", repeat=3)):
        key = "".join(choices)
        _, books, _ = W["archive"][f"202/{scan}"][key]
        pages = [lab["contacts"](books, *r) for r in lab["READERS"]]
        assert all(len(p) == 12 for p in pages)
        origin = pages[1][0]
        mode = tuple(int(p[0] != origin) for p in pages[::2])
        # Allocate the mode from spatial signs. Price it on separate copies.
        long, short, _ = map(sum, zip(*bills[key], strict=True))
        h = 1 + 2 * (long - 66)
        assert h == 1 + 2 * (short - 8) == 1 + 2 * sum(mode)
        harmonics[key] = h
        for (x, y), page in zip(FIT["POINTS"], pages, strict=True):
            wrap = x * mode[0] + y * mode[1]
            for i, observed in enumerate(page):
                assert origin * cos(4 * wrap + h * (1 - 2 * i)) * cos(h) == observed
                signs += i > 0
        if cos(h) != cos(FIT["HARMONICS"][mode]):
            differs.add(key)
    assert signs == 528 and differs == {"ofo", "fof"}
    print(
        "Harmonics",
        harmonics,
        "later signs",
        signs,
        "opposite to earlier fit",
        sorted(differs),
    )
    survey()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
