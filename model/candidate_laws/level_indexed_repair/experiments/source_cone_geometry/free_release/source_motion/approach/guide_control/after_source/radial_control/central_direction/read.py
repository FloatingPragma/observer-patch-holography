"""Test a movable centre using the four measured port standards at each fork."""

from fractions import Fraction as F
from math import acos, degrees, isqrt, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
SCALE = 10**12


def root_interval(x):
    """Rational interval for a nonnegative square root."""
    n = isqrt(x.numerator * SCALE**2 // x.denominator)
    return F(n, SCALE), F(n + 1, SCALE)


def measure(ds, members):
    c, p, y, f, o = members

    def gram(a, b):
        return (ds[y, a] + ds[y, b] - ds[a, b]) / 2

    def perp(a, b):
        return gram(a, b) - gram(a, p) * gram(b, p) / gram(p, p)

    f2, o2 = perp(f, f), perp(o, o)
    product = perp(f, o)
    assert 0 < product**2 < f2 * o2 and product > 0

    # Test the tenth range C-O from the nine others, treating P,Y,F as base.
    def normal(a, b):
        return perp(a, b) - perp(a, f) * perp(b, f) / f2

    c2, o_height2 = normal(c, c), normal(o, o)
    cov = normal(c, o)
    assert c2 > 0 and o_height2 > 0 and cov**2 < c2 * o_height2
    # Freeze the two candidate lengths before using the signed C-to-O column.
    projected_dot = gram(c, p) * gram(p, o) / gram(p, p) + perp(c, f) * perp(f, o) / f2
    closure = ds[y, c] + ds[y, o] - 2 * projected_dot
    spread = 2 * sqrt(c2 * o_height2)
    candidates = closure - spread, closure + spread
    assert 0 < candidates[0] < ds[c, o] < candidates[1]
    positive_dist2 = perp(c, c) - perp(c, o) ** 2 / o2
    assert positive_dist2 > 0 and perp(c, o) > 0 and perp(c, f) > 0
    # This weaker orientational exclusion persists at 1% independent distance error.
    assert BASE["perturbed"](ds, f, p, y, o, F(1, 100)) == (True, True)
    return dict(
        cos2=product**2 / (f2 * o2),
        f2=f2,
        o2=o2,
        neg_center2=perp(c, c),
        pos_center2=positive_dist2,
        held=tuple(map(sqrt, (*candidates, ds[c, o]))),
        reference=set(members),
    )


def check(box, dose):
    records = box["trials"]["ring"]
    results = {}
    for occ, src in records.items():
        for key, row in src["trials"].items():
            h, j = map(int, key.split("/"))
            ds = BASE["survey"](row, dose, box["roster"])
            results[h % 10**6, int(occ), j] = measure(ds, row["survey"]["members"])
    near, far = 15, 788132
    c = box["ring"][0]
    for occ in (0, 1):
        for j in range(3):
            assert results[near, occ, j]["reference"] & results[far, occ, j][
                "reference"
            ] == {c}
    for h in (near, far):
        one = results[h, 1, 1]
        two = results[h, 0, 2]
        phi = 180 - degrees(acos(sqrt(one["cos2"])))
        assert 101.5 < phi < 102
        assert 0.9 < sqrt(results[h, 0, 0]["neg_center2"]) < 1.1
        assert 0.75 < sqrt(one["pos_center2"]) < 1.02
        if one["cos2"] >= two["cos2"]:
            # theta_1 <= theta_2, hence cos(chi-theta_1)>0 and
            # cos(chi-theta_2)<0 cannot coincide where cos(chi)<0.
            assert dose == 96 or h == far
            threshold = None
        else:
            assert h == near and dose == 192
            c1, c2 = [root_interval(x["cos2"]) for x in (one, two)]
            s1, s2 = [root_interval(1 - x["cos2"]) for x in (one, two)]
            delta_low = s1[0] * c2[0] - c1[1] * s2[1]
            delta_high = s1[1] * c2[1] - c1[0] * s2[0]
            assert 0 < delta_low <= delta_high
            f_over_o = root_interval(results[h, 1, 2]["f2"] / two["o2"])
            lo = f_over_o[0] * s1[0] / delta_high
            hi = f_over_o[1] * s1[1] / delta_low
            assert F(6875088, 10000) < lo < hi < F(6875090, 10000)
            threshold = float((lo + hi) / 2)
        print(
            h,
            "minimum worst-case transverse azimuth change",
            round(phi / 2, 4),
            "single-phase centre shifts",
            round(sqrt(results[h, 0, 0]["neg_center2"]), 6),
            round(sqrt(one["pos_center2"]), 6),
            "three inward projections require",
            "impossible" if threshold is None else f"T_occ/T_vac > {threshold:.6f}",
            "C-O predicted short, long and observed",
            tuple(round(x, 5) for x in one["held"]),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for dose in (96, 192):
        archive = BASE["M"]["load"](HERE.parent / f"books{dose}.json.gz")
        for width, data in archive.items():
            print(width, dose)
            check(data, dose)
