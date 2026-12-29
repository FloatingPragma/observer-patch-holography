"""Cross-check the inverse on OPH's exact synthetic track panels, with a third held out."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import runpy


def solve(left, right):
    """Return transverse scale, squared beam mass fraction and both target ratios."""
    (h1, f1), (h2, f2) = sorted((left, right))
    assert 0 < h1 < h2
    a, b = 1 / h1, 1 / h2
    w1, w2 = (f1 - h1) / h1**2, (f2 - h2) / h2**2
    gap = a - b
    slope, level = (w1 - w2) / gap, b + 2 * w2
    assert slope >= 0 and level > 0
    disc = (gap + 2 * level)**2 + 8 * slope * gap * level
    root = Q(isqrt(disc.numerator), isqrt(disc.denominator))
    assert root**2 == disc, "This checker expects exact rational synthetic inputs"
    r = (2 * level - gap + root) / (4 * (1 + slope))
    assert r > 0 and r + 2 * slope * r**2 / (gap + 2 * r) == level
    t = b - r
    rho = 2 * t * slope / (gap + 2 * r)
    assert 0 < t < b and 0 <= rho < 1
    assert [rho * (z - t)**2 / (2 * t) - t / 2 for z in (a, b)] == [w1, w2]
    return 1 / (2 * t), rho, t / (gap + r), t / r


def third_target(rows, recover, scale, rho):
    """Use only the first two unordered pairs to freeze the prediction."""
    t = 1 / (2 * scale)
    candidates = recover(rows, calibrated=False)
    fits = {(h, f) for h, f in candidates if 0 < h < 1 / t and
            f == h + (rho * (1 - t * h)**2 - (t * h)**2) / (2 * t)}
    (fit,) = fits
    return fit


def stress(recover):
    """Try targets lighter than, equal to and heavier than the projectile."""
    counts = [0, 0, 0]
    for mass, scale, target in product(
        map(Q, (0, "1/2", "3/2", "19/10")),
        map(Q, ("2/3", 1, 2)),
        map(Q, ("1/10", "1/2", 1, "3/2", "19/10", 2, 8)),
    ):
        rho = (mass / 2)**2
        h = scale * 2 * target / (2 + target)
        f = scale * (1 - (4 - mass**2) / (2 + target)**2)
        events = []
        for i in range(1, 16):
            q = Q(i, 16)
            value = q * (h - f * q)
            if value > 0:
                events.append((min(q, 1 - q), value))
        for first, second in combinations(events, 2):
            if first[0] == second[0]:
                continue
            assert third_target([first, second], recover, scale, rho) == (h, f)
            counts[1 + (target > mass) - (target < mass)] += 1
    assert min(counts) > 0
    print("Pairs checked on lighter, equal and heavier targets", counts)


def check(baseline):
    # Both orientations of one observation fit different physical targets.
    c, rho = Q(1, 2), Q(0)
    t = 1 / (2 * c)
    for h, share in ((Q(4, 5), Q(1, 3)), (Q(3, 5), Q(2, 3))):
        assert 0 < h < 1 / t
        f = rho / (2 * t) + (1 - rho) * (h - t * h**2 / 2)
        assert share * (h - share * f) == Q(16, 75)
    assert solve((Q(5, 8), Q(5, 8)), (Q(5, 4), Q(35, 36))) == (
        Q(5, 4), Q(1, 9), Q(1, 3), Q(1)
    )
    hits = 0
    beam = product(map(Q, (2, 3, 7)), map(Q, (0, "1/4", 1, "3/2")), map(Q, ("1/3", "5/4", 3)))
    for energy, mass, c in beam:
        for x, y, z in combinations(map(Q, (1, 2, 3, 5, 8)), 3):
            curves = [baseline["observe"](energy, mass, m, c) for m in (x, y)]
            scale, rho, m1, m2 = solve(*curves[:2])
            assert (scale, rho, m1, m2) == (c, (mass / energy)**2, x / energy, y / energy)
            assert solve(curves[1], curves[0]) == (scale, rho, m1, m2)
            # Generate synthetic readings separately, then remove the prong labels.
            h0 = c * 2 * z / (energy + z)
            f0 = c * (1 - (energy**2 - mass**2) / (energy + z)**2)
            events = [(min(q, 1 - q), q * (h0 - f0 * q)) for q in baseline["SHARES"]]
            recover = baseline["kin"]["recover"]
            h, f = third_target(events[:2], recover, scale, rho)
            assert (h, f) == (h0, f0)
            for share, value in events[2:]:
                assert value in {q * (h - f * q) for q in (share, 1 - share)}
            curves.append((h, f))
            t = 1 / (2 * scale)
            assert f == h + h**2 * (rho * (1 / h - t)**2 / (2 * t) - t / 2)
            assert baseline["three_target_standard"](curves) == (rho, scale)
            hits += 1
    assert hits == 360
    print(hits, "two-target inversions verified,", 2 * hits, "held events matched")
    stress(baseline["kin"]["recover"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check(runpy.run_path(str(Path(__file__).with_name("two_targets.py"))))
