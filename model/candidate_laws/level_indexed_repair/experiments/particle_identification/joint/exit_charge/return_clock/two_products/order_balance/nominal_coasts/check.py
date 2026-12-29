"""Blind direct-flight bounds and a held B forecast from a measured A band."""

from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARENT = runpy.run_path(str(HERE.parent / "read.py"))
H, L = F(1), F(2, 3)
RMIN = F(5, 12)
LIMIT = F(3, 2)


def calibrated_pairs():
    data = PARENT["BASE"]["load"](HERE.parent / "books.json.gz")
    for group in data["groups"]:
        for order, grants, expected in [
            ("AB", [(3, 3), (4, 4)], [(H, H), (L, L)]),
            ("BA", [(4, 4), (3, 3)], [(L, H), (H, L)]),
        ]:
            arms = group["cases"][order]
            hits, *_ = PARENT["audit"](
                arms, group["roster"], data["ring"] + data["rim"], grants
            )
            pairs = [
                (
                    next(x for i, x in h.items() if i >= 3),
                    next(y for i, y in h.items() if i < 3),
                )
                for h in hits
            ]
            assert pairs == expected
    runpy.run_path(str(HERE.parent / "speeds.py"))["direct_capture"]()


def squared_ratios(r):
    return (
        144 * (r + 1) ** 2 * (3 * r + 1) / ((2 * r + 1) * (12 * r + 13) ** 2),
        (3 * r + 1) * (18 * r + 13) ** 2 / (36 * (2 * r + 1) * (3 * r + 2) ** 2),
    )


def coast(r, x, y):
    """Squared speed of the candidate caught at work x, from the common reference work y."""
    p2 = y * (y + 2 * r)
    mass = (p2 - x * x) / (2 * x)
    return p2 / (x + mass) ** 2


def compact(s):
    """Monotone parameter from the lightest admissible reference to the infinite limit."""
    if s == 1:
        return LIMIT, LIMIT
    return squared_ratios(RMIN + s / (1 - s))


def locate(a2):
    lo, hi = F(0), F(1)
    for _ in range(56):
        mid = (lo + hi) / 2
        if compact(mid)[0] < a2:
            lo = mid
        else:
            hi = mid
    return lo, hi


def forecast(a2_lo, a2_hi):
    """Outward rational enclosure for B² from a closed timing interval for A²."""
    if a2_lo > a2_hi or a2_hi < F(289, 264) or a2_lo >= LIMIT:
        raise ValueError("A lies outside the nominal two-body range.")
    s_lo = locate(a2_lo)[0] if a2_lo > F(289, 264) else F(0)
    s_hi = locate(a2_hi)[1] if a2_hi < LIMIT else F(1)
    return compact(s_lo)[1], compact(s_hi)[1]


def main():
    calibrated_pairs()
    assert squared_ratios(RMIN) == (F(289, 264), F(5043, 3718))
    # These rational identities have numerator degree <= 12 after clearing factors.
    # Thirteen distinct exact evaluations identify the polynomials identically.
    for i in range(13):
        r = RMIN + i
        a2, b2 = squared_ratios(r)
        assert a2 == coast(r, H, L) / coast(r, H, H)
        assert b2 == coast(r, L, L) / coast(r, L, H)
        log_a = 2 / (r + 1) + 3 / (3 * r + 1) - 2 / (2 * r + 1) - 24 / (12 * r + 13)
        log_b = 3 / (3 * r + 1) + 36 / (18 * r + 13) - 2 / (2 * r + 1) - 6 / (3 * r + 2)
        assert log_a == 2 / ((r + 1) * (12 * r + 13)) + 1 / ((3 * r + 1) * (2 * r + 1))
        assert log_b == (18 * r * r + 45 * r + 20) / (
            (3 * r + 1) * (2 * r + 1) * (18 * r + 13) * (3 * r + 2)
        )
        assert b2 / a2 == (1 + 5 * (6 * r + 5) / (72 * (r + 1) * (3 * r + 2))) ** 2
    # The equal power and leading coefficients of each numerator/denominator give the limits.
    assert F(144 * 3, 2 * 12**2) == F(3 * 18**2, 36 * 2 * 3**2) == LIMIT
    assert squared_ratios(F(1)) == (F(768, 625), F(961, 675))
    a2_lo, a2_hi = F("1.10850") ** 2, F("1.10853") ** 2
    lo, hi = forecast(a2_lo, a2_hi)
    assert lo < F(961, 675) < hi
    assert F("1.19316") ** 2 < lo <= hi < F("1.19321") ** 2
    assert forecast(0, 2) == (F(5043, 3718), LIMIT)
    try:
        forecast(F(1), F(1))
    except ValueError:
        pass
    else:
        raise AssertionError(
            "Inclusive-meter prediction accepted by unequal-work channel."
        )
    print("Both recorded priorities and all four actual pairs agree.")
    print("A² in [289/264, 3/2); B² in [5043/3718, 3/2), with B>A.")
    print(
        "Hypothetical measured A in [1.10850,1.10853] requires B in (1.19316,1.19321)."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
