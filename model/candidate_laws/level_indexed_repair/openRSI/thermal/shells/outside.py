"""Rational checks for OUTSIDE.md, including the sign records at 23."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path


def certificate():
    """One-sided rectangle sum. Return the bound per reversal in hbar."""
    eps, eta, q, beta = Q(1, 10000), Q(6, 5), Q(1, 25), 3
    count, scale = 1024, 10**9
    width = (Q(1, 2) - eps) / count
    total = 0
    previous = scale
    for i in range(1, count + 1):
        p = eps + i * width
        b2 = 4 * p * (1 - p)
        square = min(q * (2 - q), q**2 * (beta**2 / b2 - 1))
        term = isqrt((scale**2 * square.numerator) // square.denominator)
        assert term**2 <= scale**2 * square < (term + 1) ** 2
        assert 0 < term <= previous
        total += term
        previous = term
    assert total == 160860942670
    price = 2 * width * total / scale - q * beta * eta
    assert price == Q(6686385240733, 512000000000000)
    assert price - q * Q(1, 1000) > Q(13, 1000)
    return price


def controls():
    """Check the sharp paths at rational probabilities and phase angles."""
    for t in (Q(1, 20), Q(1, 2), Q(1), Q(7, 3)):
        # tan(phi/2)=t for the segment paid by A.
        cosine, sine = (1 - t**2) / (1 + t**2), 2 * t / (1 + t**2)
        q = 1 - cosine
        assert sine**2 == 2 * q - q**2
        assert (1 - cosine) / sine == sine - q * cosine / sine == t
        for d in (Q(1, 100), Q(1, 2), Q(1)):
            w, a = d * cosine / sine, d * t
            assert a + w > 0 and (a + w) ** 2 == w**2 + d**2
        # The central B segment has cos(phi)=-b/beta. Choose rational
        # b and sin(phi) via two independent half-angle parameters.
        for u in (Q(1, 3), Q(2, 3), Q(1)):
            p = u**2 / (1 + u**2)
            b = 2 * u / (1 + u**2)
            assert b**2 == 4 * p * (1 - p)
            for v in (Q(1, 9), Q(1, 4), Q(1, 2)):
                c = -(1 - v**2) / (1 + v**2)
                s = 2 * v / (1 + v**2)
                beta = -b / c
                if beta <= 1:
                    continue
                f = -q * s / c
                assert f**2 == q**2 * (beta**2 / b**2 - 1)
                assert f - q * c / s == q * beta / (b * s)
                assert (f < sine) == (b**2 > beta**2 * q / 2)
    # The weighted probability proof uses the outside budget cos(eta)
    # times its value. At the clipping boundary both weights coincide.
    for t in (Q(1, 4), Q(1, 2), Q(3, 4)):
        s, c = 2 * t / (1 + t**2), (1 - t**2) / (1 + t**2)
        p = (1 - s) / 2
        assert c**2 == 4 * p * (1 - p)


def check():
    records = run_path(str(Path(__file__).with_name("interval_action.py")))
    records["check"]()
    k = tuple(row[3][-1] - row[3][0] for row in records["TESTS"])
    assert k == (13, 18, 19, 23)
    controls()
    price = certificate()
    assert k[0] * price > Q(169, 1000)
    print(
        "Total unread work nonpositive, outside budget 6/5, action above 0.013 per change."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
