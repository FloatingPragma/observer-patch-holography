"""Simultaneous enclosures from the first homes' unpulsed rates alone."""

from collections import Counter
from functools import cache

from flint import arb, ctx

from . import pair_spectrum as s

rows = cache(s.observations)


def band(p):
    # Binary fractions with denominator 2**48 are representable exactly.
    return arb(p, "1.75e-7")


def gap2(r):
    return (band(r.y) / (2 * band(r.p)) - 1).acos() ** 2


def test_transfer():
    with ctx.workprec(128):
        assert (
            arb(20000000).log() / (2 * s.pair_window.N)
            < (arb("1.75e-7") - arb("1e-10")) ** 2
        )
        first, last = s.calibration(rows())
        assert first.homes == (1510291373, 1510291365)
        assert last.homes == (1510635666, 1510630497)
        x, y = gap2(first), gap2(last)
        G = (256 * x - y) / 255
        g, chi = s.fit(first, last)
        assert abs(G.sqrt() / 2 - g) < 2.65e-7
        assert abs(((y - x) / 255).sqrt() - chi) < 7e-7
        count = 0
        for r in rows():
            if r in (first, last):
                continue
            count += 1
            t = r.q**4 - 1
            om = (((255 - t) * x + t * y) / 255).sqrt()
            assert om.overlaps(gap2(r).sqrt())
            if r.q == 3:
                assert ((7 * x + 8 * y) / 15).sqrt() - gap2(r).sqrt() > 0.00152
            for n, p in ((103, r.p103), (257, r.p257)):
                exact = G / om**2 * (n * om / 2).sin() ** 2
                assert exact.overlaps(band(p)) and abs(exact - band(p)) < 0.000074
                assert abs(s.predict(g, chi, r.q, n) - p) < 4.91e-6
            assert abs(exact - band(r.copied)) > 0.0034
        assert count == 350


def test_unknown_durations():
    with ctx.workprec(128):
        assert Counter((r.long, r.q) for r in rows()) == {
            (False, 1): 33,
            (False, 3): 12,
            (False, 4): 42,
            (True, 1): 113,
            (True, 3): 48,
            (True, 4): 104,
        }
        _, ref = s.calibration(rows())
        k = s.ratio2(band(ref.p), band(ref.y), 4)
        assert abs(k.sqrt() - arb("0.01178926")) < 1.23e-7
        point = s.ratio2(ref.p, ref.y, 4)
        for r in rows():
            if r == ref:
                continue
            p, y = band(r.p), band(r.y)
            a = s.ratio2(p, y, r.q)
            assert a.overlaps(k)
            assert abs((a / k).sqrt() - 1) < {1: 0.00255, 3: 0.000045, 4: 0.000022}[r.q]
            assert abs(4 * r.p * (1 - r.p) - r.p**2 * point * r.q**4 - r.y) < 2.06e-8
            if r.q == 3:
                assert y - (1 - (1 - 2 * p) ** 2 - p * p * k * 16 * r.q**2) > 0.00218
            if r.long:
                # Squared ratios of short to long projected length.
                for factor in (arb(2) / 6, arb(5) / 9):
                    assert a > k * factor
