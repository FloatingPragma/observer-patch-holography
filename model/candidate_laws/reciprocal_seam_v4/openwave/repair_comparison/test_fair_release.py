"""Replay sharp re-entry from each actual stopped order, keeping the electric shifts."""

import json
from fractions import Fraction

import numpy as np
from flint import arb, ctx

from ...runner import check
from . import fair_release as f


def test_receipt_and_reciprocal_stops():
    check(f.report(), json.loads(f.OUT.read_text()))
    for label in range(1, 6):
        for e in (-3, 0, 85):
            row = f.reading(0, label, e)
            p = row["one"]
            measured = []
            for a, b, flux in (
                (0, label, e),
                (label, 0, -e),  # reverse the readers
                (label, 0, e + f.CHARGE_THIRDS[label]),  # re-enter after a flip
            ):
                pair = f.Sector(((0, 16),), {0: a, 16: b}, (flux,))
                measured.append(abs(pair.evolve(1)[1]) ** 2)
                np.testing.assert_allclose(
                    [abs(pair.evolve(n)[1]) ** 2 for n in (1, 2)],
                    [p, row["two_unread"]],
                    rtol=0,
                    atol=1e-13,
                )
                if (a, b) == (0, label):
                    ext = pair.exterior
                elif flux == -e:
                    assert pair.exterior == ext[::-1]
                else:
                    assert pair.exterior == ext
            first, _, second = measured
            actual = (1 - first) * first + first * (1 - second)
            assert abs(row["two_with_intermediate_read"] - actual) < 1e-13
    assert f.reading(0, 1, 85)["unread_ceiling"] < 0.497


def test_exact_history_and_timeout_accounting():
    # States: fresh trial, first stay, first flip, awaiting first return.
    for p in (Fraction(1, 2), Fraction(2, 5), Fraction(1, 37)):
        r = 1 - p
        trial, stay, flip, waiting, back, away = 1, 0, 0, 0, 0, 0
        for n in range(1, 43):
            away += flip * r
            back += waiting * p
            trial, stay, flip, waiting = (
                stay * r + flip * p,
                trial * r,
                trial * p,
                waiting * r + stay * p,
            )
            assert trial + stay + flip + waiting + back + away == 1
            if n == 2:
                assert away == p * r and back == 0
            if n % 2 == 0:
                assert f.stopped(p, n // 2) == {
                    "stops_swapped": away,
                    "stops_original": back,
                    "timeout_original": trial,
                    "timeout_swapped": waiting,
                }


def test_zero_field_budget_and_significant_coherent_bias():
    with ctx.workprec(128):
        g = arb.pi() / 4
        for j in (0, 1, 3):
            w = (g**2 + (arb(j**2) / 216) ** 2).sqrt()
            p = (g * w.sin() / w) ** 2
            q = p**2 + (1 - p) ** 2
            assert (q**21 - (1 - p) ** 43) / p < arb("1e-6")
            assert (q**20 - (1 - p) ** 41) / p > arb("1e-6")
            if j:
                assert (1 - (g / w) ** 2) / 2 > arb("1.7e-5")
