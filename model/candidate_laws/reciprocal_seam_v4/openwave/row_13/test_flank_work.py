"""Recover the opening work from counted contacts and check its calibration limits."""

import json
from itertools import product
from math import pi

import numpy as np
import pytest

from ...dynamics import Sector
from . import flank_work as f


def test_local_rates_and_inversion():
    replay, saved = f.report(), json.loads(f.OUT.read_bytes())
    expected = json.loads(f.guide.OUT.read_bytes())
    for side, kind in product("NP", ("all", "with_flag")):
        ratios = []
        for end in ("left", "right"):
            record = saved[side][end][kind]
            np.testing.assert_allclose(
                replay[side][end][kind], record, atol=1e-8 * f.UNIT, rtol=0
            )
            flags, hops, odd = np.asarray(record) / f.UNIT
            for row, bounds in zip(
                (flags, hops),
                ((0.465, 0.232) if kind == "all" else (0.00109, 0.00054)),
                strict=True,
            ):
                a, b, c, d = row
                centre = (a + b) / 2
                assert (
                    centre - np.linalg.norm([a - centre, c - centre, d - centre]) - 4e-8
                    > bounds
                )
            r = (flags / 2 - odd) / hops
            np.testing.assert_allclose(r, r[0], atol=4e-9, rtol=0)
            assert max(abs(r)) < 0.03
            u = 1 + r**2
            inferred = np.arcsin(np.sqrt(u * hops / flags)) / np.sqrt(u)
            np.testing.assert_allclose(inferred, pi / 4, atol=4e-9, rtol=0)
            ratios.append(r)
        np.testing.assert_allclose(
            36 * (pi / 4) * sum(ratios),
            expected[side]["opening_rungs"] / 108,
            atol=1e-7,
            rtol=0,
        )
    assert replay["left_right_pairs"] == saved["left_right_pairs"]
    assert saved["manifest"] == replay["manifest"] == expected["manifest"]
    err = 1.53e-5 / (0.232 - 1e-5)
    assert 72 * ((pi / 4 + 0.0002) * err + 0.0002 * 0.03) < 1 / 216


@pytest.mark.parametrize("start,step", [(0, 1), (-3, 1), (0, -1)])
def test_native_exterior_detector_and_unread_copy(start, step):
    labels = {0: 0, 1: 3} if step == 1 else {0: 3, 1: 0}
    sector = Sector([(0, 1)], labels, [start])
    v = sector.evolve(1)
    assert sector.fluxes[1] == (start + step,)
    odd = (v - v[sector.swaps[0]]) / 2
    rates = f.probe(start**2 / 108, (start + step) ** 2 / 108)
    np.testing.assert_allclose(
        [1, abs(v[1]) ** 2, np.vdot(odd, odd).real], rates, rtol=0, atol=1e-13
    )
    marked = np.diag(abs(v) ** 2)
    assert np.trace(marked[:, sector.swaps[0]]) == 0
    assert abs(rates[2] - 0.5) > 0.0029


def test_unknown_homogeneous_price_and_blind_strip():
    chart = json.loads(f.guide.OUT.read_bytes())
    assert chart["near_at_8"][-1][1] < 420 and chart["wide_at_8"][-1][0] > 421
    for side in "NP":
        e0, e1, e2, e3 = chart[side]["cuts"]
        assert (e0 + 1, e3 - 1) == (e2, e1)
        # Nonquadratic asymmetric price with a uniform background.
        prices = [0.002, 0.004, 0.003, 0.031, 0.023, 0.011, 0.025, 0.006, 0.012, 0.001]
        for k in (-1, 0, 1):

            def price(e, prices=prices, k=k):
                return prices[e + k + 5]

            diffs = []
            for x, y in ((e0, e0 + 1), (e3, e3 - 1)):
                one, hop, odd = f.probe(price(x), price(y))
                diffs.append(2 * f.RATE * (one / 2 - odd) / hop)
            assert (
                abs(sum(diffs) - (price(e1) + price(e2) - price(e0) - price(e3)))
                < 1e-14
            )
        # Link 420 never admits a material arrival. Multiplying its tariff by
        # twenty can reverse the inferred P sign without changing a detector.
        altered = chart[side]["opening_rungs"] + 19 * (e2**2 - e3**2)
        assert altered == (55 if side == "N" else 4)
