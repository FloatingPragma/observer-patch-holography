"""Independent finite spectra, an adversarial field and complete visit costs."""

from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import RATE
from . import floor, turns


@pytest.mark.parametrize("stock", (5, 1, 4))
def test_star_reaches_bound_with_an_ordinary_preparation(stock):
    for degree in (1, 2, 3):
        s = floor.star(stock, degree)
        lo = np.linalg.eigvalsh(s.hamiltonian)[0]-min(s.electric)
        assert abs(lo-floor.lower(stock, degree)) < 1e-13
        r = floor.witness(stock, degree)
        assert abs(r["price"]-lo) < 1e-13
        p = r["accepted"]
        assert .2 < p < 1
        assert r["width"] < 1e-9
        assert r["prepared"] == pytest.approx((1-p)*r["rejected"]+p*r["price"])


def test_separated_records_and_rare_output():
    a, b, neutral = floor.sample()["rows"]
    for row in (a, b, neutral):
        assert row["interval"][0] <= row["lower"] <= row["interval"][1]
    assert neutral["interval"][1] < b["interval"][0]
    assert b["interval"][1] < a["interval"][0]
    assert a["lower"] == pytest.approx(.00689859603)
    assert floor.binomial(10, 10, .01)[1] == 1
    assert floor.binomial(0, 10, .01)[1] == pytest.approx(1-.01**.1)


def test_all_inputs_at_unequal_extremes_on_two_junctions():
    edges = [(0, 1), (3, 5), (0, 2), (3, 0), (3, 4)]
    for stock, flux in ((1, (0, 1)), (5, (-1, -2))):
        for f in product(flux, repeat=len(edges)):
            labels = dict.fromkeys(range(6), 0)
            labels[0] = stock
            s = turns.Release(edges, labels, f)
            ident = np.eye(6)
            park = min(s.electric)
            assert np.linalg.eigvalsh(s.hamiltonian-park*ident)[0] >= floor.lower(stock)-1e-12
            # Price all inputs by pulling the live work banks back to the release.
            u = ident
            bill = np.zeros_like(ident, dtype=complex)
            for layer in s.layers:
                h = s._generator(layer)
                bill += u.conj().T @ (h-park*ident) @ u
                u = expm(-1j*h) @ u
            assert np.linalg.eigvalsh(bill)[0] >= floor.lower(stock, 1)-1e-12


def test_delay_changes_only_the_mean_first_sweep_price():
    for length in (1, 4, 16, 32):
        row = floor.wait(length)
        np.testing.assert_allclose(row["costs"], [0.]*(length-1)+[RATE], atol=1e-12)
        np.testing.assert_allclose(row["arrivals"][:-1], 0., atol=1e-12)
        assert row["arrivals"][-1] == pytest.approx(.4996980763)
        assert row["average"] == pytest.approx(RATE/length)
