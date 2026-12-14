"""Audit the work readout and the long-arm bounds with independent matrices."""

from fractions import Fraction

import numpy as np
import pytest
from scipy.linalg import eigvalsh_tridiagonal

from ...dynamics import RATE
from . import confinement, distance, turns, work


def check_filter(row):
    p = row["accepted"]
    assert 0 < p < 1
    assert row["prepared"] == pytest.approx((1-p)*row["rejected"]+p*row["price"])
    assert row["rejected"] > row["price"] > 0


def test_work_flags_and_refusals():
    rows = work.sample()["rows"]
    for name, row in rows.items():
        check_filter(row)
        f, *k = row["flags"]
        assert row["price"] == pytest.approx(f/4+2*RATE*sum(k))
        donor = (1 if name == "one" else 2)/12
        assert row["total"][0] < row["price"]+donor < row["total"][1]
    assert rows["singlet"]["addition"][1] < rows["one"]["addition"][0]
    assert rows["one"]["addition"][1] < rows["parallel"]["addition"][0]
    assert rows["orthogonal"]["width"] > .03
    assert rows["parallel"]["width"] < 1e-6
    with pytest.raises(ValueError):
        work.bounds([1]*4, .001)


@pytest.mark.parametrize("length", (1, 2, 3))
def test_cut_construction_against_charge_transport(length):
    pairs, edges, plain, twist = distance.matrices(length)
    labels = {i: 5 if i in (length, 2*length) else 0 for i in range(3*length+1)}
    for odd, h in ((False, plain), (True, twist)):
        s = turns.Release(edges, labels, [0]*len(edges), odd=odd)
        order = [pairs.index(tuple(i for i, t in enumerate(w) if t == 5)) for w in s.words]
        np.testing.assert_allclose(s.hamiltonian, h.toarray()[np.ix_(order, order)],
                                   atol=1e-13, rtol=0)
        for k, i in zip(*np.where(s.weights == -1), strict=True):
            for j in (i, s.swaps[k, i]):
                assert sum(abs(t) for t in s.fluxes[j]) >= 3*(length+1)


def test_separated_launches():
    rows = distance.survey()
    assert rows[0]["shift"] == pytest.approx(.1604632953)
    assert rows[4]["shift"] == pytest.approx(1.752117e-6, abs=1e-11)
    assert all(-1e-12 < r["shift"] < distance.bound(r["length"]) for r in rows)
    assert distance.bound(128) < Fraction(5, 10**18)
    assert abs(rows[-1]["parallel"] - 2*.13802008687) < 1e-7


def test_exact_bounds_and_independent_price_reader():
    rows = confinement.sample()["rows"]
    assert rows["end"]["interval"][1] < rows["inside"]["interval"][0]
    for name, row in rows.items():
        check_filter(row)
        lo, hi = row["limit"]["numerators"]
        x = np.arange(-23 if name == "inside" else 0, 24)
        diag = abs(x)/12+2*RATE
        diag[[0, -1]] -= RATE
        for extra in (0, RATE):
            d = diag + extra*(abs(x) == 23)
            e = eigvalsh_tridiagonal(d, np.full(len(x)-1, -RATE))[0]
            assert lo < e*row["limit"]["denominator"] < hi
        assert row["interval"][0] < row["price"] < row["interval"][1]
        assert row["width"] < .005
        assert row["price"] > hi/row["limit"]["denominator"]


def test_certificate_rejects_an_invented_limit(monkeypatch):
    for bogus in ((1, 2), (10**11, 2*10**11)):
        monkeypatch.setitem(confinement.BRACKETS, "inside", bogus)
        with pytest.raises(ValueError):
            confinement.certify("inside")
