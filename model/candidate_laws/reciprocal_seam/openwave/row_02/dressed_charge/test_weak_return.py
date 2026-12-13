"""Audit one excess negative with a double returned to the source."""

from math import pi, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_return as r

f = r.f


def test_all_balances_and_preparation():
    assert len(r.WORDS) == 328860
    assert np.all(r.INDEX[tuple(r.WORDS.T)] == np.arange(len(r.WORDS)))
    assert np.all(r.FIELDS[r.SRC, 0] == -1.5) and np.all(r.FIELDS[r.DST, 0] == 1.5)
    assert np.all(r.PRICE[r.SRC] == 1.625) and np.all(r.PRICE[r.DST] == 1.625)
    # Backing thirds in H, Z and Y'. One negative remains parked at H.
    ab, ah, bc, az, by = r.FIELDS.T
    div = np.column_stack((ab+ah+az, -ab+bc+by, -ah, -bc, -az+1.5, -by-1.5))
    negative = np.column_stack([np.isin(r.WORDS[:, 1:], cell).sum(axis=1) for cell in f.CELLS])
    assert np.array_equal(div, [0, 0, 0, 0, 6, 3]-3*negative)
    for j, edge in enumerate(f.p.BRIDGES):
        a, b = r.swap(*edge)
        diff = r.FIELDS[b]-r.FIELDS[a]
        assert not np.delete(diff, j, axis=1).any()
        for u, v in ((0, 0), (0, 5), (5, 0), (5, 5)):
            flags = [np.any(r.WORDS[a, 1:] == i, axis=1) for i in edge]
            mask = (flags[0] == bool(u)) & (flags[1] == bool(v))
            assert np.all(diff[mask, j] == swap_term(u, v).flux)
    rate, start = r.launch()
    assert abs(rate-1/96) < 1e-14 and np.count_nonzero(start) == 12
    assert np.isclose(start@start, 1)
    assert r.witness() == 507 and 162**2 % 1009 == 10


def test_complete_flight_and_blind_surveys():
    data = r.run()
    h = r.generator()
    assert (h != h.T).nnz == 0
    start, stop = r.launch()[1], r.flight()
    np.testing.assert_allclose(np.linalg.norm(stop), 1, atol=1e-10, rtol=0)
    assert abs(start@(h@start)-np.vdot(stop, h@stop)) < 1e-9
    for name, state in (("opening", start), ("closure", stop)):
        price = abs(state)**2@r.PRICE
        lo, hi = data[name]["field"]
        assert lo <= price <= hi
    # The receiver's first resolved line is obtained without the low projector.
    rate, column = r.reception()
    bank = data["unit"]
    n = sum(bank["stages"][1:])
    assert abs(bank["stages"][-1]/n-rate) < 1e-7
    assert data["right"]["signed_change"][0] > data["right"]["both"][1] > rate
    lower = np.linalg.norm(f.star.basis().T@column)**2
    assert .00139 < lower < .00140
    for label, gain in (("unit", 1.), ("half", .5)):
        row = data[label]
        assert sum(row["stages"]) == r.TRIALS
        assert sum(row["totals"]) == row["stages"][-1]
        a, b = row["price"]
        assert a < gain*(5-sqrt(10)/2) < b < gain*800/233
        assert 0 < row["weight_floor"] <= lower
        assert row["window"][1] > 0
    assert data["unit"]["centre"] == 2*data["half"]["centre"]


def test_returning_charge_spin_and_marked_path():
    x, y, z, fast = r.currents()
    k = (10+7*sqrt(2)-2*sqrt(5)+7*sqrt(10))/60
    assert np.allclose(x.T@x, (9*k/11)**2/60*np.eye(4), atol=1e-14, rtol=0)
    assert np.linalg.norm(x@y+y@x) < 1e-14
    assert np.linalg.norm(fast@x-x@fast) < 1e-14
    assert np.isclose(np.linalg.norm(x@z+z@x)**2/np.linalg.norm(2*x@z)**2, .2)
    for key, value in dict(parallel=1, orthogonal=0, oblique=.2, fast=1, marked=.5).items():
        row = r.run()["spin"][key]
        assert sum(row["outputs"]) == row["stages"][-1]
        assert row["bright"][0] <= value <= row["bright"][1]


def test_electric_measurement_uses_the_finite_search_window():
    data = r.run()
    _, v = r.reception()
    i = data["unit"]["centre"]
    bins = np.arange(i-r.survey.WINDOW, i+r.survey.WINDOW+1)
    actual = r.resolved(v, i)
    probs = np.linalg.norm(actual, axis=0)**2
    np.testing.assert_allclose(probs, r.spectrum(v, 1.)[bins, 0], atol=1e-13)
    # The unscanned received column has broad energy support.
    h = r.survey.chamber()[0]
    assert 7.72 < np.vdot(v, h@v).real < 7.74
    mean = np.vdot(actual, h@actual).real/probs.sum()
    meter = data["electric"]
    assert meter["price"][0] <= mean <= meter["price"][1] < 800/233
    for setting in ("signal", "background"):
        for bank in meter[setting]["counts"]:
            assert sum(bank) == meter["trials"]
        # The last pair needs two distinct doubles in B.
        assert meter[setting]["counts"][-1][-1] == 0
    assert meter["background"]["price"][0] <= 0 <= meter["background"]["price"][1]


def test_standard_ignores_resolved_sidelobes():
    s = r.survey
    counts = np.rint(r.TRIALS*s.kernel(s.N*s.STEP/(2*pi))).astype(np.int64)
    assert s.peak(counts, r.TRIALS)[0] < np.argmax(counts)
    assert s.peak(counts, r.TRIALS, single=True)[0] == np.argmax(counts)
