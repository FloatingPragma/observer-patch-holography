"""Counted comparisons and independent controls on the same pair of exchanges."""

import numpy as np
import pytest

from ...dynamics import RATE
from . import background, fringes, impulse, local, meter, response, work
from .bank import Bank, settings
from .release import Release


def contains(interval, x):
    assert interval[0] <= x <= interval[1]


def test_fringe_readers_and_alias_refusals():
    s = Release(fork=True)
    a, (d, high), _ = settings(s)
    table = fringes.rates(s)
    assert abs(fringes.angle(table[0, 0])-a) < 1e-13
    for j in range(3):
        other = fringes.rates(Release(full=True, lead=2), j)
        assert np.max(abs(table-other)) < 1e-10
    fit = fringes.sample(s)["sampled"]
    for name, price in (("light", d), ("heavy", high)):
        contains(fit[name]["rest"], price)
        contains(fit[name]["inertia"], price/RATE**2)
        contains(fit[name]["slope"], RATE**2)
    assert fit["light"]["rest"][0] > .0011
    assert fit["light"]["rest"][1] < .00111
    with pytest.raises(ValueError):
        fringes.read(np.ones_like(table)/2, .001)
    table[0, 0, 3] -= .1
    with pytest.raises(ValueError, match="mean"):
        fringes.read(table, .001)


def test_paired_background_reversal_and_prediction_from_a_colour():
    s = Release(fork=True)
    _, (d, _), _ = settings(s)
    result = background.compare(2)["sampled"]
    assert result["signed"][0][1] < 0 < result["signed"][1][0]
    contains(result["field"], 1/24)
    contains(result["energy"], d)
    assert result["energy"][0] > .00109
    attempt = background.transfer()
    predicted = attempt["prediction"]
    actual = attempt["check"]["sampled"]["light"]["rest"]
    assert .001 < predicted[0] < actual[0] <= d <= actual[1] < predicted[1] < .0012
    colour = attempt["colour"]
    lo, hi = colour["sampled"]["energy"]
    assert hi*3 < predicted[0] and lo > 0
    # A price linear in charge underestimates the light line.
    assert background.predict(colour["sampled"], 1, np.sqrt(3))[1] < actual[0]
    with pytest.raises(ValueError):
        background.predict(colour["sampled"], 0, -3)


def test_an_axial_tie_is_broken_by_the_spin_reports():
    s = Release(fork=True)
    stripped = Release(fork=True, polar=False)
    for j in range(3):
        assert np.max(abs(fringes.rates(s, j)-fringes.rates(stripped, j))) < 1e-10
        expected, observed = response.probe(j, full=True)
        assert np.max(abs(observed-expected)) < 1e-11
        _, lost = response.probe(j, polar=False)
        assert np.max(abs(lost-expected)) > .9
        assert np.max(abs(lost[:, :, 0]-lost[:, :, 1])) < 1e-12
    counted = response.sample()
    assert counted["contrast"][0][0] > .6
    assert counted["contrast"][1][1] < -.12
    assert np.max(abs(np.array(counted["hits"])/counted["trials"]-expected)) < counted["error"]


def test_impulses_with_both_signs_and_different_axes():
    d = settings(Release(fork=True))[1][0]
    for hole in (False, True):
        for j in range(3):
            p = impulse.measure(j, full=True, hole=hole)
            r = impulse.read(p, 1e-10, hole=hole)
            contains(r["energy"], d)
            contains(r["speed"], RATE)
            contains(r["inertia"], d/RATE**2)
    fit = impulse.sample()["sampled"]
    contains(fit["inertia"], d/RATE**2)
    assert fit["inertia"][0] > .001


def test_two_signed_returns_on_the_occupied_reference():
    s = Release(fork=True)
    b = Bank(s)
    d = settings(s)[1][0]
    trials = local.sample(b)
    for name, sign in (("positive", 1), ("negative", -1)):
        interval = trials[name]["sampled"]["energy"]
        contains(interval, sign*d)
        assert min(sign*x for x in interval) > .0009
        p = local.reports(s, site=17, negative=sign < 0)
        q = np.array(trials[name]["rates"])
        assert np.max(abs(p[:, 1]-p[:, 0]-q[:, 1]+q[:, 0])) < 1e-11
    # Test the assumed rejection band on the complete unfiltered spectrum.
    gaps = abs(np.linalg.eigvalsh(s.h.toarray())-fringes.reference(s))
    assert np.sum(gaps < 1) == 4 and max(gaps) < 2*np.pi-1


@pytest.mark.parametrize("hole", (False, True))
def test_store_scan_and_unreduced_transfer(hole):
    s = Release(fork=True)
    d = settings(s)[1][0]
    c = meter.Contact(Bank(s), hole=hole)
    report = work.measure(c)
    for j, scan in enumerate(report["scans"]):
        peak = scan["peak"]
        assert peak == scan["grid"][int(np.argmax(scan["returns"]))]
        assert peak["tick"] == report["records"][j]["tick"]
        assert peak["success"] > .999
        assert peak["tick"] == 37.125+(j != hole)
        assert abs(peak["success"]-scan["reverse"]["success"]) < 1e-10
        assert max(abs(row["residual"]) for row in scan["grid"]) < 1e-10
        for row in (peak, scan["grid"][0]):
            direct = c.transfer(j, row["tick"], full=True)
            assert abs(direct["success"]-row["success"]) < 1e-10
            assert np.max(abs(np.subtract(direct["flags"], row["flags"]))) < 1e-10
            assert abs(direct["residual"]) < 1e-10
            assert max(abs(direct["work"][k]-v) for k, v in row["work"].items()) < 1e-10
    for name in ("ideal", "sampled"):
        for interval in (report[name]["paired"], *report[name]["singles"]):
            contains(interval, d)
            assert interval[0] > .0005
    with pytest.raises(ValueError, match="occupation"):
        work.read(np.zeros((2, 8, 2)), hole)
