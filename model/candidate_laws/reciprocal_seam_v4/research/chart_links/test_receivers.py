"""Direct site evolution, electric price controls, motion, reference and conversion."""

from math import cos, pi

import numpy as np
import pytest

from ...dynamics import RATE
from . import graph, meter, reference, sites, travel

M = 2*RATE*(1-cos(pi/5))


def test_measured_clock_and_electric_transfer():
    r = meter.sample()
    assert r["phase"][0] < M < r["phase"][1]
    assert r["phase"][1]-r["phase"][0] < 3e-6
    assert r["rate"][0] < RATE < r["rate"][1]
    assert r["field"][0] < 9/108 < r["field"][1]
    for row in r["rows"]:
        assert row["cost"][0] < M < row["cost"][1]
        assert row["work"] == pytest.approx(M)
        assert row["arrival"]+row["missed"] == pytest.approx(1.)
        assert row["chart"]+row["electric"] == pytest.approx(row["on"]+row["off"])
        assert row["on"]+row["off"] == pytest.approx(RATE*(2*row["plus"]-1))
        assert abs(row["electric"]) == pytest.approx(row["arrival"]/12)
    assert r["rows"][0]["arrival"] < .95 < r["rows"][1]["arrival"]
    for pair in r["opposed"]:
        assert pair["cost"][0] < M < pair["cost"][1]
        assert pair["field"][0] < 9/108 < pair["field"][1]
    with pytest.raises(ValueError):
        meter.opposite(r["rows"][1::-1], r["trials"], r["error"], r["rate"])
    with pytest.raises(ValueError):
        meter.phase(np.full((4, 2), .5), .001)
    with pytest.raises(ValueError):
        meter.cost([.001, .5], .01, r["rate"], r["field"], 1)


def test_site_launch_and_reversible_pair_latch():
    motion, work = travel.sample(), meter.sample()
    assert motion["model"]["rest"][0] < M < motion["model"]["rest"][1]
    assert motion["model"]["gain"][0] < RATE < motion["model"]["gain"][1]
    r = sites.replay(motion, work)
    assert np.array_equal(travel.signs(), sites.routing())
    assert r["receiver"][0]["joint"]-r["receiver"][1]["joint"] > .14
    assert r["weak"][0]["joint"] < r["weak"][1]["joint"]
    for row, bound in zip(r["receiver"], motion["forecast"], strict=True):
        assert sum(row["individual"]) == pytest.approx(row["joint"])
        for flag, (a, b) in bound.items():
            assert a < row[flag] < b
    for row, forecast in zip(r["wire"], work["predicted"], strict=True):
        assert forecast["interval"][0] <= row["arrival"] <= forecast["interval"][1]
        assert abs(row["arrival"]-row["recovery"]) < 1e-10
        assert abs(row["chart"]-forecast["prices"]*M*row["arrival"]) < 1e-10
        assert abs(row["residual"]) < 1e-10
        assert abs(row["on"]+row["off"]-row["chart"]-row["electric"]) < 1e-10
    with pytest.raises(ValueError):
        sites.replay(dict(motion, wait=8), work)
    with pytest.raises(ValueError):
        travel.fit(np.ones((5, 3))*.5, .01)


def test_motion_control_and_all_six_spatial_blocks():
    h = sites.operator()
    rng = np.random.default_rng(763)
    x = rng.normal(size=120)+1j*rng.normal(size=120)
    sense = np.block([[0*graph.I, -1j*graph.I], [1j*graph.I, 0*graph.I]])
    for j in range(sites.SIZE):
        p = 2*pi*j/sites.SIZE
        a = travel.release(p)
        pattern = np.exp(1j*p*np.arange(sites.SIZE))

        def full(z):
            return np.concatenate([np.kron(pattern, w) for w in np.split(z, 2)])

        assert np.linalg.norm(h @ full(x)-full(a @ x)) < 1e-10
        assert np.linalg.norm(sense @ a @ sense+travel.release(-p)) < 1e-10
        e = np.linalg.eigvalsh(a)
        assert min(abs(e)) >= M-1e-10
        if j:
            assert min(abs(e)) > M+.1
    r = travel.curvature()
    assert r["direct"][0] < M-.05
    np.testing.assert_allclose(r["inverse"], r["finite"], atol=2e-6)


def test_full_reference_and_subtracted_banks():
    fine = reference.ramp()
    coarse = reference.ramp(256, 1)
    assert fine["misses"] < 1.1e-8 and coarse["misses"] > .07
    assert fine["excess"] < 3e-8
    assert fine["before"]-fine["after"] == pytest.approx(fine["returned"]-fine["supplied"])
    result = reference.compare(travel.sample())
    assert result["fit"]["rest"][0] < M < result["fit"]["rest"][1]
    for i, hand in enumerate((1, -1)):
        site = sites.counts(hand)
        for key, row in zip(("transfer", "joint"), result["held"][i], strict=True):
            a, b = row["means"]
            assert a > 20 and abs(b-a-site[key]) < 1e-10
            assert abs(row["difference"]-site[key]) < result["error"]
        assert 80 < fine["loaded"][i]["net"] < fine["plain"][i]["net"] < 82
        assert fine["loaded"][i]["first"] == pytest.approx(fine["plain"][i]["first"])
