"""Audit the moving phase, its ambiguity and the travel-time comparison."""

import json
import shutil

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import geometry
from model.candidate_laws.unison.round_screen.spectra.identification import (
    impulse, turn_replay, turns,
)


def test_two_waves_and_undetermined_orientation():
    t = np.arange(157)
    omega, nu = .045, .117
    z = np.exp(1j*(.4+omega*t))*np.cos(.2+nu*t)
    pair = (np.exp(1j*(.6+(omega+nu)*t))+np.exp(1j*(.2+(omega-nu)*t)))/2
    np.testing.assert_allclose(z, pair, atol=1e-14)
    np.testing.assert_allclose(z, np.exp(1j*(.4+(omega+np.pi)*t))*np.cos(.2+(nu+np.pi)*t),
                               atol=1e-13)
    for k in (1, 4, 17):
        expected = np.exp(2j*(.4+omega*t[k:-k]))*np.sin(k*nu)**2
        np.testing.assert_allclose(turns.marker(z, k), expected, atol=1.e-14)
    motion, hand, predict = turns.fit(z)
    assert (motion, hand) == pytest.approx((omega, nu), abs=1.e-8)
    np.testing.assert_allclose(predict(t), z, atol=1.e-6)
    with pytest.raises(ValueError, match="axis"):
        turns.fit(np.exp(1j*t*omega))


def test_intervals_cover_noisy_cosines_and_report_conflicts():
    rng = np.random.default_rng(744)
    t = np.arange(112)
    for omega in (-1.51, -.7, .025, 0., 1.53):
        for nu in (.021, .37, 1.6, 2.95):
            clean = np.exp(1j*(omega*t+2.7))*np.cos(nu*t-.13)
            z = clean+.01*np.exp(1j*rng.uniform(-np.pi, np.pi, size=len(t)))
            result = turns.enclose(z, .01)
            for key, actual in (("turn", omega), ("clock", nu)):
                assert result[key][0] <= actual <= result[key][1]
    with pytest.raises(ValueError, match="bearing"):
        turns.enclose(np.zeros(25), .01)
    clean[53] *= 1j
    with pytest.raises(ValueError, match="compatible|inconsistent"):
        turns.enclose(clean, .001)


def test_round_path_enclosure_permits_a_dilating_standard():
    # Build three distinct circles with common phase conversion and additive delay.
    # Check every one of them against both the spherical and planar range formulas.
    for phi_index in (1, 2):
        for curvature in (False, True):
            theta = turns.PHI[phi_index]
            for radius in (.25, .6, .9):
                c = .045
                angle = 2*np.arcsin(radius*np.sin(theta/2)) if curvature else 2*radius*np.sin(theta/2)
                omega, gain = -.027, .926
                ratio = gain*np.sqrt(1-(omega*radius/c)**2)
                stationary = dict(turn=[0., 0.], clock=[.12, .12])
                moving = dict(turn=[omega]*2, clock=[.12*ratio]*2)
                test = dict(delays=[[angle/c+1.6]*2]*2,
                            stand=dict(forward=stationary, separate=stationary),
                            back=dict(forward=moving, separate=moving))
                bound = turns.dilation(test, "back", phi_index, 2.)
                assert bound["conversion"][0] <= gain <= bound["conversion"][1]


def test_both_station_pairs_and_the_held_sites(monkeypatch):
    monkeypatch.setattr(geometry, "chart", lambda _: pytest.fail("round chart used"))
    monkeypatch.setattr(impulse, "paired", lambda *_: pytest.fail("twin used"))
    result = turns.measure()
    saved = json.loads((turns.HERE/"clock_comparison.json").read_bytes())
    assert result["inputs"] == saved["inputs"]
    assert len(result["outside"]) == 9
    assert max(result["outside"].values()) < .0021
    rings = result["rings"]
    assert [r["step"] for r in rings] == [2, 4, 8]
    for ring, expected in zip(rings, saved["rings"], strict=True):
        assert ring["stand"]["stationary"] < .002
        assert abs(ring["stand"]["turn"]) < .00002
        for direction, sign in (("forward", 1), ("back", -1)):
            case = ring[direction]
            assert .030 < sign*case["turn"] < .031
            assert case["held"] < .0014
            assert case["stationary"] > .5
            assert case["clock"] == pytest.approx(expected[direction]["clock"], abs=1.e-7)
            for pair in ("forward", "separate"):
                for key in ("turn", "clock"):
                    assert case[pair][key][0] < case[key] < case[pair][key][1]
                    # Both intervals also contain the phase prediction from the other ring.
                    assert case[pair][key][0] < rings[-1][direction][key] < case[pair][key][1]
            for test in case["tests"]:
                assert test["conversion"][1] < 1.
    for direction in ("forward", "back"):
        assert result["excess_delay"][direction][0] > 1.7
        assert result["excess_delay"][direction][1] > 6.
        for i in (0, 1):
            small = rings[0][direction]["tests"][i]
            large = rings[2][direction]["tests"][i]
            assert small["conversion"][1] < large["conversion"][0]


def test_monitoring_uses_only_deposited_records(tmp_path):
    shutil.copyfile(turns.HERE/"turns.json", tmp_path/"turns.json")
    records = turns.records()
    seed = turn_replay.PLAN[2]["forward"]
    records[seed][1, 1, 1] += 1
    np.savez(tmp_path/"turns.npz", **{str(s): arr for s, arr in records.items()})
    with pytest.raises(ValueError, match="changed readings"):
        turns.records(tmp_path)
