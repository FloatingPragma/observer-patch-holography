"""Direct local rotations, mismatched references and invisible charge prices."""

import json
from math import hypot, pi, sin
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from .. import planck
from . import single_end as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
JOINT = json.loads(Path(m.gap.__file__).with_suffix(".json").read_bytes())


def test_direct_clock_scale_excludes_the_contact_anchor():
    target = 511000/planck.ev(1., 1)
    assert 4.185e-23 < target < 4.186e-23
    for row in DATA["panels"]:
        first = row["field"] in (-1, -2)
        floor = hypot(pi/4, 1/72)-pi/4
        low, high = row["ends"]["receiver"]["mean"]
        assert high >= floor and (low < floor) == first
        for price in (low, high):
            seconds = planck.PLANCK_TIME*price/target
            assert abs(planck.ev(price, 1, tick_seconds=seconds)-511000) < 1e-8
            if first:
                assert 1.581e-25 < seconds < 1.582e-25
            for sign in (-1, 1):
                time = planck.PLANCK_TIME+sign*planck.TIME_UNCERTAINTY
                energy = planck.ev(price, 1, tick_seconds=time)
                assert energy/511000 > 2.93e18
                if first:
                    assert 1.499e24 < energy < 1.500e24
                else:
                    assert 1.348e25 < energy < 1.349e25


def test_complete_reading():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    for p, q in zip(DATA["panels"], JOINT["panels"], strict=True):
        assert p["field"] == q["field"] and p["strict"] == q["strict"]
        a, b = p["predicted_joint"]
        x, y = q["reading"]["clock_gap"]
        assert a < x < y < b and b-a < 2e-10
        for end in p["ends"].values():
            low, high = end["inertia"]
            x, y = q["reading"]["transferred_inertia"]
            assert low < x < y < high and high-low < 9e-6


@pytest.mark.parametrize("row", DATA["panels"])
def test_local_rotation_and_all_matched_probabilities(row):
    d = (2*row["field"]+3)/72
    g, w = pi/4, hypot(pi/4, d)
    for end in row["ends"].values():
        assert end["mean"][0] < w-g < end["mean"][1]
        assert end["gain"][0] < g < end["gain"][1]
        assert end["slope"][0] < d < end["slope"][1]
        assert end["inertia"][0] < sin(2*w)*(w/(g*sin(w)))**2 < end["inertia"][1]
        for j, t in enumerate((d, -d)):
            # Every spectral component, including leakage through the filter.
            angles = np.array([g+t-w, g+t+w])
            rays = np.exp(-1j*angles)
            filt = np.mean(rays[:, None]**np.arange(4), axis=1)**10
            assert abs(filt[1]) < 1e-12
            weights = np.array([1+t/w, 1-t/w])/2
            assert abs(filt[0])*weights[0] > .42
            for n, (x, y) in zip(m.OFFSETS, end["matched"][j], strict=True):
                z = (filt*rays**n) @ weights
                assert abs(4*(x+1j*y)-2-2j-z) < 3e-11


def test_bridge_and_base_price_control():
    base = DATA["panels"][0]["ends"]
    for measured in (m.panel(-1, -1), m.panel(-1, -2, shift=.237)):
        for end in m.ENDS:
            assert np.max(abs(np.subtract(base[end]["matched"], measured[end]["matched"]))) < 3e-11
    # Change only the central price. The joint phase fails the prediction.
    f, b = -1, -1
    links = m.gap.m.waves.wiring(False)
    source, _ = m.gap.m.flight(f, b, m.gap.m.visits(links))
    bank = m.gap.filter_bank(m.gap.matching(f, b), source, m.gap.m.terminal(b))[0]
    a, z, _ = m.gap.meter.signs(bank, 3)
    predicted = DATA["panels"][0]["predicted_joint"]
    assert abs(np.angle(z/a)-np.mean(predicted)+1/18) < 1e-8


def test_missed_launch_and_delay_mismatch():
    bank = np.array(DATA["panels"][0]["ends"]["receiver"]["matched"][0])
    with pytest.raises(ValueError, match="delay"):
        m.line(bank[[0, 1, 0]])
    with pytest.raises(ValueError, match="line"):
        m.line(np.full((3, 2), .5))
