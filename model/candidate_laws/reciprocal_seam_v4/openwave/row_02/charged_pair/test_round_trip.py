"""Cross-level ratios and a two-way signal test with no shared clock unit."""

from hashlib import sha256
import json
from math import asin, pi, sin
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from ...row_23 import held_scale as held
from ...row_23 import turn_scale
from ...slice202 import window
from .. import one_calibration, planck
from . import catalogue
from . import round_trip as trip
from .meter import iv, probability

ROOT = Path(__file__).parent
DATA = json.loads((ROOT / "round_trip.json").read_bytes())


def test_signal_and_scale_free_bound():
    check(trip.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    for panel in DATA["panels"]:
        for n, trial in enumerate(panel["trials"], 1):
            (p, off, on), (q, _, _) = trial["rates"]
            assert p-q > .030 and abs(off-on) > .004
            assert trial["counts"] == 4*n+3
            assert trial["receiver"] == [4129, 4130, 4137][n-1]
            assert trial["speed_floor"] <= 4*n/(4*n+3)
            assert trial["rest_floor"] > (4*n/(4*n+3))**2
        assert trial["factor"] > (5212 if panel["field"] in (-1, -2) else 579)


def test_no_return_without_a_second_leg():
    source = json.loads((ROOT / "send_line.json").read_bytes())
    layers = trip.m.visits(trip.m.waves.wiring(False))
    for row in source["panels"]:
        frozen = trip.experiment(row, layers, rate=0.)
        for n, rows in enumerate(frozen, 1):
            assert rows[0] == rows[1] and rows[0][0] == 0
            with pytest.raises(ValueError, match="signal"):
                trip.limits(rows, n, [2, 3], [.1, .2])
    for rates in ([[.3, .2, .2], [.1, .1, .2]], [[.2, .2, .3], [.2, .1, .2]]):
        with pytest.raises(ValueError, match="signal"):
            trip.limits(rates, 1, [2, 3], [.1, .2])


def test_which_event_can_change_a_record():
    # Keep only path support. Starting at the inner site, no earlier count
    # connects the two events, in either direction. A phase or unread local
    # record cannot affect a probability outside this support.
    layers = trip.m.visits(trip.m.waves.wiring(False))
    for n in (1, 2, 3):
        for start, end, steps in ((8, 8+2*n, 2*n), (8+2*n, 8, 2*n+1)):
            sites = {start}
            for k in range(steps):
                assert end not in sites
                pairs = [{e, e+1} for e in layers[k % 2] if e > 7]
                sites = sites.union(*(p for p in pairs if p & sites))
            assert end in sites


def test_local_ratio_without_a_shared_time_unit():
    short = json.loads((ROOT / "../staggered.json").read_bytes())
    assert short["path"][12] == 40 and short["local_counts_per_sweep"] == 6
    one = one_calibration.calibration(short["panels"]["-1"]["home"][:2])
    ratio = iv.mpf(one["absolute_chi"])/iv.mpf(one["exchange"])
    assert .01178839 < ratio.a < 1/(27*pi) < ratio.b < .01179025

    push = trip.send.push
    level4 = json.loads((ROOT / "source_push.json").read_bytes())
    on_guide = {}
    for trial in level4["panels"]:
        estimate = push.estimate(trial["blank"], trial["readings"])
        f = trial["field"]
        local = iv.mpf(estimate["push"])/72/iv.mpf(estimate["gain"])
        assert .0117892532 < local.a < 1/(27*pi) < local.b < .0117892569
        on_guide[f] = local
        assert .9998 < (ratio/local).a and (ratio/local).b < 1.0002

    raw = (ROOT / "../../slice202/long_13952.json").read_bytes()
    follow = json.loads((ROOT / "../../rest_reference/neutral_order.json").read_bytes())
    assert sha256(raw).hexdigest() == follow["long_sha256"]
    assert follow["manifest_sha256"] == window.PINS[window.RUN+"manifest.json"]
    assert len(follow["panels"]) == 12
    for name, setup in json.loads(raw)["panels"].items():
        # AB is first in the calibration file only for a first AB with lower at A.
        first = not setup["birth_first"] and setup["charge_A"] == -3
        pair = follow["panels"][name]["link_crossing_and_odd"][0 if first else 1]
        p, odd = map(probability, pair)
        f = setup["gate_reference"]
        remote = 2*(.5-odd)/p/(6*f+9)
        assert .0117892536 < remote.a < 1/(27*pi) < remote.b < .0117892565
        scale = remote/on_guide[f]
        assert .9999997 < scale.a < 1 < scale.b < 1.0000003
    # Replacing the quadratic price at high fields changes the inferred ratio
    # from the two-lower push even though the single-site tests are unchanged.
    high = level4["high"]
    alt = push.estimate(high["blank"], high["readings"])
    assert (iv.mpf(alt["push"])/72/iv.mpf(alt["gain"])).a > 1.08*ratio.b


def test_hidden_age_transfer_in_both_directions():
    # Infer a ratio at 1557806851–1557806850 without the age or a guide clock.
    old = held.t.OUT.read_bytes()
    data = json.loads(held.OUT.read_bytes())
    assert sha256(old).hexdigest() == data["transfer_range_sha256"]
    assert data["holders"][7:9] == [1557806851, 1557806850]
    flow, point = held.calibration(json.loads(old), data)
    assert abs(flow) > .00796
    # 8e-8 per reported mean including arithmetic. One signed mean, three
    # means in the inferred flow. Both use the same pulse average.
    error = iv.mpf([-1, 1])*8/10**8
    ratio = (iv.mpf(point*flow)+error)/(iv.mpf(flow)+3*error)
    assert .01177885 < ratio.a < ratio.b < .01179966
    # For a phase per count also assume the exchange scale agrees. Measure
    # it separately using the AB calibration on panel 00 at radius 13,952.
    bank = json.loads((ROOT / "../../rest_reference/neutral_order.json").read_bytes())
    gain, _ = catalogue.calibration(bank["panels"]["panel_00"]["link_crossing_and_odd"][0])
    clock = json.loads((ROOT / "single_end.json").read_bytes())
    for row in clock["panels"]:
        tilt = (3*row["field"]+4.5)*ratio
        normalized = tilt**2/(1+iv.sqrt(1+tilt**2))
        predicted = gain*normalized
        arm = row["ends"]["receiver"]
        lo, hi = arm["mean"]
        measured = iv.mpf(arm["mean"])/iv.mpf(arm["gain"])
        scale = normalized/measured
        assert .9982 < scale.a < 1 < scale.b < 1.0018
        assert normalized.a < measured.a and measured.b < normalized.b
        assert predicted.a < lo < hi < predicted.b
        assert (predicted/iv.mpf([lo, hi])).a > .998
        assert (predicted/iv.mpf([lo, hi])).b < 1.002
        # A change in the local ratio alone would be visible at this precision.
        other = 1.25*tilt
        assert (gain*other**2/(1+iv.sqrt(1+other**2))).a > hi

    # Conversely, calibrate only on the Level 4 push, then use weighted
    # signs to predict remote contrasts with all ages and misses pooled.
    pulse = json.loads((ROOT / "source_push.json").read_bytes())["panels"][0]
    estimate = trip.send.push.estimate(pulse["blank"], pulse["readings"])
    local = iv.mpf(estimate["push"])/72/iv.mpf(estimate["gain"])
    for key in held.KEYS:
        assert len(data[key]) == 8
        for site, row in data[key].items():
            for tag in (("after", "changed") if site == "0" else ("after",)):
                forecast, observed = held.signals(row, float(local.mid), tag)
                delta = abs(forecast-observed)
                radius = (4*8e-8+float(local.delta)*abs(forecast))/float(local.a)+2*8e-8
                assert max(radius) < .0000274
                if tag == "after":
                    assert max(delta) < 1e-9 < min(radius)
                else:
                    assert min(delta) > .000066 > 2*max(radius)


def test_two_prices_at_level_202_predict_level_4_recoil_and_clock():
    calibration = json.loads(turn_scale.OUT.read_bytes())
    assert calibration["manifest"] == json.loads(held.OUT.read_bytes())["manifest"]
    fit = turn_scale.infer(calibration["rows"])
    # Outward padding in addition to the stated 1e-8 resolution per mean.
    pad = iv.mpf([-1, 1])*1e-13
    ratio = iv.mpf(list(fit["ratio"]))+pad
    gain = iv.mpf(list(fit["g"]))+pad
    impulse = 72*ratio*gain
    assert .6666652 < impulse.a < impulse.b < .6666682
    data = json.loads((ROOT / "source_push.json").read_bytes())
    clocks = json.loads((ROOT / "single_end.json").read_bytes())
    for push, row in zip(data["panels"], clocks["panels"], strict=True):
        f = push["field"]
        assert f == row["field"]
        t = (3*f+4.5)*ratio
        h = gain*t**2/(1+iv.sqrt(1+t**2))
        w = gain+h
        inertia = iv.sin(2*w)*(w/(gain*iv.sin(w)))**2
        if f in (-1, -2):
            assert .0001227946 < h.a < h.b < .0001227957
            assert 2.0001333 < inertia.a < inertia.b < 2.0001350
        else:
            assert .0011044613 < h.a < h.b < .0011044708
            assert 2.0012027 < inertia.a < inertia.b < 2.0012044
        obs = trip.send.push.estimate(push["blank"], push["readings"])
        for prediction, observed in ((inertia, obs["inertia"]), (impulse, obs["push"]),
                                     (h, row["ends"]["receiver"]["mean"])):
            assert prediction.a < observed[0] < observed[1] < prediction.b
    assert data["high"]["measured"]["push"][0] > impulse.b
    assert data["reduced"]["measured"]["inertia"][0] > inertia.b


def test_relative_phase_resolution_even_with_an_ideal_reference():
    history = window.read()
    count = history["observer_zero"]["intervals"]
    assert count == 13952 and history["initial_reports"] == 284099809
    for sign in (-1, 1):
        tick = planck.PLANCK_TIME+sign*planck.TIME_UNCERTAINTY
        phase = 511000/planck.ev(1., 1, tick_seconds=tick)
        half = count*phase/2
        assert 0 < half < half*history["initial_reports"] < pi/2
        assert 2.919e-19 < sin(half) < 2.920e-19
        assert sin(half*history["initial_reports"]) < 8.296e-11
        assert 5.350e22 < 2*asin(.9)/phase < 5.351e22
    # A resolved relative phase would pass the same ideal test.
    assert sin(count*.00012279509/2) > .75
