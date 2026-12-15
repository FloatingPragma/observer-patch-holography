"""Check source, detector, work and competing explanations independently."""

import json
from math import sqrt

import numpy as np
import pytest
from scipy import sparse

from ...dynamics import RATE
from ..fixed_flight import training
from . import audit, exposure, forecast, graph, instruments, replay
from .instruments import N, PASSES, TRIALS, WAVES


@pytest.fixture(scope="module")
def result():
    return json.loads(json.dumps(replay.run(), allow_nan=False))


def test_counts_and_held_out_predictions(result):
    for row in result["rows"]:
        flags = row["preparation"]
        assert .94 < flags["emitted"] < .95
        assert abs(flags["keep"]+flags["refuse"]-1) < 1e-12
        assert flags["flags"]["both"] < .001
        target = forecast.predict(row["calibration"])
        assert target["gain"][0] < RATE < target["gain"][1]
        r = 1-sqrt((1+1/sqrt(5))/2)
        assert target["ratio"][0] < r < target["ratio"][1]
        for reverse, case in enumerate(row["cases"]):
            assert reverse == case["bridge_reversed"]
            check = case["report"]
            assert [v["agree"] for v in check["lines"]] == [True]+[not reverse]*3
            assert [v["agreements"] for v in check["local"]] == ([9, 5] if reverse else [16]*2)
            for u, wave in zip(check["lines"], case["waves"], strict=True):
                z = forecast.gap(RATE, r, u["k"], .6 if reverse else 1.)
                assert u["clock"][0] < z < u["clock"][1]
                assert u["work"][0] < z < u["work"][1]
                assert -1e-13 < wave["work"]-z < 7e-10
                assert sum(wave["filter"]) == TRIALS
                assert .024 < wave["success"] < .025
                rejected = sum(x["prob"]*x["energy"] for x in wave["rejects"])
                paid = wave["success"]*(wave["work"]+result["park"])
                assert abs(paid+rejected-3*RATE) < 1e-11


def test_charge_order_and_exchange(result):
    for row in result["rows"]:
        end = row["cases"][0]["terminal"]
        assert .0061 < end["admitted"]/TRIALS < .0062
        q = 6*row["side"]-3
        a, b = end["field"]["thirds"]
        assert a < q < b and b-a < .003
        for dark, counts in zip((0, 1, 0), end["order"], strict=True):
            assert sum(counts) == TRIALS
            assert counts[dark]/TRIALS < 1e-8 and counts[1-dark]/TRIALS > .006
        for dark, counts in enumerate(end["exchange"]):
            assert sum(counts) == TRIALS
            assert counts[dark]/TRIALS < 1e-8 and counts[1-dark]/TRIALS > .000037


def test_no_common_chord_speed_at_any_nonnegative_rest_price(result):
    for row in result["rows"]:
        a, b, c = row["cases"][0]["report"]["dispersion"]
        for key in ("shift", "slope"):
            assert 0 < a[key][0] and a[key][1] < b[key][0] and b[key][1] < c[key][0]
        assert a["slope"][1] < .00005648 and c["slope"][0] > .00005810


def test_electric_reversal(result):
    for a in result["singles"][:3]:
        b = result["singles"][-1]
        assert a["depth"] == b["depth"] == 19
        assert a["relative"] > 6*b["relative"] and a["gross"] < b["gross"]
        assert abs(b["field"]-9*a["field"]) < 1e-14
    assert abs(audit.path_price(5, 20)-b["field"]-1/12) < 1e-14


def test_each_priority(result):
    for row in result["rows"]:
        blocks = list(graph.edges(graph.lanes(row["side"], 0)))
        layers = audit.matchings(blocks)
        eye = sparse.eye(layers[0].shape[0])
        for a in layers:
            assert sparse.linalg.norm(a @ a-eye) < 1e-11
        assert sparse.linalg.norm(graph.generator(blocks)-RATE*(3*eye-sum(layers))) < 1e-11
        orders = row["one_port_schedule"]["orders"]
        assert len(orders) == 6
        for trial in orders:
            assert trial["variation"][0] > .34 and trial["variation"][1] > .59
            assert max(abs(p) for p in trial["cost"]) < 1e-12


def test_time_domain_filter_and_energy_meter():
    for side, y, _ in training.source():
        for k, _ in WAVES:
            gates = graph.lanes(side, k)
            e = exposure.Exposure(gates, y)
            for w, turn, _ in graph.branches(gates, y):
                if w < .01:
                    continue
                h = graph.ring(turn)
                price, u = np.linalg.eigh(h)
                delays = np.arange(N)[:, None]*(price-exposure.PARK)
                f = np.exp(-1j*delays).mean(axis=0)
                assert np.max(abs(f-exposure.filter_step(price))) < 1e-12
                x = u @ (f**PASSES*u[0].conj())
                odd = exposure.signs(x, turn)
                assert abs(np.vdot(x, h @ x)-exposure.PARK*np.vdot(x, x)
                           -2*RATE*np.array([sqrt(2), 1]) @ odd) < 1e-13
            assert e.keep[-1] > .024 and np.all(np.diff(e.keep) < 0)


def test_refuse_ambiguous_or_incomplete_counts(result):
    raw = result["rows"][0]["calibration"]
    with pytest.raises(ValueError):
        forecast.read([0, 1], raw["bearings"])
    with pytest.raises(ValueError):
        forecast.read(raw["tag"], [TRIALS//2]*2+[0]*11)
    with pytest.raises(ValueError):
        forecast.read(raw["tag"], raw["bearings"][:-1])
    for bad in (True, 1., -1, TRIALS+1):
        with pytest.raises(ValueError):
            instruments.interval(bad)
