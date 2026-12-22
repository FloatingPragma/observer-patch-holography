"""Independent checks of the timing examples and of the reserved signs and meters."""

import json
from math import cosh, sqrt
import numpy as np
import pytest
from ....unison_reply import packet
from ....unison_relay.echo.test_echo import compare
from ... import law
from . import radial as r, score, orders, sky


def test_certificate_and_controlled_readings(collect_archive_replay):
    data = score.report()
    compare(data, json.loads(score.OUT.read_text()))
    assert (data["cases"], data["writes"], data["receivers"], data["distinct"]) == (
        88,
        440,
        7040,
        15,
    )
    assert max(data["upper_on_short_arm"]) < 0.000007


def test_free_return_and_independent_optical_invariant():
    data = r.patch(r.BETA)
    h = data["H"]
    free = data["free"]
    x = r.R * h
    assert r.BETA**2 * cosh(h * free / r.BETA) + x * x == pytest.approx(cosh(h))
    assert 0 < data["low_radius"] < r.R and 0.99 < data["launch_speed"] < 1
    assert r.excursion() / r.R < 0.002
    v = r.excursion() * 2 * r.CYCLES
    assert sqrt(1 - v * v) == pytest.approx(free)
    info = next(iter(r.paths.controls().values()))[0]
    pts = sky.directions(info)
    _, models = r.frames(info)
    delta = models["patch"]["cost"]
    np.testing.assert_allclose(
        r.BETA**2 * np.cosh(h * delta / r.BETA) + x * x * (pts @ pts.T), 1, atol=1e-13
    )
    assert all(m["priority"] < m["free"] for m in models.values())


def test_no_intervention_and_held_out_results():
    for key, (i, t, g) in r.fresh.load():
        _, replay, hand = law.simulate(1, key[0], late=True)
        for name, v in t.items():
            np.testing.assert_array_equal(replay[name], v)
        np.testing.assert_array_equal(hand["hand"][: len(g)], g)
    data = r.report()
    stored = json.loads(r.OUT.read_text())
    for k in ("earlier", "reserve"):
        block = data[k]
        assert block == stored[k]
        n = 266 if k == "earlier" else 74
        assert block["writes"] == n
        assert [
            block["summary"][label]["passed"]
            for label in ("patch", "moving", "gentle", "stationary")
        ] == [n, n, 0, 0]
    assert data["instruments"] == 5040
    for key, values, ok in [("at12", 296, 280), ("all_vertices", 12432, 11803)]:
        result = data["field"][key]
        assert (result["values"], result["inside_95"]) == (values, ok)
        assert result["against"]["no_current"]["nats"] > 34
    assert data["field"]["at12"]["against"]["delay"]["nats"] == pytest.approx(
        0.12708525075
    )


def test_intervention_orders_and_retuned_control():
    report = orders.report()
    assert report == json.loads(orders.OUT.read_text())
    assert report["total"] == 7663 and report["unique_orders"] == 3240
    assert report["retuned_worst"] < 1 and report["retuned_excursion"] < 0.002
    for name, block in report["groups"].items():
        assert block["patch_misses"] == []
        assert len(block["flat_misses"]) == int(name in ("late", "paths"))
        for miss in block["flat_misses"]:
            assert miss["moving"]["budget"] > 0.82
            assert miss["patch"]["budget"] < 0.75
            # Re-sum the witness including both home legs.
            _, labs, orders_ = orders.raw(name)
            q = orders_[labs.index((miss["arm"], miss["write"]))]
            info = r.paths.controls()[202612914][0]
            slot, models = r.frames(info)
            contact = slot[np.arange(80)[:, None], q]
            w = miss["moving"]
            route = [120 + w["start"], *w["contacts"], 120 + w["finish"]]
            assert route[1] == contact[w["start"], 0]
            assert route[-2] == contact[w["finish"], -1]
            for a, b in zip(w["contacts"], w["contacts"][1:]):
                assert ((contact[:, :2] == a) & (contact[:, 1:] == b)).any()
            cost = models["moving"]["cost"]
            assert cost[route[:-1], route[1:]].sum() == pytest.approx(w["budget"])


def test_observer_chart_and_independent_order():
    data = sky.report()
    assert data == json.loads(sky.OUT.read_text())
    info, t, _ = dict(r.fresh.load())[sky.SEED, 0, -1, 0]
    assert data["receipt"] == packet.digest(r.fresh.paths("fresh")[0])
    slot, models = r.frames(info)
    cost = models["patch"]["cost"]
    a = r.BETA / r.patch(r.BETA)["H"]
    dist = np.array(data["range"][:200]) / a
    b = np.array(data["bearing"][:200])
    # The chart at 8 recovers all pair distances using the hyperbolic cosine rule.
    c = np.cosh(dist)
    s = np.sinh(dist)
    np.testing.assert_allclose(
        np.outer(c, c) - np.outer(s, s) * (b @ b.T),
        np.cosh(cost / a),
        rtol=0,
        atol=3e-11,
    )
    assert data["range"][128] == 0 and data["range"][208] > 0.055
    assert sum(x["ordered"] for x in data["frames"]) == 10026
    assert sum(x["extra"] for x in data["frames"]) == 40778
    # Independently close all appointment orders. No simultaneous
    # three-dimensional geometry is used in this part.
    visits = slot[np.arange(80)[:, None], t["lab"][10]]
    reach = np.zeros((120, 120), bool)
    reach[visits[:, :-1], visits[:, 1:]] = True
    for i in range(120):
        reach |= reach[:, [i]] & reach[[i], :]
    assert (
        reach[61, 5] and not reach[[61, 5], 60].any() and not reach[60, [61, 5]].any()
    )
    assert min(data["witness"]["determinants"]) > 0.0064
    points = sky.directions(info)
    for a, b, c in ((61, 68, 63), (5, 7, 63)):
        x, y, z = points[[a, b, c]]
        ends = points[[a, 60]]
        m = np.linalg.lstsq(ends, [x @ y, y @ z], rcond=None)[0]
        normal = np.cross(*ends)
        candidate = m + sqrt(1 - m @ m) * normal / np.linalg.norm(normal)
        assert np.linalg.norm(candidate) == pytest.approx(1)
        np.testing.assert_allclose(ends @ candidate, [x @ y, y @ z], atol=1e-14)
