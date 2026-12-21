"""Verify all marked departures, the two decoders and the loop forecasts."""

import json
from hashlib import sha256
from math import log

import numpy as np
import pytest

from ..first_move import test_first_move as audit
from ..reading_check import check_readings
from . import launch as l
from . import launch_check as independent
from . import settle as s

pytestmark = pytest.mark.usefixtures("archive_arithmetic")

SMALL = (s.MOTION, s.LAUNCH, s.launch_pin())
LARGE = (s.THREE, s.LARGER, s.larger_pin())


@pytest.fixture(scope="module")
def reports():
    return {
        **json.loads((s.HERE / "launch.json").read_bytes()),
        **json.loads((s.HERE / "larger.json").read_bytes()),
    }


def test_integrals_and_likelihoods(reports):
    assert (
        sha256(independent.PACKET.read_bytes()).hexdigest()
        == "09c13f75a9454b3339f8d2017a93bbf16df7504c3c7a59de4a36eea9a99708d5"
    )
    alt = independent.report()
    published = json.loads((s.HERE / "launch_check.json").read_bytes())
    for key, r in reports.items():
        item = alt[key]
        assert item["trials"] == r["trials"] and item["miss"] == r["miss"]
        assert item["components"] == r["readings"]
        np.testing.assert_allclose(
            item["loop_log_ratio"], r["loop"]["log_ratio"], atol=1e-3, rtol=0
        )
        assert item["tail"] > 0.01
        for name, u in item["log_ratios"].items():
            np.testing.assert_allclose(
                u["total"], r["motion"][name]["log_ratio"], atol=1e-4, rtol=0
            )
            np.testing.assert_allclose(
                list(u.values()),
                list(published[key]["log_ratios"][name].values()),
                atol=1e-4,
                rtol=0,
            )
    assert alt["1963001"]["log_ratios"]["additive"]["double"] < 0
    assert all(x["total"] > log(3000) for x in alt["1963001"]["log_ratios"].values())
    assert all(alt[k]["log_ratios"]["additive"]["total"] < log(3000) for k in s.LAUNCH)


@pytest.mark.parametrize("args", [SMALL, LARGE])
def test_replay_and_selection(args, reports):
    manifest = json.loads(args[0].read_bytes())
    with np.load(independent.PACKET, allow_pickle=False) as packet:
        for key, h, t in s.verified(*args):
            row = reports[key]
            n = row["labels"]
            assert "seed" not in h and h["passes"] == row["writes"]
            assert (
                h["stop_flags"] == [3] * h["passes"] + [h["stop_flags"][-1]]
                and h["stop_flags"][-1] != 3
            )
            a, b = manifest["cases"][key]["seals"]
            assert (a["receiver"], b["receiver"]) == (0, len(h["faces"]) - 1)
            assert a["active_sha256"] == b["active_sha256"]
            assert row["max_difference"] <= l.TOL < row["stopped_difference"]
            head, _ = l.window.through(h, t, min(96, h["passes"] - 1))
            last, _ = l.window.through(h, t, head["passes"] + 1)
            assert head == json.loads(packet[key + "_prior"].item())
            assert last == json.loads(packet[key + "_through"].item())
            opening = t["lo"][0] - t["hi"][0]
            np.testing.assert_array_equal(packet[key + "_opening"], opening)
            for data, name in (("orders", "lab"), ("loops", "rate")):
                np.testing.assert_array_equal(
                    packet[key + "_" + data], t[name][: last["passes"]]
                )
            # Trace eligible neighbours backwards instead of flooding forwards.
            codes = l.sphere._codes(h).reshape(len(h["faces"]), -1, 3)
            loads = codes[:, :n, -1].T.astype(int) // 3 % 3
            ref = audit.reverse(h, loads)
            ref[:, 0] -= audit.settings.FIRST
            rows = np.array(list(l.releases(head, n)))
            np.testing.assert_array_equal(rows, ref)
            # Independent extraction from closing meters and actual next offers.
            ends = l.connection.Mesh(head).ends
            slots = {tuple(pair): k for k, pair in enumerate(ends)}
            address = np.array(
                [
                    [slots[tuple(sorted((home, peer)))] for peer in neighbors]
                    for home, neighbors in enumerate(h["neighbors"])
                ]
            )
            step, home, sign = rows.T
            peers = np.array(h["neighbors"])[home]
            at = address[home]
            closing = t["close"][step[:, None], at]
            rank = np.argsort(
                -closing * sign[:, None] * np.where(home[:, None] < peers, 1, -1),
                axis=1,
            )
            targets = np.take_along_axis(peers, rank, axis=1)
            np.testing.assert_array_equal(targets, t["lab"][step + 1, home])
            e = np.take_along_axis(at, rank, axis=1)
            lower = t["lo"][step[:, None] + 1, e] > t["hi"][step[:, None] + 1, e]
            moved = ((home[:, None] > targets) == lower) == (sign[:, None] > 0)
            y = np.where(moved.any(1), rank[np.arange(len(rank)), moved.argmax(1)], 3)
            np.testing.assert_array_equal(y, l.observed(h, t["lab"], rows, peers))
            # Truncate the delivered history before the forecast target.
            early, view = l.window.through(h, t, 7)
            for mode in (False, True):
                short = l.fields(early, view["lab"], opening, mode)
                original = l.fields(head, t["lab"][: head["passes"]], opening, mode)
                for current in short:
                    for got, want in zip(current, next(original), strict=True):
                        np.testing.assert_allclose(got, want, atol=1e-12, rtol=0)


def test_source_inversion(reports):
    with np.load(independent.PACKET, allow_pickle=False) as data:
        for key, item in reports.items():
            h = json.loads(data[key + "_through"].item())
            n = item["labels"]
            rows = np.asarray(list(l.releases(h, n)))
            peers = np.array(h["neighbors"])[rows[:, 1]]
            y = l.observed(h, data[key + "_orders"], rows, peers)
            rate = data[key + "_loops"][:n]
            # An analytic test of inversion with a fixed uniform control.
            p = np.full((len(rows), 3), 7 / 24)
            ctrl = l.extra(h, rate, rows, peers, y, p)
            a, b = ctrl["high"], ctrl["low"]
            assert (a, b) == (item["extra"]["high"], item["extra"]["low"])
            assert (
                item["extra"]["log_odds_bounds"][0]
                < 0
                < item["extra"]["log_odds_bounds"][1]
            )
            for d in ctrl["log_odds_bounds"]:
                np.testing.assert_allclose(
                    (a + b) * np.log((1 + np.exp(d)) / 2) - a * d, log(3000), atol=1e-9
                )
            check_readings(ctrl["expected_high"], (a + b) / 2)
