"""Retrace audit and one-detector controls on the delivered reports."""

from collections import Counter
from itertools import combinations
import json

import numpy as np
import pytest

from ...unison.round_screen import geometry
from ...unison_reply import front, packet
from ..exchange import acquire, remote
from . import matched, matched_runs, retrace


def saved(name):
    return json.loads((retrace.HERE / name).read_bytes())


def test_scan():
    r = retrace.report()
    assert r == saved("retrace.json")
    totals = sum((Counter(v) for v in r["panels"].values()), Counter())
    assert (r["distinct_arms"], totals["active_writes"]) == (1670, 36630)
    assert (totals["with_return"], totals["windows"]) == (232, 339)
    assert (totals["with_early_leg"], totals["early_leg_windows"]) == (212, 300)
    assert (totals["with_flat_conflict"], totals["flat_conflict_windows"]) == (91, 103)
    assert len(r["adjacent_writes"]) == totals["adjacent_writes"] == 18
    assert (
        sum(v["same_dispatch_and_route"] for v in r["paired_controls"].values()) == 35
    )
    assert list(r["matched_return_shifts"]) == ["delayed/127"]
    a, b = r["prelaunch_field_minus_plus"]
    assert a["total"] == pytest.approx(b["total"], abs=1e-12)
    assert a["total"] > 0.08


def test_route_from_local_slots():
    with np.load(acquire.DATA, allow_pickle=False) as f:
        for arm in range(3):
            info, t, h = packet.unpack(f, f"1-20-{arm}")
            w = front._words(info)
            for k, path in [(2, [14, 10, 15, 6]), (3, [6, 15, 10, 14])]:
                previous = -1
                for a, b in zip(path, path[1:]):
                    leave = t["lab"][k, a].tolist().index(b)
                    enter = t["lab"][k, b].tolist().index(a)
                    assert leave > previous
                    assert (w[k, a, leave], w[k, b, enter]) == (12, 28)
                    assert all(c == 10 for c in w[k, a, previous + 1 : leave])
                    previous = enter
            assert h[2, 6] == 0  # no independent detector sign at the turn
            assert t["lab"][3, 14].tolist() == [10, 13, 19]
            assert w[3, 14].tolist() == [28, 12, 40]
            bad = w.copy()
            bad[2, 14, 0] = 40
            with pytest.raises(ValueError, match="contact words"):
                list(retrace.stories(bad, t["lab"], 3))


def test_patch_bounds():
    info, _, _ = next(acquire.load())[1]
    x = geometry.chart(info["faces"]).xyz[info["faces"]]
    checked = 0
    for a, b in combinations(range(20), 2):
        if not set(info["faces"][a]).isdisjoint(info["faces"][b]):
            continue

        # Check all corner and edge midpoint candidates, independent of patches' order.
        def points(y):
            p = np.vstack((y, y + np.roll(y, 1, axis=0)))
            return p / np.linalg.norm(p, axis=1)[:, None]

        observed = np.linalg.norm(points(x[a])[:, None] - points(x[b]), axis=2).min()
        assert observed == pytest.approx(retrace.patch_chord(x[a], x[b]))
        checked += 1
    assert checked == 100


def test_matched_branches():
    r = matched.report()
    assert r == saved("matched.json")
    assert (r["runs"], r["distinct"], r["forecasts_met"]) == (12, 6, 9)
    assert r["pre_release_cost"][0] == pytest.approx(
        r["pre_release_cost"][2], abs=1e-12
    )
    assert r["even_shift"] == pytest.approx(-0.0590379012)
    for key, u, s in matched_runs.cases():
        row = r["rows"][key]
        k = 10 if s == 0 else 12
        if u is None:
            u = np.random.default_rng([remote.SEED, 127, 0]).random(k + 1)[-1]
        assert row["draws_through_29"] == k
        assert row["sign"] == (1 if u < row["threshold"] else -1)
        expected = 32 if row["sign"] == 1 else 31
        assert row["dates"] == [28, 29, 30, 31, expected, expected]


def test_only_one_draw_changes():
    for _, u, s in matched_runs.cases():
        native = remote.source(127, -1, s)([remote.SEED, 638])
        replacement = matched_runs.source(s, u)([remote.SEED, 638])
        # Initial sign reads, hold, first releases, intervention and later draws.
        sizes = [2 if s else 0] + [0] * 24 + [4, 2, 2, 2, 2, 6, 4, 11]
        for write, size in enumerate(sizes, 1):
            expected = native.random(size)
            if write == 30 and u is not None:
                expected[0] = u
            np.testing.assert_array_equal(
                replacement.random(size), expected, strict=True
            )
