"""Check all rendezvous, critical paths, two speeds and an omitted visit."""

import json

import numpy as np
import pytest

from . import schedule


def test_totals():
    data = schedule.report()
    saved = json.loads(schedule.OUT.read_bytes())
    for key in (
        "receipt",
        "meetings",
        "worst",
        "openings",
        "writes",
        "independent_passes",
        "trial_passes",
    ):
        assert data[key] == saved[key]
    assert data["meetings"] == 22920 and data["writes"] == 191
    assert data["worst"] == [202612914, 19]
    assert data["max_budget"] == pytest.approx(4.646586466391786, abs=1e-11)
    assert data["min_budget"] > 2.437 and data["trial_passes"] == 0
    assert data["independent_passes"] == 191
    assert sum(item["budget"] <= 4.64 for item in data["schedules"]) == 190


def test_every_deadline_and_witness():
    saved = json.loads(schedule.OUT.read_bytes())
    records = {(r["seed"], r["write"]): r for r in saved["schedules"]}
    for seed, (info, tape, _) in schedule.paths.controls().items():
        lengths, slot = schedule.sites(info)
        # Recompute each leg from the spherical cosine law, then relax
        # all precedence inequalities at once without the traversal order.
        edges, n = schedule.chart.bearings(info)
        vectors = schedule.chart.unit(
            np.vstack([n[edges].mean(axis=1), n[np.array(info["faces"])].mean(axis=1)])
        )
        d = np.arccos(np.clip(1 - schedule.RHO**2 * (1 - vectors @ vectors.T), -1, 1))
        homes = np.arange(80)
        for w, lab in enumerate(tape["lab"], 1):
            run = schedule.solve(lengths, slot, lab)
            ref = records[seed, w]
            order = slot[homes[:, None], lab]
            begin, end = order[:, 0], order[:, -1]
            start = d[homes + 120, begin]
            a, b = order[:, :-1].ravel(), order[:, 1:].ravel()
            delay = d[a, b]
            time = np.zeros(120)
            np.maximum.at(time, begin, start)
            for _ in range(120):
                before = time.copy()
                np.maximum.at(time, b, before[a] + delay)
                if np.array_equal(before, time):
                    break
            np.testing.assert_allclose(time, run["earliest"], rtol=0, atol=1e-12)
            assert np.all(time[end] + d[end, homes + 120] <= schedule.BUDGET)
            assert ref["budget"] == pytest.approx(
                max(time[end] + d[end, homes + 120]), abs=1e-12
            )
            chain = ref["contacts"]
            assert begin[ref["start"]] == chain[0] and end[ref["finish"]] == chain[-1]
            moves = set(zip(a, b, strict=True))
            assert all(x in moves for x in zip(chain, chain[1:]))
            witness = [120 + ref["start"], *chain, 120 + ref["finish"]]
            assert d[witness[:-1], witness[1:]].sum() == pytest.approx(
                ref["budget"], abs=1e-12
            )


def test_fifth_write_and_bad_visit():
    info, tape, _ = schedule.paths.controls()[202612914]
    d, slot = schedule.sites(info)
    visits = tape["lab"][4].copy()
    r = schedule.solve(d, slot, visits)
    assert r["budget"] == pytest.approx(3.124343185081627, abs=1e-12)
    np.testing.assert_array_equal(slot[39, visits[39]], [78, 77, 80])
    path = [78, 77, 80, 40, 44, 105]
    for a, b in zip(path, path[1:]):
        assert r["earliest"][b] >= r["earliest"][a] + d[a, b] - 1e-12
    assert d[path[:-1], path[1:]].sum() > schedule.TRIAL
    path.remove(77)
    assert d[path[:-1], path[1:]].sum() < schedule.TRIAL
    visits[39, 1] = visits[39, 0]
    with pytest.raises(ValueError, match="invalid appointment"):
        schedule.solve(d, slot, visits)
