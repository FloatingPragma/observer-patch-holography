"""Receipt, censor, transfer-cone and home-address controls on the fresh L1 panel."""

import json

import numpy as np
import pytest

from . import repeat as r


@pytest.fixture(scope="module")
def measured():
    data = r.report()
    assert data == json.loads(r.OUT.read_bytes())
    return data


@pytest.mark.parametrize(
    "name,writes,counts",
    [("stream", 2504, [72, 14, 31, 67]), ("addressed", 2649, [72, 17, 39, 75])],
)
def test_cohort(measured, name, writes, counts):
    panel = measured[name]
    assert (panel["runs"], panel["writes"]) == (94, writes)
    assert len(panel["trials"]) == 88 and all(p["prepared"] for p in panel["trials"])
    for label, candidates, n in zip(
        ("U", "C", "C_silent_through_6", "B"), (78, 42, 42, 82), counts, strict=True
    ):
        row = panel["counts"][label]
        assert row["candidates"] == candidates == n + row["competing"] + row["short"]
        assert row["eligible"] == n and all(g["hit"] == n for g in row["grades"])
    for seed in r.acquire.SEEDS:
        row = panel["by_seed"][str(seed)]
        assert row["all_strict"] == [seed <= 202612916] * 2 + [False]
        assert row["all_through_6"] == [True, True, False]
        assert row["opening_B"] == [True, True, seed <= 202612915]
        assert row["opening_C_silent"] == [True] * 3
        for mode in ("strict", "through_6"):
            group = row[mode]
            assert group["first_hit"] == [group["first_pair"]] * 3
            assert group["first_B_hit"] == [group["first_B"]] * 3
    assert panel["counts"]["43-11"]["grades"][2] == dict(
        early=0, late=10, silent=2, hit=0
    )
    assert [a["hit"] for a in panel["counts"]["20-18"]["grades"]] == [10, 12, 2]


def test_deadlines():
    control = dict(prepared=True, writes=7)
    row = dict(other_from=None, first=[-1, -1, -1])
    assert r.classify(control, row, 7) == "short"
    assert r.classify(control, row, 6) == ["silent"] * 3
    assert r.classify(control, row, 6, quiet=True) == ["hit"] * 3
    control["writes"] = 8
    row.update(other_from=7, first=[7, 7, 7])
    assert r.classify(control, row, 7) == "competing"
    assert r.classify(control, row, 6, quiet=True) == ["hit"] * 3


def test_home_matching(measured):
    coupling = measured["coupling"]
    assert len(coupling["changed"]) == 56
    assert [
        sum(t[k] is not None for t in coupling["changed"])
        for k in ("hands", "gains", "loops")
    ] == [56, 48, 48]
    for e, v in [(55, 23), (71, 2)]:
        a = coupling["challenge"][str(e)]
        for key, first, hand in (("stream", 4, 1), ("addressed", 6, -1)):
            case = a[key]
            assert case["vertex"] == v and case["hand49"] == [-1, hand]
            assert case["first"] == [first] * 3
            assert (12 in case["changed_gains_w4"]) == (key == "stream")


def test_backwards_cones_for_all_late_candidates():
    # Independent of the precomputed ring distances. Peel the cone one
    # step per loop reading, starting with only the requested vertex.
    saved = json.loads(r.OUT.read_bytes())
    for label, arms in (
        (
            "stream",
            {k: v for phase in r.acquire.PHASES for k, v in r.acquire.load(phase)},
        ),
        ("addressed", dict(r.matched.load())),
    ):
        edges, _ = r.chart.bearings(next(iter(arms.values()))[0])
        for p in saved[label]["trials"]:
            s, w, e = p["seed"], p["w"], p["e"]
            if w == 0:
                continue
            source = arms[s, 0, -1, 0]
            trial = arms[s, w, e, 0]
            loop, _, diff, _ = r.read.match(source, trial, e, 0, w)
            assert np.argwhere(diff[:w]).tolist() == [[w - 1, e]]
            diff[w - 1, e] = False
            for v, other, raw, *observed in p["vertices"]:
                for end in range(min(len(loop), 8)):
                    active = np.arange(42) == v
                    contaminated = False
                    for k in reversed(range(end)):
                        links = active[edges].any(axis=1)
                        contaminated |= bool(diff[k, links].any())
                        active[edges[links]] = True
                    assert contaminated == (other is not None and other <= end)
                for t, tol in zip([raw, *observed], [0, *r.read.LEVELS], strict=True):
                    present = np.flatnonzero(loop[:, v] > tol)
                    assert t == (present[0] if len(present) else -1)
