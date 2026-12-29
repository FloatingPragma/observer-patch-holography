"""Identify the active contacts, verify each score and test delayed exposure."""
from itertools import product
from math import pi, sin, sqrt
from multiprocessing import Pool
import os

import numpy as np
import pytest

from . import arrival, early, loops, positive, service
from .. import law, return_net
from ...janus import network


def test_identification():
    assert 0.0065 < early.error_budget() < 0.0066
    for revised, records in enumerate((early.records(), arrival.records())):
        assert len(records) == 2
        for level, record in enumerate(records):
            n = 20*4**level
            assert len(record["flags"]) == n == record["homes"]
            assert record["count"] == 2304
            assert record["first"] == 51200000+level*100000+400000*revised
            for key in ("identification", "held_out"):
                assert len(bytes.fromhex(record[key])) == 32
            near = network.levels()[level][0].across.tolist()
            assert early.links(record["flags"]) == [
                (i, j) for j in range(n) if (i := return_net.route(near, j)) is not None]
            scores = early.assess(record, arrival=bool(revised))
            assert scores["positive"] == scores["links"] == (11, 60)[level]
            assert scores["excluded"] == 0
            assert len(scores["rings"]) == (1, 12)[level]
            assert all(len(r) == 5 for r in scores["rings"])
            assert tuple(scores["rings"][0]) == ((0, 1, 3, 4, 2), (0, 4, 12, 16, 8))[level]


def test_anonymous_and_ambiguous():
    tags = np.ones((24, 4), dtype=bool)
    flips = np.zeros_like(tags)
    flips[:, 1] = True
    with pytest.raises(ValueError):
        early.links(early.decode(tags, flips))
    tags[0, 0] = tags[-1, 3] = False
    for order in ([0, 1, 2, 3], [3, 0, 2, 1]):
        records = early.decode(tags[:, order], flips[:, order])
        assert early.links(records) == [(order.index(2), order.index(1))]
    with pytest.raises(ValueError):
        early.links(early.decode(tags[:19], flips[:19]))
    tags[0, 1] = False
    with pytest.raises(ValueError):
        early.decode(tags, flips)


def test_orientation_only():
    for level in (0, 1):
        for seed in range(51800000+level*100000, 51800006+level*100000):
            n = 20*4**level
            for (p, before), (q, after) in zip(law.preparation(n, seed),
                                              positive.prepare(n, seed), strict=True):
                assert p == q and before[1:] == after[1:]
                a, (j, bits) = before[0]
                b, (k, changed) = after[0]
                assert (a, j, bits & 2) == (b, k, changed & 2)
                x, y = law.reports(p, a, (j, bits), 1, None)
                assert law.reports(q, b, (k, changed), 1, None) == (x*y, 1)


def test_integrate_early_and_late():
    # Integrate every sign table on the real normal atlas, independently
    # of the frequency histograms and their two determinant magnitudes.
    proj = law.V @ law.U.T
    weights = proj / abs(proj).sum(axis=1)[:, None]
    for revised in (False, True):
        for i, p in enumerate(law.V):
            flag, forecast = [], []
            for j, v in enumerate(law.V):
                axis = i if p@v > 0 else network.opp[i]
                direction = 1 if axis == i else -1
                mean = weights @ (law.SIGN[j] if revised else service.odd(axis, j))
                # Conditional on both tags positive.
                flag.append((1-mean[i])/12)
                forecast.append(np.mean((law.V @ v)*mean))
                if abs(p@v) < .9:
                    early_score = 3*direction*np.cross(v, p) @ (law.V.T @ mean/12)/.8
                    assert abs(early_score-(0 if revised else sin(pi/5))) < 1e-12
                    # Late input r can be on either side of the stored axis.
                    for k, r in enumerate(law.V):
                        if abs(r@p) < .9:
                            last = weights @ service.odd(axis, k)
                            score = 3*direction*np.cross(r, p) @ (law.V.T @ last/12)/.8
                            assert abs(score-sin(pi/5)) < 1e-12
            assert abs(np.mean(flag)/4-1/48) < 1e-12
            assert abs(np.mean(forecast)-(1/3 if revised else (3+sqrt(5))/18)) < 1e-12


def test_gate_and_clock_alternatives():
    # Equal travel with no slack, then much faster travel with waiting.
    # Check every required delivery, through the final collection.
    for level in (0, 1):
        chart = network.levels()[level][0].across.tolist()
        for gated in (False, True):
            rates = [20+int(gated and i == 0) for i in range(len(chart))]
            delay = 6 if gated else 20
            waits = []
            for j, row in enumerate(chart):
                i = return_net.route(chart, j)
                if i is not None:
                    # First answer to second answer at the receiver.
                    assert rates[j] >= delay
                    waits.append(rates[j]-delay)
                for k, h in enumerate(row):
                    # Prefix of length k+1 reaches the neighbour's seal.
                    assert k*rates[j]+delay <= 3*rates[h]
                    for r in range((5, 11)[level]):
                        assert (3+r)*rates[j]+delay <= (4+r)*rates[h]
            assert min(waits) > 0 if gated else max(waits) == 0


def test_nonuniform_rate_bound():
    row = arrival.records()[-1]["panels"][-1]
    _, _, upper = loops.estimate(row["early"])
    _, lower, _ = loops.estimate(row["late"])
    assert 5*upper/(3*lower) < .094
    assert arrival.lower(row)[1] > .72
    assert arrival.lower(row)[0] > .944


def test_all_volume_bins():
    a, b = [sqrt(.4*(1+t/sqrt(5))) for t in (-1, 1)]
    for v, p, r in product(range(12), repeat=3):
        value = np.linalg.det(law.V[[v, p, r]])
        assert abs(value-(-b, -a, 0, a, b)[2+loops.bin_number(v, p, r)]) < 1e-8


def test_loop_records():
    original = loops.records()
    control = [row for item in arrival.records() for row in item["panels"]]
    for revised, records in enumerate((original, control)):
        for row, panel in zip(records, loops.panels(), strict=True):
            level, rings, first, count, conditioned = panel
            assert row["level"] == level and row["count"] == count
            assert row["first"] == first+400000*revised
            assert row["controlled"] == conditioned
            assert len(bytes.fromhex(row["digest"])) == 32
            if conditioned:
                assert row["circuits"][0] == 0
            else:
                data = (arrival if revised else early).records()[level]
                assert data["held_out"] == row["digest"]
            assert sum(row["circuits"]) == count*len(rings)
            assert 0 < sum(row["late"]) <= sum(row["early"]) == 5*row["circuits"][2]
            if revised:
                eligible, repeats, bad = row["repeat"]
                assert eligible >= repeats > 0 and bad == 0
            for key in ("early", "late"):
                pred = 0 if revised and key == "early" else sin(pi/5)
                _, low, high = loops.estimate(row[key])
                assert low <= pred <= high
    original_low = loops.estimate(original[-1]["early"])[1]
    late_high = loops.estimate(original[-1]["late"])[2]
    assert original_low > 4*late_high/5
    assert loops.bounds(original[-1])[1] < .66
    assert arrival.lower(control[-1])[1] > 0
    assert arrival.lower(control[-1])[0] > .85
    assert loops.estimate(control[-1]["early"])[2] < original_low


@pytest.mark.skipif(not os.environ.get("OPH_REPLAY_KERNEL"), reason="Pinned Collider required")
def test_independent_smoke():
    root = os.environ["OPH_REPLAY_KERNEL"]
    with Pool(2) as pool:
        for index in (0, 1):
            for controlled in (False, True):
                for runner in (positive, arrival):
                    first = 51200000 + 100000*index + 200000*controlled + 400000*(runner is arrival)
                    lines = list(runner.launch(root, pool, index, first, 3, controlled))
                    assert len(lines) == 3
                    for _, book in lines:
                        assert len(book) == 20*4**index
                        if controlled:
                            assert all(home[0][3] == 1 for home in book)
