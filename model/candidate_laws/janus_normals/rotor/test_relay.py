"""Audit hidden counts, whole contacts and the two independent detectors."""
from itertools import product
from math import pi, sin, sqrt
from multiprocessing import Pool
import os

import numpy as np
import pytest

from . import count, deadline, nearest, relay, relay_kernel, request
from .. import law
from ...janus import network


def test_sign_loop():
    # Keep every question line independent. No frame or order from the reader.
    for v in law.PORTS:
        errors = aligned = oblique = 0
        for a, b, q in product(law.AXES, repeat=3):
            links = (v, a, b, q, v)
            h = np.prod([np.sign(law.V[x]@law.V[y]) for x, y in zip(links, links[1:])])
            errors += int(h < 0)
            if a in (v, network.opp[v]):
                aligned += h
            else:
                oblique += h
            for sign in (-1, 1):
                u = relay_kernel.toward(a, v)
                t = network.pole(relay_kernel.toward(b, u), sign)
                last = relay_kernel.toward(q, t)
                assert network.side(last, v) == sign*h
        assert (aligned, oblique, errors) == (16, 40, 80)


def test_request_panels():
    rows = relay.records()
    assert len(rows) == 4
    for level in (0, 1):
        direct, switched = rows[2*level:2*level+2]
        assert direct["digest"] == request.records()[2+level]["digest"]
        assert direct["first"]+200000 == switched["first"] == 52400000+level*100000
        target = (2/27, 4/27, 10/27, 0, sin(pi/5))
        assert [x[:3] for x in direct["hits"]] == [x[:3] for x in switched["hits"]]
        for row in (direct, switched):
            assert row["count"] == (1024, 4096)[level]
            assert len(bytes.fromhex(row["digest"])) == 32
            assert len(row["hits"]) == (3, 20)[level]
            chosen = row["chosen"]
            assert len(chosen) == (1, 12)[level]
            assert len(set(sum(chosen, []))) == 3*len(chosen)
            assert sum(map(sum, row["scores"])) == len(chosen)*row["count"]
            assert sum(row["early"]) == 5*row["circuits"][2]
            assert sum(row["late"]) <= sum(row["early"])
        for *_, pos, err, neg, wrong in switched["hits"]:
            assert pos and neg and not err and not wrong
        assert all(err+wrong > 0 for *_, pos, err, neg, wrong in direct["hits"])
        off, on = switched["paired"]
        assert sum(on) == (44, 96)[level]
        assert sum(off)+sum(on) == (256, 512)[level]
        assert not any(on[:2])
        for (_, lo, hi), value in zip(relay.estimate(switched), target, strict=True):
            assert lo <= value <= hi
    oblique, aligned = relay.estimate(rows[3])[:2]
    assert 0 < oblique[1] < oblique[2] < 1/9
    assert 0 < aligned[1] < aligned[2] < 1/3


def test_count_alias():
    # T = M/6 on the actual 12 directions. Compare all 144 probabilities
    # at common denominator 12*6**4, including every orientation.
    m = (law.V@law.V.T > 0).astype(int)
    assert np.all(m.sum(axis=1) == 6)
    assert np.array_equal(72*m@m@m, 216*m+72*m@m+9*m@m@m@m)
    for i, row in enumerate(m@m):
        assert sorted(row) == [0]+[2]*5+[4]*5+[6]
        assert row[network.opp[i]] == 0
    assert (m@m@m).min() == 10
    assert np.all(np.diag(m@m@m) == 26)


def test_parity_and_memory():
    # Evaluate each witness on each input, with common denominator 6**n.
    m = (law.V@law.V.T > 0).astype(int)
    powers = [np.linalg.matrix_power(m, n) for n in range(10)]
    for n in range(3, 9):
        assert np.array_equal(72*powers[n],
                              216*powers[n-2]+72*powers[n-1]+9*powers[n+1])
    assert np.array_equal(42*36*powers[3], 4*6**4*m+11*6**3*powers[2]+27*powers[5])
    for i in law.PORTS:
        bins = [3-request.classify(i, j) for j in law.PORTS]
        scores = np.array([79, -5, 247, -1289])[bins]
        for n, value in enumerate((711, 81, 711, 246, 161, 81)):
            assert 9*(powers[n][i]@scores) == value*6**n
        for sign in (-1, 1):
            values = np.array([1, sign/sqrt(5), -sign/sqrt(5), -1])[bins]
            rate = (1+sign*sqrt(5))/6
            for n, power in enumerate(powers):
                assert abs(power[i]@values/6**n-rate**n) < 1e-13
    small, large = count.records()
    assert count.parity_bound(small["hist"][2]) == 0
    assert .414 < count.parity_bound(large["hist"][2]) < .415


def test_calibration_rejects_ties():
    page = ((0, 1, 1, 1),)*3
    with pytest.raises(ValueError, match="Ambiguous"):
        relay.chart([{0: (page, ()), 1: (page, ())}])


@pytest.mark.parametrize("level,home,via", [(0, 2, 8), (1, 8, 11)])
def test_forward_trace(monkeypatch, level, home, via):
    pulses = []
    transport = network.transmit

    def trace(*args):
        pulses.append(args[1:])
        return transport(*args)

    monkeypatch.setattr(network, "transmit", trace)
    for run in (relay_kernel.independent, nearest.independent):
        for seed in range(3):
            pulses.clear()
            _, _, book = run((level, seed))
            assert len(pulses) == 21*len(book)
            q, w, x, y = book[home][0]
            a, b, last = book[via][2][0], book[home][1][0], book[0][2][0]
            start = next(i for i, (h, j, _) in enumerate(pulses) if h == home and j == 0)
            assert pulses[start:start+6] == [
                (home, 0, (q, x)), (home, 0, (q, y)), (0, home, (q, w)),
                (home, via, (a, 1)), (via, home, (b, 1)), (home, 0, (last, 1))]
            assert network.side(b, last) > 0
            if run is nearest.independent:
                assert network.side(a, b) > 0


@pytest.mark.skipif(not os.environ.get("OPH_REPLAY_KERNEL"), reason="Pinned Collider required")
def test_full_variants():
    root = os.environ["OPH_REPLAY_KERNEL"]
    with Pool(2) as pool:
        for level in (0, 1):
            near, hashes = relay.calibration(level, 52200000+level*100000)
            links = relay.early.links(relay.arrival.records()[level]["flags"])
            paths, chosen = relay.contacts(near, links)
            for direct in (True, False):
                row = relay.panel(root, pool, level, direct, paths, chosen, hashes, count=12, pairs=4)
                assert row["chosen"] == chosen
            assert count.trial(root, pool, level, count=4)["last_bad"] == 0


def test_count_records():
    rows = count.records()
    assert len(rows) == 2
    for level, row in enumerate(rows):
        assert row["first"] == 52600000+level*100000
        assert row["count"] == (1024, 4096)[level]
        assert len(bytes.fromhex(row["digest"])) == 32
        assert 0 < row["positive"] < row["count"]*(20*4**level)
        assert [x[:3] for x in row["hits"]] == [x[:3] for x in relay.records()[2*level]["hits"]]
        assert all(m and not e for *_, m, e in row["hits"])
        # Each author contributes at most one first input and each
        # (home, question slot) supplies at most one of the three lines.
        slots = [(h, s) for i, k, j, _, _ in row["hits"] for h, s in
                 ((i, 0), (k, 2), (i, 1), (j, 2))]
        assert len(set(slots)) == len(slots)
        limits = count.bounds(row)
        n = limits["n"]
        assert n == (3072, 81920)[level]
        expected = ((1, 5, 0, 0), (3, 10, 5, 0), (13, 55, 35, 5))
        for target, hist in zip(expected, row["hist"], strict=True):
            assert sum(hist) == n
            for x, y in zip(target, hist, strict=True):
                assert abs(x/sum(target)-y/n) <= limits["delta"]
        assert not row["last_bad"]
        assert limits["joint"] > (.724, .967)[level]
        for stage, slot in ((0, 2), (1, 3)):
            # One unexpected result disables the bound for this branch.
            mutated = [h.copy() for h in row["hist"]]
            mutated[stage][0] -= 1
            mutated[stage][slot] += 1
            assert not count.bounds(dict(row, hist=mutated))["joint"]


def test_antipode_bounds():
    # Independently check the table, the exact matrix recurrence at n=1
    # (higher n follow by multiplication) and both one-sided tests.
    m = (law.V@law.V.T > 0).astype(int)
    s = 2*m-1
    assert np.array_equal(s@s, 4*s+8*(np.eye(12, dtype=int)-np.eye(12, dtype=int)[network.opp, :]))
    assert np.array_equal(m@m@m, 2*(m@m)+4*m+10)
    rows = ((1, 0, 0, 0), (1, 5, 0, 0), (6, 20, 10, 0), (26, 110, 70, 10))
    for n, bins in enumerate(rows):
        for i, row in enumerate(np.linalg.matrix_power(m, n)):
            actual = [0]*4
            for j, entry in enumerate(row):
                actual[3-request.classify(i, j)] += int(entry)
            assert tuple(actual) == bins
            # The unnormalized one-step score also covers zero and three steps.
            score = sum(actual)-actual[0]-3*sum(actual[2:])
            assert score == (0, 5, 0, -50)[n]


def test_direct_clock_bound():
    costs = deadline.records()
    assert len(costs) == 2
    for level, row in enumerate(costs):
        direct = request.records()[level+2]
        assert row["digest"] == direct["digest"]
        assert sum(n for _, _, n in row["circuits"]) == direct["circuits"][2]
        senders = {i for i, *_ in relay.records()[2*level]["hits"]}
        assert all(m == len(set(ring) & senders) for ring, m, _ in row["circuits"])
        assert all(n > 0 for _, _, n in row["circuits"])
    large = costs[1]
    early, late = request.estimate(request.records()[3])[-2:]
    assert early[2]/late[1] < .05713
    assert deadline.required(large, 1, 4) > .09682
    assert deadline.required(large, .36) > .0586
    # Independently weight bounds by the number of detours, grouping
    # equal cases and using exact fractions.
    from fractions import Fraction as F
    from collections import Counter

    populations = Counter()
    for _, m, n in large["circuits"]:
        populations[m] += n
    assert sum(populations.values()) == 19811
    for ratio, forward in ((F(1), 4), (F(9, 25), 3)):
        result = F(0)
        for m, n in populations.items():
            delay = 2*m*ratio
            result += n*delay/(forward+F(73, 121)*delay)
        assert abs(float(result/(5*19811))-deadline.required(large, float(ratio), forward)) < 1e-14
