"""Recompute the dose calibration and error certificates in exact arithmetic."""

from itertools import product
import json
import os
from pathlib import Path
import subprocess

import pytest
import sympy as sp

HERE = Path(__file__).parent
NEAR = json.loads((HERE/"contacts.json").read_text())
N = len(NEAR)
WEIGHTS = {
    28: {(28, 15): 75, (28, 35): 75, (15, 28): 138, (35, 28): 138},
    31: {(31, 18): 777, (31, 36): 777, (18, 31): -564, (36, 31): -564},
}


def green():
    matrix = 3*sp.eye(N)
    for i, row in enumerate(NEAR):
        assert len(row) == len(set(row)) == 3
        for j in row:
            if j != 40:
                matrix[i, j] -= 1
    assert matrix == matrix.T
    return matrix.inv()


def certificate(g, weights):
    f = sp.zeros(N, 1)
    for (i, j), value in weights.items():
        assert j in NEAR[i]
        f[i] += value
    h = dict(enumerate(g*f))
    h[40] = 0
    error = 0
    for i, row in enumerate(NEAR):
        residuals = [weights.get((i, j), 0)-h[i]+h[j] for j in row]
        assert sum(residuals) == 0
        error += max(map(abs, residuals))
    return h, error


def test_disjoint_calibration():
    assert N == 38 and NEAR[28] == [15, 35, 31] and NEAR[31] == [28, 36, 18]
    g = green()
    for h, other, bound in [(28, 31, 60083), (31, 28, 80519)]:
        peers = [j for j in NEAR[h] if j != other]
        # Steady external debits and credits per source unit, one row per source.
        instrument = sp.Matrix([[2*g[h, k], sum(g[j, k] for j in peers)] for k in (0, 2)])
        assert list(instrument.inv()*sp.ones(2, 1)*100) == [
            WEIGHTS[h][h, peers[0]], WEIGHTS[h][peers[0], h]]
        potential, error = certificate(g, WEIGHTS[h])
        assert potential[0] == potential[2] == 100
        assert potential[36] == 69 and error*40 == bound
        assert min(potential.values()) == 0
    assert all(g[j, 2] < g[j, 0] for j in (18, 28, 36))
    # A and B have no common payment. Their difference has only local support.
    diff = WEIGHTS[28] | {pair: -v for pair, v in WEIGHTS[31].items()}
    assert len(diff) == 8
    potential, error = certificate(g, diff)
    assert {i: x for i, x in potential.items() if x} == {28: -138, 31: -564}
    assert error == 852 and error+3*(138+564) == 2958


def test_receipts():
    cases = [json.loads(line) for line in (HERE/"counts.jsonl").read_text().splitlines()]
    grants = [(64800, 0, 0), (0, 64800, 0), (32400, 32400, 0),
              (12347, 54321, 0), (557, 19003, 0), (0, 0, 20000)]
    assert len(cases) == len(set(row["digest"] for row in cases)) == 12
    assert {(r["seed"], tuple(r["grants"])) for r in cases} == set(product([1541, 1542], grants))
    assert sum(r["forward"]+r["back"] for r in cases) == 283327
    for row in cases:
        a, b, c = row["grants"]
        m, n = row["forward"], row["back"]
        assert -852 <= row["gap"][0] <= 0 <= row["gap"][1] <= 2958
        target = 100*(a+b)+69*c
        for (d, receipts, raw, high), sent, got, x, y, bound in zip(
                row["ends"], (m, n), (n, m), (75, 777), (138, -564), (60083, 80519), strict=True):
            assert d+sent == receipts+got
            assert -2 <= d-2*sent <= 2
            assert raw == d*x+receipts*y <= high
            assert abs(raw-target)*40 <= bound
        if a+b == 64800:
            assert all(end[2] == target for end in row["ends"])
        if c:
            assert abs(row["ends"][0][2]-100*c) > 600000
        if b == 64800:
            assert row["error"]*54 > 16000*725


def estimate(values, h):
    d1, d2, lo, hi = values
    d = d1+d2
    if h == 28:
        source = sp.Rational(15, 2)*d-13*lo+2*hi
        total = 75*d+138*(lo+hi)
    else:
        source = -d+3*hi
        total = 777*d-564*(lo+hi)
    return source, (total+31*source)/sp.Integer(100)


def test_separate_payers():
    g = green()
    for h, peers, weights, residual, corrected in [
            (28, [15, 35], [750, -1300, 200], 4691, 417470),
            (31, [18, 36], [-100, 0, 300], sp.Rational(1391, 2), 480643)]:
        response = sp.Matrix([[2*g[h, k], g[peers[0], k], g[peers[1], k]] for k in (0, 2, 36)])
        assert list(100*response.inv()[:, 2]) == weights
        assert g[37, [h, *peers]]*40 == g[0, [h, *peers]]*19
        signal = {(h, i): weights[0] for i in peers}
        signal.update({(i, h): w for i, w in zip(peers, weights[1:], strict=True)})
        _, error = certificate(g, signal)
        assert error*120 == residual*100
        combined = {k: v+sp.Rational(31, 100)*signal[k] for k, v in WEIGHTS[h].items()}
        potential, error = certificate(g, combined)
        assert error*240 == corrected
        assert potential[0] == potential[2] == potential[36] == 100
        assert potential[37] == sp.Rational(95, 2)
        assert min(potential.values()) == 0

    trials = [json.loads(line) for line in (HERE/"mixtures.jsonl").read_text().splitlines()]
    assert len(trials) == 10
    for row in trials:
        left, right = [estimate(p["values"], h) for h, p in zip((28, 31), row["pair"], strict=True)]
        if row["site"] == 36:
            amount = row["count"]
            total = row["a"]+row["b"]+amount
            assert abs(left[0]-amount) < 40 and abs(right[0]-amount) < 6
            assert abs(left[1]-total) < 18 and abs(right[1]-total) < 21
        elif row["site"] == 15:
            assert abs(left[1]-right[1]) > 20000
    for seed in [1541, 1542]:
        baseline, blind = [r for r in trials if r["seed"] == seed and r["site"] == 37]
        assert baseline["a"] == 30780 and blind["count"] == 64800
        assert [baseline["witness"], blind["witness"]] == [22230, 63540]
        for x, y in zip(baseline["pair"], blind["pair"], strict=True):
            assert x["values"] == y["values"]
            assert x["digest"] != y["digest"]


def test_six_readers():
    triples = {b: {b, *row}-{40} for b, row in enumerate(NEAR) if 40 in row}
    assert sorted(triples) == list(range(32, 38))
    assert all(NEAR[b][1] == 40 for b in triples)
    assert len(set.union(*triples.values())) == 18
    cases = [json.loads(line) for line in (HERE/"panels.jsonl").read_text().splitlines()]
    assert len(cases) == 26
    for seed in [1541, 1542]:
        rows = [r for r in cases if r["seed"] == seed]
        assert [r["b"] for r in rows if "b" in r] == list(triples)
        assert [r["buffered"] for r in rows if "buffered" in r] == list(triples)
        for row in rows:
            if "all" in row:
                exact, low, high = row["all"]["totals"]
                assert exact == sum(i*i+7 for i in range(1, N+1))
                assert max(abs(low-exact), abs(high-exact)) <= 6
            elif "buffered" in row:
                assert not row["labels"] and row["books"][0] == row["books"][1]
            else:
                assert row["one"]["totals"] == [19440]*3
                assert row["two"]["totals"] == [12960]*3
                assert row["different"] == 35


def test_cover_and_lower_bound():
    # An upper and a lower certificate of the same size, with no search in this test.
    cases = [json.loads(line) for line in (HERE/"charts.jsonl").read_text().splitlines()]
    assert [(r["active"], r["boundary"], r["readers"]) for r in cases] == [
        (38, 6, 6), (10200, 120, 120), (6426, 326, 246)]
    for case in cases:
        rows = {b: peers for b, *peers in case["rows"]}
        assert len(rows) == case["boundary"]
        lower = case["lower"]
        packed = [h for b in lower for h in [b, *rows[b]]]
        assert len(set(packed)) == len(packed)
        panel = {i for i, *_ in case["receipts"]}
        assert len(lower) == len(panel) == case["readers"]
        assert all(panel.intersection([b, *others]) for b, others in rows.items())
        readings = iter(case["receipts"])
        bound = measured = 0
        for b, peers in rows.items():
            r = 3-len(peers)
            if b not in panel:
                bound += r
            for _ in range(r if b in panel else 1):
                i, op, rate, count = next(readings)
                assert count >= 0
                if b in panel:
                    assert i == b and 0 <= op < 3 and rate == 1
                else:
                    assert i in peers and 3 <= op < 6 and rate == r
                measured += rate*count
        assert next(readings, None) is None
        assert case["total"] == 3*case["active"]
        assert (bound, measured) == (case["bound"], case["measured"])
        assert abs(measured-case["total"]) <= bound


@pytest.mark.skipif(not os.environ.get("OPH_LEVEL_REPLAY"), reason="Pinned level-indexed files required")
@pytest.mark.parametrize("script,receipt", [
    ("read", "counts"), ("mixtures", "mixtures"), ("panels", "panels"), ("charts", "charts")])
def test_full_replay(script, receipt):
    output = subprocess.check_output(["node", str(HERE/f"{script}.mjs"), os.environ["OPH_LEVEL_REPLAY"]])
    assert output.decode().splitlines() == (HERE/f"{receipt}.jsonl").read_text().splitlines()
