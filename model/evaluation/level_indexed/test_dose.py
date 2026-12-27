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


@pytest.mark.skipif(not os.environ.get("OPH_LEVEL_REPLAY"), reason="Pinned level-indexed files required")
def test_full_replay():
    output = subprocess.check_output(["node", str(HERE/"read.mjs"), os.environ["OPH_LEVEL_REPLAY"]])
    assert output.decode().splitlines() == (HERE/"counts.jsonl").read_text().splitlines()
