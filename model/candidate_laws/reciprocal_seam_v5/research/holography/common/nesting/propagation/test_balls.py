"""Proof checks and spot replay independent of the recorded pass counts."""

import json
from fractions import Fraction as F
from math import log

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.nesting.propagation import (
    balls as b,
)


def records():
    return json.loads((b.HERE / "records.json").read_text())


def test_both_cones():
    with b.ctx.workprec(b.response.PREC):
        low, _, hi = b.support()
        knots = (low, b.X[0], b.X[1], hi)
        masses = list(map(b.arb, (3, 2, 5, 4)))
        s = b.reconstruct(masses, knots)
        assert b.assess(s, b.support())[0] == 15
        solved = b.measures(b.secants(s), low, hi)
        assert all((x - y).contains(0) for x, y in zip(masses, solved, strict=True))
        far = b.reconstruct([b.arb(1)] * 4, [F(0), b.X[0], b.X[1], b.X[2]])
        assert b.assess(far, b.support())[0] == 7
        # Increasing by more than each radius ratio can still violate convexity.
        bad = [b.ball(r) * q for r, q in zip(b.RADII, (1, 4, 5, 6), strict=True)]
        assert b.assess(bad, b.support())[0] == 3


def test_arm_derivative():
    left = list(map(b.ball, (F(1, 3), F(1, 2), F(1, 6), F(0))))
    right = list(map(b.ball, (F(1, 6), F(1, 6), F(1, 3), F(1, 3))))
    # Direct check with one pooled symbol, no arm labels.
    p = 0.4
    l = [float(x) for x in left]
    u = [float(x) for x in right]

    def h(t):
        a = [x + (y - x) * t for x, y in zip(l, u, strict=True)]
        return -sum(x * log(x) for x in (a[0], a[3], a[1] + a[2]))

    approx = (h(p + 1e-5) - h(p - 1e-5)) / (2e-5)
    # report uses the 15-site register
    zeros = [b.arb(0) for _ in range(11)]
    s = b.entropy(b.ball(F(2, 5)), left + zeros, right + zeros, {"probe": [[0, 3]]})
    assert abs(float(s["probe"][0]) - approx) < 1e-8


def test_native_and_sample():
    data = records()
    reg, words, rows, digests = b.compare.sharp.replay()
    assert digests == data["sha256"]
    pairs, _, _ = b.compare.sharp.holding(words, rows)
    assert [list(pair) for pair in pairs] == data["pairs"]
    reg = b.response.tree(reg)
    masks = b.selectors(reg["sites"])
    replay = {}
    with b.ctx.workprec(b.response.PREC):
        for trial in b.SAMPLES:
            h, j, t, pair = trial
            x, y, d = pair
            plan = b.response.topology(reg, h)
            field = [list(b.positions(plan, j, words[k])) for k in (x, y)]
            observed = [b.registered(reg, h, j, words[k]) for k in (x, y)]
            assert np.max(abs(np.array(field, float) - observed)) < 1e-12
            p = b.arb(d - 1) / (2 * d - 1)
            s = b.entropy(p, field[0][t - 1], field[1][t - 1], masks)
            replay[trial] = (observed[0][t - 1], observed[1][t - 1], s)
            if j:
                for side, slopes in s.items():
                    grid = next(q for q in data["grid"] if q["trial"] == [h, j, side])
                    symbol = grid["by_pair"][pairs.index(pair)][t - 1]
                    assert int(symbol, 16) == b.assess(slopes, b.support())[0]
        samples = b.sample(replay, reg["sites"])
    assert data["samples"] == samples
    cases = samples["cases"]
    assert [r["out"]["four"] for r in cases[:4]] == [
        "positive",
        "excluded",
        "unresolved",
        "excluded",
    ]
    assert cases[0]["out"]["segment"] == "excluded"
    assert cases[4]["in"]["segment"] == "positive"
    assert cases[5]["in"]["four"] == "excluded"


def test_grid():
    data = records()
    flags = {
        tuple(r["trial"]): np.array([[int(c, 16) for c in row] for row in r["by_pair"]])
        for r in data["grid"]
    }
    assert all(v.shape == (98, 32) for v in flags.values())
    assert all(not v.any() for (_, j, _), v in flags.items() if j == 0)
    assert all(np.isin(v, [0, 1, 2, 3, 7, 15]).all() for v in flags.values())
    assert sum((v >= 7).sum() for v in flags.values()) == len(data["passing"]) == 113
    assert sum((v == 15).sum() for v in flags.values()) == 22
    assert all((not any(d.values())) for d in data["both_pass"].values())
    assert b.audit(flags).items() <= data.items()
