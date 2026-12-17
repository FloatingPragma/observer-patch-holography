"""The two private fork readings, their one shared bit and C's independent check."""

from math import log

import numpy as np
import pytest
from flint import arb, ctx

from . import fork as f
from . import fork_bounds as fb


def entropy(*weights):
    return -sum(p * log(p) for p in weights if p)


def test_local_partitions_and_joint_entropy():
    f.registration()
    tables = {}
    for (w, e, tape), z in f.law.primary((0, 0, 0, 0, 6), f.EDGES, (0,) * 4).items():
        if e[0]:
            continue
        c = (tape[3][2], f.law.LOADS[w[f.C]])
        d = (tape[2][2], f.law.LOADS[w[f.D]])
        place = w.index(4)
        assert c == (int(place in (f.A, f.C)), int(place == f.C))
        assert d == (int(place in (f.B, f.D)), int(place == f.D))
        tables[c, d] = tables.get((c, d), 0) + abs(z) ** 2
    assert len(tables) == 4 and all(abs(p - 1 / 8) < 1e-14 for p in tables.values())
    for a, b, c, d in ((0.25,) * 4, (0.25, 0.375, 0.25, 0.125), (0.4, 0.3, 0.2, 0.1)):
        x = b + d
        hc, hd = entropy(x, a, c), entropy(1 - x, b, d)
        assert hc + hd - entropy(x, 1 - x) == pytest.approx(
            entropy(a, b, c, d), abs=1e-14, rel=0
        )
    assert entropy(0.5, 0.25, 0.25) - entropy(0.5, 0.375, 0.125) > 0.0654


@pytest.mark.parametrize("label", [5, 1])
def test_first_neutral_and_second_charge(label):
    pos, start, period = f.release(label)
    sec = f.law.Sector(f.EDGES, dict(enumerate([4, 0, 0, 0, label])), [0] * 4)
    p = sum(
        abs(z) ** 2
        for w, z in zip(sec.words, sec.evolve(1), strict=True)
        if w[f.E] != label
    )
    gamma = (1 - p + 2 * p * p) / 4
    assert 0.49 < p < 0.50 and gamma > 0.2475
    first = period @ start
    charged = (abs(first[pos == f.C]) ** 2).sum(axis=0)
    np.testing.assert_allclose(charged, p * p * (1 - p), rtol=0, atol=1e-13)
    lower, upper = 0.49, 0.50
    for _ in range(50):
        mid = (lower + upper) / 2
        if mid**2 * (1 - mid) < charged.mean():
            lower = mid
        else:
            upper = mid
    assert abs(lower - p) < 1e-13
    neutral = (abs(first[[w[f.C] == 4 for w in sec.words]]) ** 2).sum(axis=0)
    np.testing.assert_allclose(neutral[[f.B, f.D]], [gamma, 0], rtol=0, atol=1e-13)
    second = (abs((period @ first)[pos == f.C]) ** 2).sum(axis=0)
    with ctx.workprec(128):
        u, v = fb.inputs(f.law.Q[label])
        beta = fb.measure(fb.mask([f.C]) * u * u * v)
        assert all(
            abs(rate - float(check)) < 1e-13
            for rate, check in zip(second, beta, strict=True)
        )
        gap = beta[f.B] - beta[f.D]
        assert gap > arb(".038")
        if label == 5:
            assert abs(gap - arb(".092759969412")) < 1e-12
    for b, d in ((0.25, 0.25), (0.375, 0.125), (0.16, 0.19), (0, 0.9)):
        x = b + d
        m = b * neutral[f.B] + d * neutral[f.D]
        r = b * second[f.B] + d * second[f.D]
        assert abs(m / gamma - b) < 1e-13
        assert abs((r - x * second[f.D]) / float(gap) - b) < 1e-12
