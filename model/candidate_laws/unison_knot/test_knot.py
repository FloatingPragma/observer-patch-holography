"""Use sealed deliveries. Independent sampler checks are diagnostics only."""

from itertools import product
import json
from math import sqrt

import numpy as np
import pytest

from . import cross, cross_read, law, memory, payment, read, runs


def saved(module):
    actual = json.loads(json.dumps(module.report(), allow_nan=False))
    expected = json.loads(
        (runs.HERE / (module.__name__.split(".")[-1] + ".json")).read_text()
    )

    def check(a, b):
        if isinstance(b, dict):
            assert a.keys() == b.keys()
            for k in b:
                check(a[k], b[k])
        elif isinstance(b, list):
            for x, y in zip(a, b, strict=True):
                check(x, y)
        elif isinstance(b, float):
            assert a == pytest.approx(b, abs=1e-9, rel=1e-9)
        else:
            assert a == b

    check(actual, expected)
    return actual


def test_all_axes():
    result = saved(read)
    assert sum(v["writes"] for v in result["openings"].values()) == 115
    assert result["native"]["counts"] == [[[[10, 21], [16, 81]]]]
    assert result["native"]["log_advantage"]["dephased"] < 2
    axes = result["axes"]
    assert axes["n"] == 2048 and axes["upper_tail"] < 0.01
    assert axes["equal_settings"] == [[182, 0], [0, 164]]
    assert axes["log_advantage"]["gain"] == 0
    for rival in ("6", "15", "force"):
        assert axes["log_advantage"][rival] > result["clock_threshold"]
    control = result["control"]
    assert control["n"] == 256 and control["score"] < 1
    for model in ("joint", "gain"):
        assert control["forbidden"][model] == 24
        assert control["log_advantage"][model] is None


def test_sampler_order():
    # Settings and draws are inspected only here, after receipt scoring.
    changes = 0
    for name, g, k, arm in runs.load():
        if name == f"open-{runs.SEED}":
            ref = arm
            models = read.tables(ref, False)
        if g not in (1, 2):
            continue
        i, j, a, b = read.identify(arm, ref, g)
        assert (i, j) == tuple(runs.rng(g, k, site).integers(6) for site in (12, 3))
        p = models["joint" if g == 1 else "product"][i, j]
        ask = np.flatnonzero(arm[2][1])
        draws = dict(zip(ask, runs.rng(g, k, 0).random(len(ask)), strict=True))
        assert b == int(draws[3] >= p[:, 0].sum())
        assert a == int(draws[12] >= p[0, b] / p[:, b].sum())
        aa = int(draws[12] >= p[0].sum())
        bb = int(draws[3] >= p[aa, 0] / p[aa].sum())
        changes += int((aa, bb) != (a, b))
        if g == 2:
            assert (aa, bb) == (a, b)
    assert changes == 752


def test_work_clock():
    report = saved(cross_read)
    work = report["work"]
    assert 0 < work["three_se"][0] < 1 / 6 < work["three_se"][1]
    phase = report["phase"]
    assert phase["upper_tail"] < 0.01
    assert abs(phase["odd"] - phase["from_work"]) < phase["se"]
    clock = report["clock"]
    for r in report["groups"].values():
        lo, hi = r["clock_bracket"]
        assert lo <= clock["nominal"] <= hi < clock["no_second_turn"] - 0.05
        assert abs(r["work_mean"] - r["work_target"]) < 3 * r["work_se"]
        assert abs(r["ab"] - r["ab_target"]) < 3 * r["ab_se"]
    for bound in clock["limits"]:
        assert bound["even"][0] < 0 < bound["even"][1]


def test_payment():
    report = saved(payment)
    assert report["paired"] == 768
    assert report["flip"]["upper_tail"] < 0.01
    assert abs(report["averaged"]["mean"]) < 3 * report["averaged"]["se"]
    assert report["work"]["mean"] > 10 * report["work"]["se"]


def test_pair_marginals():
    points = {}
    for q, k, u, arm in cross.load():
        if k or not q:
            continue
        # Trace the orthogonal branches of the remote hand. Retain
        # all 25 directions at the crossing, including both coherences.
        for stage, v in enumerate(payment.passage(arm)[:2]):
            rows = []
            for sign in (1, -1):
                b = v[8] @ np.array([1, sign]) / sqrt(2)
                frame = np.column_stack([np.kron(a, b) for a in v[15].T])
                rows.append(frame @ frame.conj().T / 2)
            points[q, stage] = np.stack(rows)
        if q == 1:
            break
    for stage in (0, 1):
        a, b = points[-1, stage], points[1, stage]
        np.testing.assert_allclose(a.mean(0), b.mean(0), atol=2e-12, rtol=0)
        if stage == 1:
            assert np.linalg.norm(a[0] - b[0]) > 0.2


def test_instrument_commitment():
    args = law.simulate(0, runs.SEED, **runs.settings(1, 1))
    law.audit(*args)
    args[1]["view"][1, 3] = runs.banks()[3][(runs.rng(1, 1, 3).integers(6) + 1) % 6]
    with pytest.raises(ValueError, match="bad commit"):
        law.audit(*args)


def test_joint_memory_against_direct_four_hand_effects():
    rng = np.random.default_rng(202612613)
    labels = np.array(list(product((0, 1), repeat=4)))
    for _ in range(50):
        signs = memory.Signs(4)
        v = np.ones(16, complex) / 4
        for a, b in ((0, 1), (1, 2), (2, 3), (0, 3), (0, 2), (0, 2)):
            signs.touch(a, b)
            v *= 1 - 2 * labels[:, a] * labels[:, b]
        effects = [np.eye(2)] * 4

        def weight():
            return np.vdot(
                v, np.kron(np.kron(*effects[:2]), np.kron(*effects[2:])) @ v
            ).real

        for a in rng.permutation(4):
            ray = rng.normal(size=5) + 1j * rng.normal(size=5)
            ray /= np.linalg.norm(ray)
            word = np.array([1, 0, 0, 1, 0]) / sqrt(2)
            u = rng.random()
            prior = weight()
            z = ray[[0, 3]]
            effects[a] = np.outer(z, z.conj())
            expected = 1 if u < weight() / prior else -1
            assert signs.project(a, word, ray, u) == expected
            if expected == -1:
                effects[a] = np.eye(2) - effects[a]


def test_same_span_limit():
    """Instrument sensitivity on a measured path. No simulated replacement data."""
    arm = next(a for q, k, u, a in cross.load() if q == -1 and k == 0)
    before, after, _ = payment.passage(arm)

    def space(columns):
        return np.kron(columns[15], columns[8])

    start, end = space(before), space(after)
    source = start @ start.conj().T / 4
    projector = end @ end.conj().T
    rng = np.random.default_rng(202612614)
    for _ in range(16):
        # Even a gate mixing all four modes cannot change the mean of any effect.
        u, _ = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))
        transfer = end @ u @ start.conj().T
        out = transfer @ source @ transfer.conj().T
        np.testing.assert_allclose(out, projector / 4, atol=2e-12, rtol=0)
    # Move one column out of the span. The original span test must then fail.
    x = np.linalg.svd(end, full_matrices=True)[0][:, 4]
    alternate = end.copy()
    alternate[:, 0] = x
    effect = np.eye(25) - projector
    changed = alternate @ alternate.conj().T / 4
    assert abs(np.trace(effect @ projector) / 4) < 1e-12
    assert abs(np.trace(effect @ changed) - 0.25) < 1e-12
