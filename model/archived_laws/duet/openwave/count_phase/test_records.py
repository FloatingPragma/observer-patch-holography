"""Frozen data, label separation, continuous frequency checks and later readers."""

from collections import Counter
from itertools import combinations_with_replacement
from math import comb, exp, lgamma, log, log1p

import numpy as np
import pytest

from ... import candidate as law
from ..free_age import carrier
from . import follow, infer, records, report, stationary


@pytest.fixture(scope="module")
def result():
    return report.collect()


def test_mask_and_delivery():
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    assert follow.neighbors() == tuple(
        {j: list(v).index(1) for j, v in enumerate(items) if 1 in v}
        for items in (sim.mesh.pair, sim.face_homes)
    )
    trials = records.archived(records.GUIDED)
    for i in (0, 1, 39, 512, 1333, 2047):
        trial = trials[i]
        sign, n, k, tag = records.count(trial)
        tape, axis, q, moves = carrier.track(trial, Counter(), Counter(), Counter())
        assert (q, moves, axis == 0) == (sign, 6, tag)
        indices = [j for j, row in enumerate(trial[1]) if row[0] == 1]
        assert len(indices) == n
        assert sum(tape[j][1] for j in indices) == k
        assert all(tape[j][0] == 4 for j in indices)
    # No movement prices, work values or terminal answers from 0 are needed.
    first = trials[0]
    expected = records.count(first)
    for row in first[1]:
        row[5:7] = [None, None]
    first[1][-1][7:10] = [None] * 3
    assert records.count(first) == expected
    first[1][-1][4] = 0
    with pytest.raises(ValueError):
        records.count(first)


def test_prices_and_labels_are_hidden(result):
    assert np.sum(result["reference"]["counts"], axis=0).tolist() == [
        [270927, 277591],
        [263241, 278209],
    ]
    assert np.sum(result["free"]["counts"], axis=0).tolist() == [
        [612358, 627265],
        [31572, 33377],
    ]
    for source in ("reference", "free"):
        lo, hi = result[source]["interval"]
        assert 0.05 < lo < 1 / 16 < hi < 0.08
    assert result["phase_per_price"] == pytest.approx(0.99203, abs=0.001)
    assert result["split_per_price"] == pytest.approx(1.01515, abs=0.001)
    data = records.panel()
    before = infer.estimate(data)
    data[:, 3] = 1 - data[:, 3]
    np.testing.assert_array_equal(infer.estimate(data), before)
    assert np.allclose(before[:2], [0.823966, 0.877498], atol=2e-5)


def test_full_branch_and_held_output(result):
    raw = result["primary"]
    for panel in ("train", "full"):
        for clock in ("question", "ready"):
            fit = raw[panel]["fits"][clock]
            check = result["checks"][panel][clock]
            assert (
                check["residual"] < 2e-6 and check["span"][1] - check["span"][0] < 0.001
            )
            assert fit["error"] - check["loss"] < 1e-6
            assert fit["gap"] < 1e-6 and fit["zero"]["gap"] < 1e-6
            for row in fit["coefficients"]:
                assert np.linalg.norm(row[1:]) <= min(row[0], 1 - row[0]) + 1e-12
    assert raw["full"]["fits"]["ready"]["angle"] == pytest.approx(0.06151, abs=0.0001)
    held = raw["held"]
    gain = np.subtract(held["ready"], held["question"])
    np.testing.assert_allclose(gain, [0.75279, 4.69432], atol=0.02)
    assert sum(held["ready"]) - sum(held["zero"]) > 69
    assert all(sum(a["scores"]) - sum(held["question"]) > 5 for a in result["fixed"])
    assert result["recognition"]["ready"]["correct"] == [166, 156]
    assert sum(result["recognition"]["question"]["correct"]) == 326
    assert result["post"]["held"]["observed"] == 413
    assert result["post"]["all"]["lower_tail"] == pytest.approx(0.0163898, abs=1e-6)


def test_profile_quadratics_against_trial_scores():
    data = records.panel()
    rates = np.array([0.78, 0.9, 0.42, 0.53])
    angle = np.array([0.0, 0.751, 1.33, np.pi])
    for name in ("ready", "question"):
        table = infer.statistics(data, rates, name)
        loss, x, gap = infer.fit_grid(table, angle)
        for t, params, score in zip(angle, x, loss, strict=True):
            p = infer.probabilities(
                data, rates, name, dict(angle=t, coefficients=params)
            )
            assert abs(np.mean((data[:, 3] - p) ** 2) - score) < 1e-11


def test_transfer_update_and_local_order():
    # A direct two-home counter, with even the stored prices and clock
    # totals absent. Reversing the input file does not reverse local order.
    rows = [
        ["load", 1, 0, [0, 1], [1, 1], None, 3, None, "quiet"],
        ["reserve", 1, 0, [0, 1], [2, 2], None, 3, None, "transferred"],
        ["load", 1, 0, [0, 1], [3, 3], None, 2, None, "waiting"],
    ]
    np.testing.assert_array_equal(records.local(reversed(rows), 0), [[1, 2], [2, 2]])
    with pytest.raises(ValueError):
        records.local(rows[1:], 0)


def test_free_followup_from_endpoint_masks(result):
    seen = result["unguided"]
    assert seen["8"]["cells"] == [[467, 553], [3592, 4245]]
    assert seen["8"]["lower_tail"] == pytest.approx(0.516896, abs=1e-6)
    assert seen["all"]["observed"] == 5241
    assert seen["all"]["expected"] == pytest.approx(5209.13003)
    assert seen["all"]["lower_tail"] == pytest.approx(0.875342, abs=1e-6)
    # Match the independent count of tags 1 and 2 across all four prices.
    assert np.sum(
        [seen[str(q)]["cells"][0] for q in range(7, 11)], axis=0
    ).tolist() == [626, 739]


def test_shared_replies_against_recorded_prices(result):
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    edges = {frozenset(pair) for pair in sim.mesh.pair}
    checks = []
    for path in records.FREE:
        for rows in records.archived(path):
            counts = np.zeros((3, 2), dtype=int)
            for kind, i, _, homes, _, _, mask, prices, _ in rows:
                if kind != "face" or 7 not in prices:
                    continue
                assert tuple(homes) == sim.face_homes[i]
                donor = homes[prices.index(7)]
                for bit, h in enumerate(homes):
                    group = (
                        0 if h == donor else 1 if frozenset((h, donor)) in edges else 2
                    )
                    counts[group] += ((mask >> bit) & 1, 1)
            checks.append(counts)
    m = result["meetings"]
    np.testing.assert_array_equal(m["groups"], checks)
    np.testing.assert_array_equal(
        np.sum(checks, axis=0), [[15505, 16385], [31993, 32770], [32034, 32770]]
    )
    assert m["lower"][0] < 1 < m["upper"][0]
    assert m["lower"][1] < exp(-1 / 32) < m["upper"][1] < 1


def test_single_contact_support_and_thermal_rates():
    sim = law.ExponentialRepair(np.ones(20, int), *law.graph())
    for h in range(20):
        joint = set()
        weight = 0.0
        for kind, p in zip(("load", "face", "reserve"), law.OFFER_WEIGHTS, strict=True):
            size = len(sim.face_homes if kind == "face" else sim.mesh.pair)
            for index in range(size):
                group = sim.actors(law.Opportunity(kind, index, 0))
                if h in group:
                    joint.update(group)
                    weight += p / size
            assert len(joint - {h}) == (3 if kind == "load" else 9)
        assert weight == pytest.approx(11 / 80)
    for spares in (0, 1, 5, 18):
        values = np.zeros(2)
        for r in range(spares + 1):
            sim.reserve2[0] = law.MINIMUM2 + r
            ready, _ = sim.readiness_amplitudes(sim.store_levels(0))
            for i, block in enumerate((slice(None, 3), slice(3, None))):
                mass = np.exp(-law.BETA * law.SCORES[block])
                values[i] += (
                    comb(spares - r + 18, 18)
                    / comb(spares + 19, 19)
                    * (mass @ ready[block])
                    / mass.sum()
                )
        np.testing.assert_allclose(
            values, stationary.rates(spares)["ticks"], atol=1e-14, rtol=0
        )


def test_stationary_weights_independently():
    z = exp(-1 / 32)
    for h in range(5):
        placements = list(combinations_with_replacement(range(20), h))
        a = np.array([v.count(0) for v in placements])
        b = np.array([v.count(1) for v in placements])
        actual = [(z**a).mean(), ((a > 0) * z ** (a + b)).mean()]
        np.testing.assert_allclose(stationary.factors(h, z), actual, atol=1e-13)
    lo, hi = stationary.rates(5)["incoming"]
    assert 0.00210 < lo < 0.00211 < 0.00237 < hi < 0.00238
    assert stationary.rates(0)["incoming"] == [0.0, 0.0]


@pytest.mark.parametrize("h", (2, 5))
def test_late_listeners(h):
    thresholds = follow.limits()
    assert thresholds["paid"]["error"] < 3e-7
    assert thresholds["local"]["error"] < 8e-8
    for priced in (True, False):
        target = thresholds["paid" if priced else "local"]
        assert target["k"] == (930 if priced else 7380)
        # Bound each tail separately by the first term times a geometric
        # series, reflecting failures into successes on the upper block.
        n, k = target["n"], target["k"]
        for r, p in ((k, target["low"]), (n - k + 1, 1 - target["high"])):
            ratio = (n - r) * p / ((r + 1) * (1 - p))
            log_term = (
                lgamma(n + 1)
                - lgamma(r + 1)
                - lgamma(n - r + 1)
                + r * log(p)
                + (n - r) * log1p(-p)
            )
            assert ratio < 1
            assert exp(log_term) / (1 - ratio) < (3e-7 if priced else 8e-8)
        # Exercise the decision boundary on local messages. A payment back
        # replenishes the donor without qualifying as another test.
        incoming = ("reserve", (1, h), 0, 1, "transferred", 7 if priced else None)
        back = ("reserve", (1, h), 1, 1, "transferred", None)
        failed = ("reserve", (1, h), 0, 1, "waiting", 7 if priced else None)
        ignored = ("reserve", (1, h), 0, 0, "waiting", 7 if priced else None)
        for hits in (target["k"] - 1, target["k"]):
            tape = [] if priced else [incoming] * 3
            tape += [ignored, incoming, back] * hits + [failed] * (target["n"] - hits)
            assert follow.receiver(tape[:-1], h, priced) is None
            assert follow.receiver(tape, h, priced) == int(hits >= target["k"])
