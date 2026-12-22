"""Algebraic checks for both reach algorithms, followed by the archived decisions."""

from hashlib import sha256
from itertools import product
import json
from math import exp, log
from types import SimpleNamespace

import numpy as np
import pytest

from . import audit_missed, missed, surveys


def cube():
    # Tiny 3-regular test graph only. No artificial data enter the evidence.
    pairs = [(i, i ^ bit) for i in range(8) for bit in (1, 2, 4) if i < (i ^ bit)]
    peers = [[] for _ in range(8)]
    slots = []
    for i, j in pairs:
        slots.append((len(peers[i]), len(peers[j])))
        peers[i].append(j)
        peers[j].append(i)
    return (
        pairs,
        np.array(peers),
        SimpleNamespace(pair=np.array(pairs), slot=np.array(slots)),
    )


def appointments(pairs, order):
    rows = [[] for _ in range(8)]
    for k in order:
        i, j = pairs[k]
        rows[i].append(j)
        rows[j].append(i)
    return np.array(rows)


def test_reach_before_after_and_schedule():
    pairs, _, _ = cube()
    rng = np.random.default_rng(433)
    counts = set()
    for _ in range(40):
        order = rng.permutation(len(pairs))
        visits = appointments(pairs, order)
        first = np.array([1, 1, 0, 0, 2, 0, 4, 0], dtype=np.uint8)
        bits = audit_missed.forward(first, order, pairs)
        for bit in (1, 2, 4):
            exposed = np.flatnonzero(first & bit)
            result = missed.reached(visits, exposed)
            np.testing.assert_array_equal(result, (bits & bit) != 0)
            if bit == 1:
                counts.add(result.sum())
    assert min(counts) < max(counts) == 8
    assert not missed.reached(visits, np.array([], int)).any()


def test_alternative_involution():
    pairs, peers, mesh = cube()
    loads = np.array([2, 1, 1, 1, 1, 1, 0, 1])
    choices = np.zeros(len(pairs), int)
    choices[pairs.index((0, 1))] = 1
    choices[pairs.index((6, 7))] = -1
    close = np.arange(len(pairs)) % 4 / 2
    source, alt = missed.alternative(mesh, peers, loads, close, choices)
    assert sorted(source) == [0, 1, 6, 7]
    swapped = loads[[1, 0, 2, 3, 4, 5, 7, 6]]
    first, original = missed.alternative(
        mesh, peers, swapped, close - choices, -choices
    )

    def schedule(x, y):
        a, b = mesh.pair.T
        delta = x[a] - x[b]
        cost = abs(delta) / 2 - delta * y
        return appointments(pairs, np.argsort(cost, kind="stable"))

    np.testing.assert_array_equal(original, schedule(loads, close))
    np.testing.assert_array_equal(alt, schedule(swapped, close - choices))
    np.testing.assert_array_equal(source, first)
    assert not np.array_equal(original, alt)
    changed = np.flatnonzero((alt != original).any(axis=1))
    assert set(changed) <= set(source) | set(peers[source].ravel())


def test_ring_neighbours():
    # Even the least favourable order reaches the whole ring from both
    # endpoints and their immediate neighbours on a 5- or 6-cycle.
    for m in (5, 6, 7):
        pairs = [(i, (i + 1) % m) for i in range(m)]
        first = np.zeros(m, np.uint8)
        first[[m - 1, 0, 1, 2]] = 1
        covered = audit_missed.forward(first, np.arange(m), pairs)
        assert covered.all()
        # Attend the middle contacts first so uninformed reporters cannot
        # relay the signal back along those contacts later in this write.
        order = np.array(sorted(range(m), key=lambda i: first[i] + first[(i + 1) % m]))
        covered = audit_missed.forward(first, order, pairs)
        assert covered.all() == (m < 7)


def test_fair_mixture_and_detectability():
    values = []
    for flip in product((-1, 1), repeat=5):
        scores = np.array(flip) * [0, 1, 2, 0.75, 4]
        values.append(exp(missed.log_bet(scores)))
    assert np.mean(values) == pytest.approx(1.0)
    assert missed.log_bet(np.zeros(100)) == pytest.approx(0.0, abs=1e-14)
    assert missed.log_bet(np.full(150, 3.0)) > log(800)


def test_calibrated_and_raw_comparisons_separate():
    u = np.tile([1, -1, 0], (150, 1))
    mask = u != 0
    raw = np.zeros((len(u) + 2, 3, 4))
    raw[..., 0] = 3
    raw[..., 2] = 2
    # Real traces alone imply a difference under the phase rule but
    # cannot distinguish the common sign with the raw imaginary test.
    baseline = missed.score(raw, u, mask)
    assert baseline["next"] == pytest.approx(0, abs=1e-13)
    assert baseline["response"] == pytest.approx(1.2 * (np.sin(1 / 9) + np.sin(1 / 6)))
    raw[2:, :, 1] = 3 * u
    output = missed.score(raw, u, mask)
    assert output["next"] > log(800)
    independent = audit_missed.measure(u, mask, raw)
    assert output["mask"] == independent["mask"]
    for key in ("same", "next", "se", "response", "norm", "count"):
        assert output[key] == pytest.approx(independent[key])
    with pytest.raises(ValueError):
        missed.score(raw, u, ~np.ones_like(mask))


def test_on_record():
    saved = json.loads((missed.HERE / "missed.json").read_bytes())
    assert (
        saved["plan"]
        == sha256((missed.HERE / "MISSED_PLAN.md").read_bytes()).hexdigest()
    )
    assert saved["threshold"] == 800 and saved["cutoff"] == missed.CUTOFF
    counts = (10208, 2180, 4905, 8276)
    for (name, row), (key, pin), count in zip(
        saved["histories"].items(), surveys.ARCHIVES, counts, strict=True
    ):
        assert name in key
        assert (
            sha256((pin / "manifest.json").read_bytes()).hexdigest() == row["manifest"]
        )
        assert row["count"] == row["norm"] == count < row["exposed"]
        assert max(row["same"], row["next"]) < log(saved["threshold"])
        assert row["response"] - saved["cutoff"] * row["se"] > 0
        variance = (3 / count) * (
            0.4**2 * (2 - 2 * np.cos(1 / 9)) + 0.6**2 * (2 - 2 * np.cos(1 / 6))
        )
        assert row["se"] ** 2 == pytest.approx(variance, rel=1e-10)
