"""Check record insertion, all detector routings and the fresh banks."""

import json
from itertools import permutations
from math import comb, log

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyflight import (
    flight as f,
)


def test_blind_clock():
    counts = [1]
    for n in range(1, 8):
        expected = np.convolve(counts, [n - 1, 1])
        observed = np.zeros(n + 1, int)
        for labels in permutations(range(1, n + 1)):
            high = ticks = 0
            for u in labels:
                e, high = f.new_high(u, high)
                ticks += e
            observed[ticks] += 1
        assert np.array_equal(expected, observed)
        counts = observed
    assert comb(2000, 2) / 2**64 < 2e-13


def test_slots():
    for j in range(6):
        U = f.swap(0, j)
        expected = np.eye(6)
        expected[[0, j]] = expected[[j, 0]]
        assert abs(abs(U) - expected).max() < 1e-13
    for name, h in zip(f.balls.WORDS, (19 / 32, 3 / 4, 7 / 8), strict=True):
        plus, minus = f.aperture(name)
        assert abs(sum(plus) - sum(minus) - h) < 1e-13
        assert min(sum(plus), sum(minus)) > 0.06
    assert abs(sum(f.aperture("01", True)[0]) - 0.625) < 1e-13


def test_replay():
    bins = f.run()
    assert json.loads(json.dumps(bins)) == json.loads(
        (f.HERE / "results.json").read_text()
    )
    for t in bins["cases"]:
        for arm in t["reports"]:
            assert sum(arm["ticks"]) == sum(arm["deliveries"]) == f.N
            assert arm["first_attempt"] > 0
            assert abs(arm["mean"] + log(sum(arm["hit_per_slot"]))) < 0.02
        assert abs(t["echo"] - t["predicted_echo"]) < 0.004
    assert bins["marked"]["half_difference"] < 0.3
