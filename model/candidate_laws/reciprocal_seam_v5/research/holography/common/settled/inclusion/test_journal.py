"""Independent checks of the crossing, transcript and marginal obstructions."""

import json
from fractions import Fraction as F
from math import log, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.inclusion import (
    journal as j,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.journey.test_readings import (
    assert_same,
)


def data():
    return json.loads(j.Path(j.__file__).with_suffix(".json").read_text())


def test_same_offer_and_stop_path():
    d = data()
    assert_same(j.run(), d)
    samples = j.source()["held"]
    for sign in ("low", "high"):
        totals = np.array(d["draws"][sign]).sum(axis=0)
        expected = sum(np.array(c["offered"]) for c in samples[sign]["cells"])
        assert np.array_equal(totals, expected)
    cal = d["initial_X_reads"]
    assert sum(cal["X"]) + cal["C"][-1] == j.N
    m2 = F(1, 4) * (1 - F(90, 105) / 2)
    m3 = F(1, 8) * (1 - F(98, 105) / 2)
    assert [(1 - t) / (1 + t) for t in (m2, m3)] == [F(3, 4), F(7, 8)]


def test_first_crossing_uses_the_same_ticket():
    d = data()
    clock = d["squared_clock_numerators"]
    for cell, c in enumerate(clock):
        h = sqrt(clock[0] / c)
        present = False
        last = 0
        for m, n in enumerate(d["initial_X_reads"]["C"]):
            s = sqrt(n / j.N)
            threshold = max(0, (1 + s * s - 2 * s * h) / (1 - s * s))
            count = d["admitted"][m][cell]
            assert abs(count / j.T - threshold) <= 0.5 / j.T
            assert count >= last
            for k in [0, count - 1, count, j.T - 1]:
                if 0 <= k < j.T:
                    u = (k + 0.5) / j.T
                    assert (k < count) == (((1 - u) / s + (1 + u) * s) / 2 >= h)
            if present:
                assert count > 0
            present = count > 0
            last = count


def test_observer_prefix_is_a_deterministic_coarsening():
    d = data()
    histories = d["H"]["transcripts"]
    laws = j.first(np.array(d["admitted"]))
    assert len(set(histories)) == 3 * j.STEPS + 1
    for t in (-j.S, 0, j.S):
        p = j.probabilities(laws, t)
        terminal = j.prefix(p, j.STEPS)
        for k in range(1, j.STEPS + 1):
            seen = {}
            for name, w in zip(histories, terminal, strict=True):
                key = name[: 4 * k]
                seen[key] = seen.get(key, 0) + w
            assert len(seen) == 3 * k + 1
            j.close(list(seen.values()), j.prefix(p, k))


def test_relative_entropy_and_action():
    d = data()
    first = j.first(np.array(d["admitted"]))
    for k, row in enumerate(d["records"], 1):
        low, ref, high = [
            j.prefix(j.probabilities(first, t), k) for t in (-j.S, 0, j.S)
        ]

        def action(p):
            return p[1:].reshape(-1, 3)[:, :2].sum()

        for p in (low, high):
            j.close(
                j.reg.entropy(p) - j.reg.entropy(ref),
                log(2) * (action(p) - action(ref)) - j.kl(p, ref),
            )
        j.close(j.kl(low, ref), j.kl(high, ref))
        j.close(
            (action(high) - action(low)) / (2 * j.S), row["calibrated_slope"] / log(2)
        )
        assert abs(row["odd_and_signs"] - row["slope"]) < row["width"]
        assert row["slope"] > row["width"]
    assert d["TV_gap_lower"] > 0.0155
    assert d["records"][2]["KL_replacement"] > 10 * d["records"][-1]["KL_replacement"]
    assert d["records"][2]["KL_nested"] < d["records"][-1]["KL_nested"]


def test_shell_reconstruction_and_aliasing():
    # Two shells in inverse-clock coordinates. A nonoverlapping cut is
    # essential for arbitrary profiles. Outside, only two moments remain.
    rows = data()["records"]
    x = [1 / sqrt(1 - row["R"] ** 2) for row in rows]
    y = [
        sqrt(t * t - 1) * row["ideal_slope"] / log(2)
        for t, row in zip(x, rows, strict=True)
    ]
    j.close(y[:2], (np.array(x[:2]) - 1) / 2)
    j.close(y[2:], (sqrt(2) - 1) / 2)
    mid = (1 + sqrt(2)) / 2
    ambiguity = [(1, 1), (mid, -2), (sqrt(2), 1)]
    residual = [sum(a * max(t - h, 0) for h, a in ambiguity) for t in x]
    j.close(residual[2:], 0)
    assert residual[1] > 0.15
