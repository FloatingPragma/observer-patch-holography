"""Independent detector, launch and finite array checks for the two endpoint signs."""

import json
from itertools import combinations
from math import pi

import numpy as np

from ...dynamics import Sector
from . import pair_control as p


def test_two_mark_turns():
    # The early pulse may introduce a second mark. Check adjacent and separated
    # pairs against the registered comparison, including their actual collision.
    edges = [(j, j + 1) for k in (0, 1) for j in range(k, 5, 2)]
    path = Sector(edges, {j: 2 if j < 2 else 1 for j in range(6)}, [0] * 5)
    idx = [
        p.INDEX[sum(1 << i for i in range(6) if word[path.owners.index(i)] == 2)]
        for word in path.words
    ]
    x = np.zeros((len(p.WORDS), len(idx)), complex)
    x[idx] = np.eye(len(idx))
    # The left edge is shared, but site 5 would leak into site 6 at B.
    # Restrict starts to 0..3. Neither end of that missing link is occupied at B.
    source = [idx.index(p.INDEX[2**i + 2**j]) for i, j in combinations(range(4), 2)]
    stopped = p.walk(x[:, source], 1)
    for k, j in enumerate(source):
        np.testing.assert_allclose(
            stopped[idx, k], path.evolve(2, np.eye(len(idx))[j]), atol=3e-14, rtol=0
        )
    np.testing.assert_allclose(p.walk(stopped, -1), x[:, source], atol=3e-14, rtol=0)


def test_reading_and_crossed_controls():
    tape = p.s.guide.ordered(p.s.guide.tapes(p.H))
    shots = p.report()
    idx, g = p.s.shape(p.WIDTH, p.N)
    first = idx[len(idx) // 2] - 4
    empty, means = p.s.launch(idx - first, g, np.array([0, 1, 7, 8]), tape)
    assert max(abs(means)) < 1e-14
    assert max(abs(p.s.launch(idx - first, g, np.array([3, 5]), tape)[1])) > 0.01
    signed = []
    for row in shots["rows"]:
        a, b = row["stops"]
        assert abs(row["norm"] - (1 / empty - 1)) < 2e-14
        assert abs(row["blank"][0] - tape[b - a].real) < 2e-14
        # The anticommutator of two products differs from simply
        # multiplying the two local anticommutators.
        for label in ("blank", "unit"):
            target, measure, kick = row[label]
            assert abs(target - (measure - kick)) < 2e-14
            assert min(abs(measure - target), abs(measure + kick - target)) > 0.002
        if (a, b) == (0, 7):
            assert row["unit"][0] - row["blank"][0] < -0.00087
        signed.append((row["unit"][0] / row["blank"][0] - 1) / empty)
        for k, data in row["collective"].items():
            k = int(k)
            # Decode by mixing the two load probabilities independently.
            d = (row["unit"][0] - row["blank"][0]) / (1 - empty)
            prob = row["norm"] / (k + row["norm"])
            unit = d * prob * p.N**2 / (4 * pi)
            assert abs(unit - data["unit_change"]) < 2e-12
            assert abs(data["slope"] - unit / (1 - prob)) < 2e-12
            assert abs(data["slope"]) < data["bound"]
    assert (
        abs(
            signed @ np.array([1, -1, -1, 1])
            - shots["log_rectangle_derivative_times_K"]
        )
        < 1e-13
    )
    assert 0.08768 < shots["log_rectangle_derivative_times_K"] < 0.08769


def test_receipt():
    receipt = json.loads(p.OUT.read_text())
    run = p.report()
    for key in run.keys() - {"rows", "log_rectangle_derivative_times_K"}:
        assert run[key] == receipt[key]
    assert (
        abs(
            run["log_rectangle_derivative_times_K"]
            - receipt["log_rectangle_derivative_times_K"]
        )
        < 1e-12
    )
    for row, stored in zip(run["rows"], receipt["rows"], strict=True):
        for key in ("blank", "unit", "stops", "norm"):
            np.testing.assert_allclose(row[key], stored[key], atol=2e-13, rtol=0)
        for k, values in row["collective"].items():
            for name, value in values.items():
                assert abs(value - stored["collective"][k][name]) < 2e-10
