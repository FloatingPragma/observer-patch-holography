"""Replay first meetings with the two colours distinguished throughout."""

from itertools import combinations
import json
from math import sqrt

import numpy as np
import pytest

from . import colour_registration as c


def test_meeting_and_identity_on_the_whole_neutral_space():
    sheets = c.guide.registration()
    saved = json.loads(c.OUT.read_text())
    assert saved["priority"] == c.guide.PIN
    assert saved["initial_active_flux"] == 0
    assert saved["manifest"] == json.loads(c.guide.INPUTS.read_bytes())["manifest"]
    for row, actual in zip(saved["cases"], c.report()["cases"], strict=True):
        for k in ("history", "pair", "entry", "ports", "stop", "arrival"):
            assert row[k] == json.loads(json.dumps(actual[k]))
        for k in ("meet", "meet_and_odd", "alternate_xi", "xi", "full_square"):
            assert row[k] == pytest.approx(actual[k], abs=1e-13)
        key = row["entry"]
        pair = tuple(row["pair"])
        s, _, v, pos = c.guide.open_guide(sheets[key], pair, (1, 2), field=0)
        assert not any(s.fluxes[0])
        gates = c.guide.gates(s)
        slot = [*sheets[key][0], *(sheets[key][1][i, 0][0] for i in pair)]
        plus = np.logical_or(pos == 1, pos == 2)
        adjacent = np.zeros(len(s.words), dtype=bool)
        for a, b in s.edges:
            adjacent |= plus[:, slot.index(a)] & plus[:, slot.index(b)]
        a, b = row["arrival"]
        for i in range(row["stop"]):
            assert not v[adjacent].any()
            v = c.guide.advance(gates[i % len(gates)], v)
        on = (pos[:, a - 1] == 1) & (pos[:, b - 1] == 2)
        assert not v[adjacent & ~on].any()
        gram = v[on].conj().T @ v[on]
        np.testing.assert_allclose(gram, row["meet"] * np.eye(20), atol=2e-14, rtol=0)
        assert row["meet"] > 0.0312
        assert abs(row["meet_and_odd"] - row["meet"] / 4) > 0.0065


def test_colour_filter_and_missing_axis():
    rays = c.booked_generators()[:, :3, :3]
    odd = (np.eye(9) - np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)) / 2
    table = c.report()
    low = (3 - sqrt(5)) / 10
    np.testing.assert_allclose(
        table["calibration_xi"], np.eye(3) * (1 - low) + low, rtol=0, atol=1e-13
    )
    assert np.linalg.eigvalsh(sum(rays[k] for k in c.CAL)).min() > 0.49
    np.testing.assert_allclose(table["flip_xi"][:2], 1, atol=1e-13, rtol=0)
    assert table["flip_xi"][2] < 0.42
    for row in table["cases"]:
        a, b = row["ports"]
        p = c.overlap(odd, np.kron(rays[a], rays[b]))
        assert p * row["meet"] == pytest.approx(row["meet_and_odd"], abs=2e-14)
        assert abs(row["alternate_xi"] - row["xi"]) > 0.5


def test_two_interpretations_of_the_same_rays():
    rays = c.booked_generators()[:, :3, :3]
    vectors = np.stack(
        [2 * rays[:, i, j].imag for i, j in [(1, 2), (2, 0), (0, 1)]], axis=1
    )
    for a, b in combinations(range(12), 2):
        assert c.overlap(rays[a], rays[b]) == pytest.approx(
            ((1 + vectors[a] @ vectors[b]) / 2) ** 2, abs=1e-13
        )
    chart = json.loads(c.guide.guide.OUT.read_text())["entries"]
    for key, (_, edges) in c.guide.registration().items():
        q = np.stack([vectors[edges[i, i + 1][3]] for i in (2, 3, 4)])
        base = c.guide.guide.AXES[int(edges[2, 3][3] in (0, 2, 8))]
        centre = vectors[list(base)].mean(axis=0)
        planar = q - np.array([1, -1, 1])[:, None] * centre
        planar /= np.linalg.norm(planar, axis=1, keepdims=True)
        assert q[0] @ q[1] == pytest.approx(1 / sqrt(5))
        assert q[1] @ q[2] == pytest.approx(1 / sqrt(5))
        for case in c.report()["cases"]:
            if case["entry"] == key:
                assert np.linalg.norm(q.sum(axis=0)) ** 2 == pytest.approx(
                    case["full_square"]
                )
                assert np.linalg.norm(planar.sum(axis=0)) ** 2 == pytest.approx(
                    case["plane_square"]
                )
                assert case["plane_square"] == chart[key]["squares"]["25"]
