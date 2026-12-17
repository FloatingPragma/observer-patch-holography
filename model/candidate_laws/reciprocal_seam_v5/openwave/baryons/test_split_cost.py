"""Read the local questions directly and check the scope of the prices."""

import json
from itertools import permutations
from math import pi
from pathlib import Path

import numpy as np
import pytest

from . import split_cost as s


@pytest.fixture(scope="module")
def run():
    return s.report()


def test_all_dates(run):
    saved = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())
    assert run.keys() == saved.keys()
    for name in run.keys() - {"N", "P"}:
        assert run[name] == saved[name]
    for name, bound in (("N", 4.09), ("P", 4.46)):
        item = run[name]
        assert item.keys() == saved[name].keys()
        for field in item:
            np.testing.assert_allclose(item[field], saved[name][field], rtol=0, atol=3)
        assert item["split_shift"] / s.UNIT - 1e-6 > bound
        line, reset = np.array(item["total"]) / s.UNIT
        assert line + 0.93 < bound < reset
        assert item["layout_tv"][:2] == [0, 0]
        assert item["layout_tv"][2] > 0.21 * s.UNIT
        assert min(np.array(item["charges_4"])[:, 0]) > 0


def test_detectors_and_held_charge(run):
    ref = json.loads(s.profile.METER.read_bytes())
    g = s.profile.source.guide(False)
    frame = s.embedding(g)
    words = np.array(sorted(set(permutations((1, 1, 2, 2, 3, 3)))))
    w, _, _, cuts = g.data
    q = np.asarray(s.profile.v5.Q)[w]
    for arm, companion in (("N", 4), ("P", 5)):
        line = s.profile.line(g, ref, arm, companion)[0]
        a = g.layer(s.LAYERS[0]) @ line
        # Direct ordinary colour reports in the 90-word representation.
        for k, x in ((2, line), (6, line), (7, a)):
            rank = (w[:, :k] == 1).sum(axis=1)
            both = (w[:, k : k + 2] == 1).all(axis=1)
            i = rank[both]
            agrees = words[:, i].T == words[:, i + 1].T
            prob = abs(x.reshape(-1, 5)[both] @ frame.T) ** 2
            assert abs(prob[agrees].sum() - s.average(x, s.equal(g, k))) < 1e-12
        # After an unread E5 mark, the law's one-contact hop gives the entire mean.
        d = (cuts[:, 5] ** 2 - (cuts[:, 4] + q[:, 6]) ** 2) / 216
        omega = np.hypot(pi / 4, d)
        hop = ((pi / 4) * np.sin(omega) / omega) ** 2
        charge = s.rates(a[:, None]) @ (q[:, 6] + hop * (q[:, 5] - q[:, 6])) / 3
        line_q, reset_q, marked = np.array(run[arm]["charges_6_after_B"]) / s.UNIT
        assert abs(charge - marked) < 1e-9
        hit, miss = np.array(run[arm]["matching_78_after_A"]) / s.UNIT
        assert hit > 0.226 and abs(miss) < 1e-9
        assert abs(line_q - reset_q) / hit < 0.583
        assert marked - line_q > 0.0074


def test_association_cost_order(run):
    def contrast(item):
        line, reset = np.array(item["matching_on_A"]).sum(axis=1) / s.UNIT
        first = pi * (line - reset)
        costs = np.array(item["by_visit"]) / s.UNIT
        assert abs(first - (costs[0, 1] - costs[0, 0])) < 1e-8
        return np.array([first, (costs[:, 1] - costs[:, 0]).sum()])

    first, full = contrast(run["P"]) - contrast(run["N"])
    assert first < -0.035 < -8 * pi * 0.001
    assert full > 0.160 > 4 * (4 * pi + 12) * 0.001


def test_two_resets_read_a_differential_wait():
    """Two ordinary rates distinguish both phase quadratures after rejoining."""
    ref = json.loads(s.profile.METER.read_bytes())
    g = s.profile.source.guide(False)
    w, _, _, cuts = g.data
    charge = np.asarray(s.profile.v5.Q)[w]
    assert np.array_equal(charge[:, :9].sum(axis=1), -charge[:, 9])
    end = np.repeat(cuts[:, 8], 5)
    hit = np.repeat((cuts[:, 7] == 3) & (cuts[:, 8] == 0), 5)
    assert np.array_equal(hit, np.repeat((w[:, 8:] == [5, 4]).all(axis=1), 5))
    for layer in s.LAYERS:
        i, j = g.generator(layer).nonzero()
        assert np.array_equal(end[i], end[j])
    gates = [g.layer(layer) for layer in ref["layers"]]
    assert ref["layers"] == [[6, 2], [7, 1, 5], [4, 8, 0], [3]]
    rows = []
    for arm, label in (("N", 4), ("P", 5)):
        line = s.profile.line(g, ref, arm, label)[0][:, None]
        reset = (line.reshape(-1, 5)[:, None, :] * g.det[None, :, None]).reshape(-1, 5)
        for x in (reset, line):
            for k in (0, 1, 2, 3, 0, 1):
                x = gates[k] @ x
            a, b, other = (
                (gates[2] @ (x * (end == cut)[:, None]))[hit] for cut in (0, 3, -1)
            )
            assert not other.any()
            mixed = np.vdot(a, a).real + np.vdot(b, b).real
            z = 2 * np.vdot(a, b)
            rows.append([mixed, z.real, z.imag])
            # Omit only E8²/108 on D,A,B, a counterfactual diagonal change.
            omitted = (gates[2] @ (x * np.exp(3j * end[:, None] ** 2 / 108)))[hit]
            assert (
                abs(np.linalg.norm(omitted) ** 2 - mixed - (z * np.exp(0.25j)).real)
                < 1e-12
            )
    rows = np.array(rows)[[0, 2, 1, 3]]
    np.testing.assert_allclose(
        rows,
        [
            [0.050545, -0.002616, 0.019061],
            [0.068651, 0.019847, 0.019142],
            [0.027245, 0.000802, 0.020225],
            [0.031247, 0.015765, 0.021869],
        ],
        atol=5.1e-7,
        rtol=0,
    )
    matrix = rows[:2, 1:]
    assert np.linalg.svd(matrix, compute_uv=False)[-1] > 0.014
    assert np.linalg.norm(rows[2:, 1:] @ np.linalg.inv(matrix), np.inf) < 1.145
    assert min(rows[:, 1:] @ [1 - np.cos(0.25), np.sin(0.25)]) > 0.0046
