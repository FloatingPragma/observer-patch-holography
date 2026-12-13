"""Verify regional charge identity, age classes, error and rank margins."""

import json
from pathlib import Path

import numpy as np

from . import triple_charge as t

SAVED = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())


def test_charge_by_prefix_and_occupied_rank():
    (w, _, _, cuts), spaces, ids = t.v.e.m.sector(12)
    tags = ids[spaces[:, 8] - spaces[:, 0] <= 9].transpose(1, 0, 2, 3).reshape(2, -1)
    for k in (0, 1):
        for m in range(3):
            bank = tags[k, (np.arange(2430) // 27) % 3 == m]
            seats = np.nonzero(w[bank])[1].reshape(810, 10)
            positions = seats[:, [2, 5, 8, 9]]
            cumulative = np.take_along_axis(cuts[bank], positions, axis=1)
            regions = np.diff(cumulative, axis=1, prepend=0)
            goal = np.array(t.charges(k, m))
            assert SAVED["banks"][3 * k + m]["thirds"] == goal.tolist()
            np.testing.assert_array_equal(regions, np.tile(goal, (810, 1)))
            assert sum(goal[:3]) == 3 * k and sum(goal) == 0
            labels = np.take_along_axis(w[bank], seats, axis=1)
            groups = labels[:, :9].reshape(810, 3, 3)
            assert np.all((groups == 1).sum(axis=2) == 2)
            assert np.all(labels[:, 9] == 4 + k)


def test_ages():
    keys = [t.age_key(j) for j in range(65)]
    assert len(set(keys)) * 16 == 784
    layers = SAVED["layers"]
    for age, (name, shortened) in enumerate(keys):
        origin = int(name[-1])
        assert (origin + shortened) % 4 == 0
        if age != shortened:
            assert age == shortened + 1 and layers[-age % 4] == [5]
    # The omitted visit has equal labels, zero middle cut, and equal prices.
    data, spaces, ids = t.v.e.m.sector(12)
    _, cost, _, floor = t.v.e.setup(data, spaces, ids)
    assert floor.sum() == 16 and np.all(cost[floor] == 12)
    assert not np.any(data[0][floor, 5:7]) and not np.any(data[3][floor, 5])


def test_fixed_receiver_sensitivity():
    assert SAVED["rate"] == t.RATE and SAVED["horizon"] == t.END
    assert SAVED["cut"] == t.v.CUT
    eta = 2e-9
    for row in SAVED["banks"]:
        assert row["retained_minimum"] > 0.000068
        assert row["norm"] < 0.94
        assert abs(row["norm"] ** 2 * row["retained_minimum"] - t.RATE) < 1e-13
        assert row["split_singular"] > 1e-8
    residual = max(SAVED[k] for k in ("split_residual", "output_residual"))
    assert residual < 1e-10
    delta = residual + 0.94 * np.sqrt(2 * 4860 * 880) * eta
    assert (np.sqrt(t.RATE) - delta) ** 2 > 0.0000599
    assert delta**2 < 1e-9
    assert min(SAVED["correct_limits"]) > 0.0000599
    assert max(SAVED["max_mean_wrong"], SAVED["split_mean"]) < 1.0e-9
    assert SAVED["monitored_lower"] == t.certificate(0.0000599, 1e-9, 1e-9)
    assert SAVED["monitored_lower"] > 0.000044
    assert t.certificate(0, 0, 1) == 0


def test_longer_windows_and_falsifiers():
    # To recognize every age, the correct launch needs one free direction
    # per stop after annihilating all split and all wrong-launch columns.
    eta = 2e-9 * np.sqrt(2 * 810 * 970)
    assert 810 - 794 < 68 // 4
    assert SAVED["rank_witness"]["68"][0] - eta > 0.00017
    assert len(SAVED["rank_witness"]["72"]) == 6
    assert min(SAVED["rank_witness"]["72"]) - eta > 0.000022
    for key, rates in SAVED["controls"].items():
        assert rates[0] > (3.8e-5 if key.startswith("free") else 1.2e-5)


def test_decoder_on_orthogonal_test_bank():
    # Synthetic small columns with a split, two wrong launches and a repeated
    # direction. The first correct launch has a large wrong-class component.
    h = np.eye(8, dtype=complex)
    b = h[:, [0, 1, 1]]
    f = h[:, [2, 3, 3, 4, 5]] * 0.2
    f[:, 0] += 0.4j * h[:, 3] + 0.2 * h[:, 0]
    right = np.array([True, False, False, True, False])
    r, _ = t.reader(b, f, right)
    np.testing.assert_allclose(r @ b, 0, atol=1e-13, rtol=0)
    np.testing.assert_allclose(r @ f[:, ~right], 0, atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        r @ f[:, right], np.eye(2) * np.sqrt(t.RATE), atol=1e-13, rtol=0
    )
