"""Independent contact, rate, and Euclidean checks for the three remountings."""

import json
from math import ceil, sqrt

import numpy as np

from . import star_placement as m
from ...runner import check

DATA = json.loads(m.OUT.read_bytes())


def test_archived_and_prepared():
    check(m.read(), DATA)
    assert DATA["measured_distances"] is DATA["measured_lag"] is None
    assert DATA["star"]["archive_settled_thirds"] == [0, 1, -3, 1, 0]
    assert DATA["star"]["archive_settled_loads"] == [0, 1, 1, 1, 1]
    assert [t["active_leaves"] for t in DATA["mounts"]] == [
        [481, 480],
        [481, 482],
        [480, 482],
    ]
    for trial in DATA["mounts"]:
        arms = trial["active_leaves"]
        gates, fields = m.build(*arms)
        cuts = {i: 0 for i in m.LEAVES}
        cuts[481] = 3
        cuts.update(zip(arms, fields, strict=True))
        assert sum(cuts.values()) == 1
        for i, f in cuts.items():
            assert 3 * (i == 481) - f == (i in arms)
        phase = np.exp(-1j * sum(f * f for f in fields) / 108)
        eye = np.eye(27)
        for gate, axes in zip(gates, [(1, 2), (0, 1)], strict=True):
            swap = eye.reshape(3, 3, 3, 27).swapaxes(*axes).reshape(27, 27)
            np.testing.assert_allclose(
                gate, phase * (0.5 - 0.5j) * (eye + 1j * swap), rtol=0, atol=1e-13
            )
        for obs in trial["observations"].values():
            assert obs["first_leaf"] == [0, 2, 5] and obs["second_leaf"] == [1, 3, 6]
            p = 3 - 4 * obs["repeat"]
            assert abs(obs["reply_contrast"] - (1 + 21 * p) / 192) < 2e-12
            assert obs["reply_contrast"] > 0.0296


def test_corners_and_stability():
    cap = (1 + sqrt(3)) / 2
    for k, (p, q) in enumerate(
        DATA["conditional"]["twice_corner_residuals_in_basis_one_sqrt3"]
    ):
        v = np.array([cap] * k + [1] * (3 - k))
        residual = 11 * v @ v - 3 * v.sum() ** 2 - 2 * v.sum() - 3
        assert abs(2 * residual - p - q * sqrt(3)) < 1e-12
        assert (residual < -0.1) == (k < 3)
    a, b = 0.965, 1.114
    assert a * a - 0.75 * b * b > 0.00047


def test_timing_controls():
    for chord, r, phase, flat in [
        ((3 + sqrt(3)) / 4, (1 + sqrt(3)) / 4, (sqrt(3) - 3) / 4, True),
        (1.35, 1.35 / sqrt(3), -0.1, True),
        (1.001, 0.5005, -0.499, False),
    ]:
        assert (abs(sqrt(3) * r - chord) < 1e-12) == flat
        # Endpoints at integer times, hub at integers plus phase.
        assert ceil(r - phase) == ceil(phase + r) == 1
        assert ceil(4 + phase + r) == 5
        assert 0 < 4 + phase + r - 2 * chord <= 2 + 1e-14
