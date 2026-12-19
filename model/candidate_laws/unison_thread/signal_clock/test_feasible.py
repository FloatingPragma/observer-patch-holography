"""Strict order and gain replay checks on the fixed Thread packets."""

from itertools import permutations
import json
import numpy as np
import pytest
from . import feasible as f


def test_full_certificates():
    saved = json.loads((f.HERE / "feasible.json").read_bytes())
    assert f.report() == saved
    assert saved["b15"]["commuting"]["through"] == 37
    assert saved["b109"]["identity_relaxed"]["through"] == 131
    assert saved["reply"]["three_radians_1882_relaxed"]["through"] == 198
    for key, n in (("b15", 18), ("b109", 118), ("reply", 195)):
        row = saved[key]["identity"]
        assert row["through"] == n
        assert f.arb(row["contradiction"]["sum_rhs"]) < 0


def test_permutations():
    after = np.array(list(permutations([3, 9, 11])))[None]
    before = np.broadcast_to(after[:, :1], after.shape)
    np.testing.assert_array_equal(f.decode(before, f.encode(before, after)), after)
    with pytest.raises(ValueError, match="bad permutation"):
        f.decode(before, np.full((1, 6), 3))


def test_offer_corruption():
    data = f.load()
    trial = data["reply"]
    # Undo the actually changed winning comparison while retaining its signed gains.
    with pytest.raises(ValueError, match="gain or winner"):
        f.replay(trial._replace(wins=data["base"].wins))


def test_scores_and_relaxation():
    data = f.load()
    base = data["base"]
    arm = data["b109"]
    t = 119
    delta = np.arange(1920) / 128
    closing = np.arange(1920) / 256
    for relaxed in [False, True]:
        mat, b = f.order(base, arm, t, delta, relaxed)
        required = []
        for run, values in [(base, closing), (arm, closing + delta)]:
            d = run.delta[t - 1]
            g = run.gain[t - 1]
            scores = d * values - abs(d) / 2
            for row in run.slot[t - 1]:
                for i, j in ((0, 1), (1, 2), (0, 2)):
                    x, y = row[i], row[j]
                    if d[x] == d[y] == 0 or (relaxed and g[x] == g[y] == 0):
                        continue
                    required.append(scores[x] - scores[y])
        np.testing.assert_array_equal(required, b - mat @ closing)
