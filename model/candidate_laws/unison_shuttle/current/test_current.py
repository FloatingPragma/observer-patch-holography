"""Independent scores in a different grounding, and a bad ordering control."""

import json
import numpy as np
import pytest
from scipy.linalg import solve

from . import read

ROWS = json.loads((read.HERE / "current.json").read_bytes())["cases"]


def test_all():
    assert len(ROWS) == 24
    assert sum(r["writes"] for r in ROWS.values()) == 2259
    for r in ROWS.values():
        assert r["initial"] - 2 * r["pairs_lost"] == r["survivors"]
        assert r["speed"][0] < 0.093 and r["min_chord"] > 0.155
        assert r["hand_bound"][0] < 0.01283
        assert np.all(np.diff(r["hand_bound"]) < 0)
        f = r["flux"]
        assert f["dof"] == 319 * (r["writes"] - 1)
        assert min(f["tail"], f["lower_tail"]) > 0.025
        assert f["vs_delayed"] > 74 and f["vs_none"] > 215
        assert f["dynamic"]["lower"] > 0.169


@pytest.mark.parametrize("arm", ["quiet", "a", "b"])
def test_independent(arm):
    root = (
        read.records.ROOT if arm == "quiet" else read.HERE.parent / "relay" / "sample"
    )
    key = "shuttle/L2-116093/" + arm
    pin = json.loads((root / "manifest.json").read_bytes())["cases"][key]
    info, tape, hands, _ = read.records.receive(root, key, pin)
    row = ROWS[key]
    # Confirm a replay without close, loop, opening contrast or any random input.
    y = (tape["lo"] + tape["hi"]) / 2
    replay = read.read(info, dict(lab=tape["lab"], lo=y, hi=y), hands)
    np.testing.assert_allclose(replay["hand_bound"], row["hand_bound"])
    np.testing.assert_allclose(replay["flux"]["residual"], row["flux"]["residual"])
    code = read.records.sphere._codes(info).astype(int)
    before, peer, after = (code // d % 3 for d in (27, 9, 3))
    assert np.sum((before != 1) & (peer == 1) & (before != after)) == row["moves"]
    assert np.sum((before == 0) & (peer == 2)) == row["pairs_lost"]
    signal = after[:, 2::3][:, :-1] - before[:, 0, None]
    slots = read.records.memory.chart(info)[2]
    D = np.zeros((len(slots), y.shape[1]))
    for i, st in enumerate(slots):
        D[i, st] = np.where(i < np.array(info["neighbors"][i]), 1, -1)
    w = signal - signal.mean(axis=1, keepdims=True)
    w /= np.abs(w).sum()
    z = D.T @ w
    dyn = row["flux"]["dynamic"]
    np.testing.assert_allclose(
        [(z * y[1:].T).sum(), np.sqrt(3) * np.linalg.norm(z)],
        [dyn["measured"], dyn["sigma"]],
    )
    # Ground home zero and solve for the shortest vector of edge errors.
    B = D[1:]
    r = B @ y[1:].T - signal[1:]
    edge = B.T @ solve(B @ B.T, r, assume_a="pos")
    np.testing.assert_allclose((edge**2).sum() / 3, row["flux"]["residual"])
    with pytest.raises((AssertionError, ValueError)):
        read.read(
            info,
            dict(lab=np.broadcast_to(info["partners"], tape["lab"].shape), lo=y, hi=y),
            hands,
        )
