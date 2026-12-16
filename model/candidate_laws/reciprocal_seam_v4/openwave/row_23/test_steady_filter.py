"""Integer age certificate, sharpness on one home bit and moving-launch replay."""

import json

import numpy as np

from . import steady_filter as sf


def test_lottery_and_earliest_universal_stop():
    receipt = json.loads(sf.OUT.read_text())
    half = list(map(int, receipt["half_tickets"]))
    w = sf.lottery()
    assert list(w) == half + half[-2::-1] and len(w) == 101
    assert sum(w) == int(receipt["total"]) and min(w) > 0
    assert sum(i * k for i, k in enumerate(w)) == 50 * sum(w)
    assert 1e-277 < sf.gram() < 1e-275


def test_held_predictions_on_all_columns():
    n = sf.n
    ops = sf.observations()
    smooth = sf.average(ops, sf.lottery())
    # Also check this by adding explicit unprobed prefixes, on the second bit.
    manual = np.zeros_like(n.ID)
    u = n.ID
    weights = sf.lottery()
    for w in weights:
        manual += n.pull(u, ops[0]) * (w / sum(weights))
        u = n.F @ u
    np.testing.assert_allclose(manual, smooth[0], atol=2e-13, rtol=0)
    np.testing.assert_allclose(n.pull(n.F, smooth), smooth, atol=2e-13, rtol=0)
    assert np.linalg.norm(n.pull(n.F, ops[0]) - ops[0]) > 0.01
    for key, target in (("short", n.Q), ("longer", n.Q), ("predict_next", smooth[-1])):
        w = sf.reader()[key]["coefficients"]
        pred = w[0] * n.ID + np.einsum("k,kij->ij", w[1:], smooth[: len(w) - 1])
        np.testing.assert_allclose(pred, target, rtol=0, atol=1e-8)


def test_moving_words_and_same_horizon_control():
    receipt = json.loads(sf.OUT.read_text())
    ops = sf.observations()
    weighted = sf.average(ops, sf.lottery())
    uniform = sf.average(ops, [1] * 101)
    assert receipt["receiver"] == sf.reader()["receiver"] == 1374951090
    for row in receipt["trials"]:
        i = sf.n.WORDS.index(tuple(map(int, row["word"])))
        rates = weighted[:, i, i].real
        np.testing.assert_allclose(row["home_2_to_33"], rates, rtol=0, atol=1e-12)
        q = sf.n.Q[i, i].real
        assert abs(sf.decode("longer", rates) - q) < 1e-8
        assert abs(sf.decode("predict_next", rates) - rates[-1]) < 1e-8
        assert abs(sf.decode("longer", ops[:, i, i].real) - q) > 0.3
        assert abs(sf.decode("longer", uniform[:, i, i].real) - q) > 0.001
