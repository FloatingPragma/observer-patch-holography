"""Check C3 with the native undisturbed and order-marked sign detectors."""

import json

import numpy as np

from ... import dynamics
from ..row_13 import neutral_gap
from . import moving_work as m


def effect(row):
    a, b, x, y = row
    z = (a + b) / 2
    c = x - z + 1j * (z - y)
    return np.array([[a, c], [c.conjugate(), b]])


def test_prediction_and_signs():
    saved = json.loads(m.OUT.read_text())
    result = m.report()
    gap = json.loads(m.GAP.read_text())
    assert result["inputs"] == saved["inputs"]
    assert saved["manifest"] == gap["manifest"]
    for key in ("exchange", "k"):
        np.testing.assert_allclose(result[key], saved[key], rtol=0, atol=1e-13)
    x, y = neutral_gap.X, neutral_gap.Y
    for side in "NP":
        row = saved[side]
        for key, value in result[side].items():
            np.testing.assert_allclose(value, row[key], rtol=0, atol=1e-13)
        work = np.zeros((2, 2), complex)
        sign = np.zeros_like(work)
        flag = np.zeros_like(work)
        for label in (1, 5):
            source = effect(gap[side]["joint4"]["charge_at_Y"][str(label)])
            guide = dynamics.Sector([(x, y)], {x: 0, y: label}, [row["cut"]])
            out = guide.evolve(1)
            before, after = [guide.work(v, [0]) for v in (guide.launch(), out)]
            change = (after["field"] - before["field"]) / dynamics.WORK_PER_PHASE
            work += change * source
            sign += after["swap_means"][0] * source
            flag += source
            # An unread measurement of charge at X removes the off-diagonal.
            marked = np.diag(abs(out) ** 2)
            assert abs(np.trace(marked[guide.swaps[0]])) < 1e-14
            assert abs(abs(out[1]) ** 2 - marked[1, 1]) < 1e-14
        check = dict(rtol=0, atol=1e-12)
        np.testing.assert_allclose(flag, effect(row["flag"]), **check)
        np.testing.assert_allclose(sign, flag - 2 * effect(row["odd"]), **check)
        np.testing.assert_allclose(work, saved["exchange"] * sign, **check)
        np.testing.assert_allclose(np.linalg.eigvalsh(work), row["work"], **check)
        for key, name in (("arrival", "arrival"), ("joint", "vacancy")):
            np.testing.assert_allclose(
                np.linalg.eigvalsh(effect(row[key])), gap[side]["joint4"][name], **check
            )


def test_margin_for_all_mixtures():
    saved = json.loads(m.OUT.read_text())
    for side, sense in (("N", 1), ("P", -1)):
        row = saved[side]

        def floor(key):
            return min(sense * value for value in row[key])

        assert abs(row["alpha"]) + abs(row["beta"]) < 2.751
        assert floor("work") - 0.25 * 0.000021 > (0.00609 if side == "N" else 0.01721)
        assert floor("signed") - 0.000021 > 0.0077
        assert floor("charge_test") - 1.125 * 0.000021 > 0.0034
        assert max(row["changed_reference"]) + 1.125 * 0.000021 < -0.00017
