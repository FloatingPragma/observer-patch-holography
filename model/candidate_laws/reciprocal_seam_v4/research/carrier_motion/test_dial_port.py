import json

import numpy as np
import pytest

from . import dial_port as d
from .test_motion import same, saved


def test_live_receipt():
    report = d.make()
    same(json.loads(json.dumps(report)), saved("dial_port"))
    assert report["minimum_pair_questions"] == 6
    for panel in report["panels"]:
        assert min(r["joint"] for r in panel["returns"]) > 0.0037
        assert max(r["allowance"] for r in panel["returns"]) < 0.07
        assert panel["motion"]["max_position_error"] < 1e-11
        assert panel["independent_12_45"]["max_direct_difference"] < 1e-11
        assert panel["miss_1024"]["trillionths"] <= 8


def test_omitted_stops_and_reversed_mark():
    for team, panel in enumerate(saved("dial_port")["panels"]):
        control = np.array(panel["independent_12_45"]["both_stops_omitted"])
        with pytest.raises(ValueError, match="joint home return unresolved"):
            d.read(control, 1)
        a = np.array(panel["returns"][d.PAIRS.index((0, 3))]["home_means"])
        assert abs(control[0, 0] - a[0, 0]) > 0.06
        actual, erased = d.direct_pair(team, 0, 1)
        assert abs(actual[0, 0] - erased[0, 0]) > 0.02
        assert d.read(actual, 1)[3] == d.R
        assert d.read(actual[[0, 2, 1]], 1)[3] == -d.R


def test_blind_release_and_held_pairs():
    probe = saved("axis_bulk")
    record = saved("dial_port")
    b = d.w.apparatus()[3] == 1
    start = d.w.apparatus()[2].sum(1) / np.sqrt(20)
    u = d.w.calibrated_period()
    truth = np.stack(
        [abs(np.linalg.matrix_power(u, j) @ start) ** 2 @ b for j in range(19, 24)]
    )
    for team, panel in enumerate(record["panels"]):
        reference = probe["panels"][team]["ruler"]
        np.testing.assert_allclose(panel["gram"], reference["gram"], atol=1e-12, rtol=0)
        x = np.array(reference["points"])
        np.testing.assert_allclose(
            panel["squared_ranges"],
            ((x[:, None] - x[None]) ** 2).sum(2),
            atol=1e-12,
            rtol=0,
        )
        np.testing.assert_allclose(
            panel["motion"]["position"], truth, atol=1e-11, rtol=0
        )
        assert np.linalg.matrix_rank(np.diff(truth @ x, axis=0)) == 3


def test_all_native_cycles():
    for p in range(12):
        a = d.rotations(p)
        np.testing.assert_allclose(d.sign(a), -1 / 15, atol=1e-13, rtol=0)
        skew = (a.mean(0) - a.mean(0).T) / 2
        h = d.charts.booked_generators()
        j = (1j * (h[p] - h[d.charts._opposites()[p]])[:3, :3]).real
        np.testing.assert_allclose(skew, d.K * j, atol=1e-13, rtol=0)
