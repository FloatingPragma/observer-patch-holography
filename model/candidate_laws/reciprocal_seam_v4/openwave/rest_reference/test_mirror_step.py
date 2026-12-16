"""Check the held neutral step independently of the mirrored electrical readings."""

import json
from math import hypot, pi, sin

import numpy as np

from . import mirror_step as ms


def test_receipt_contact_and_boundary():
    saved = json.loads(ms.OUT.read_bytes())
    fresh = ms.report()
    assert (
        saved["manifest"]
        == fresh["manifest"]
        == "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
    )
    assert [a["holders"][2] for a in fresh["paths"]] == [1370751981, 1370965884]
    for i, (panel, old) in enumerate(zip(fresh["paths"], saved["paths"], strict=True)):
        lo, hi = panel["occupancy_step"]
        assert lo < 0 < hi and max(abs(lo), hi) < (1.641e-6, 2.040e-6)[i]
        np.testing.assert_allclose([lo, hi], old["occupancy_step"], rtol=0, atol=1e-14)
        for f in range(-3, 1):
            for arm, readings in panel["followup"][str(f)].items():
                s = ms.contact(panel["holders"], f, arm)
                if arm != "original":
                    assert sorted(s.initial) == [0, 4, 5, 5]
                assert s.fluxes[s.swaps[0, 0]][0] == f + 3
                for case, observed in readings.items():
                    np.testing.assert_allclose(
                        observed, old["followup"][str(f)][arm][case], atol=1e-13, rtol=0
                    )
                    step = (2 * f + 3) / 36 if arm != "UV" else 0
                    if case == "planted":
                        step += {
                            "original": 0.01,
                            "LV": 0.01,
                            "LU": 0.006,
                            "UV": 0.004,
                        }[arm]
                    g = pi / 4
                    w = hypot(g, step / 2)
                    p = (g * sin(w) / w) ** 2
                    assert p > 0.49 and abs(step) < 0.1
                    np.testing.assert_allclose(
                        observed,
                        [p, 0.5 - p * step / (2 * g), step],
                        rtol=0,
                        atol=1e-13,
                    )


def test_held_upper_step_and_wrong_mirror():
    for path in ms.report()["paths"]:
        panel = path["followup"]
        for fields in ((-1, -2), (0, -3)):
            for case in ("native", "planted"):
                lv, lu, uv = [
                    sum(panel[str(f)][arm][case][2] for f in fields) / 2
                    for arm in ("LV", "LU", "UV")
                ]
                np.testing.assert_allclose(lv - lu, uv, atol=1e-13, rtol=0)
                assert abs(uv - (0.004 if case == "planted" else 0)) < 1e-13
        fake = (panel["-1"]["LV"]["native"][2] + panel["-3"]["LV"]["native"][2]) / 2
        assert abs(fake + 1 / 36) < 1e-13
    assert (pi / 2 + 0.1) * 1e-5 / (0.49 - 1e-5) < 3.42e-5
