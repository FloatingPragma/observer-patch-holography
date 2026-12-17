"""Independent generator replay and the equal-mean control."""

import json

import numpy as np

from . import certificate as c
from . import occupation as o


def test_residence():
    r = c.all_receipts()
    assert r == json.loads((o.HERE / "dwell.json").read_bytes())
    for label, key in ((1, "positive"), (5, "negative")):
        d = o.solve(label)
        assert d["residual"] < 1e-12 and d["two_step_bound"] < 0.83
        trial = r[key]
        for case, raw in d["measurements"].items():
            for name, reference in zip(("J", "V", "T"), raw.values(), strict=True):
                assert np.allclose(trial[case][name], reference, rtol=0, atol=1e-12)
        y = np.array(trial["equal_mean"]["direction"])
        P = np.array([0.25 - 0.05 * y, 0.25 + 0.05 * y])
        assert np.all(P > 0)
        a = trial["after"]
        for name in ("J", "V"):
            assert abs(np.diff(P @ a[name])[0]) < 1e-12
        assert np.diff(P @ a["L"])[0] > 0.0003
        assert np.allclose(
            np.array(trial["recovery"]["weights"])
            @ np.array([[1] * 4, a["J"], a["H"], a["L"]]),
            [0, 1, 0, 1],
            atol=2e-10,
        )
