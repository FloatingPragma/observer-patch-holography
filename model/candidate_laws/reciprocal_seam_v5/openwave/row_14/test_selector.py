"""An electric selector and independent marked versus unmarked replay."""

import json
from pathlib import Path

import numpy as np

from . import selector as s

HERE = Path(s.__file__).parent


def test_selector():
    data = s.report()
    stored = json.loads((HERE / "selector.json").read_bytes())
    profile = json.loads((HERE / "profile.json").read_bytes())
    colour = json.loads((HERE.parent / "row_13" / "colour_guard.json").read_bytes())
    for key in data.keys() - {"N", "P"}:
        assert data[key] == stored[key]
    assert data["manifest"] == profile["manifest"] == colour["manifest"]
    assert data["homes"] == colour["holders"]
    assert s.u.cost_error() < 0.000121 and 4 * 25 * 0.000121 < 0.013
    unit = data["unit"]
    for arm in ("N", "P"):
        a, b = data[arm], stored[arm]
        for key in a.keys() - {"at_stop"}:
            np.testing.assert_allclose(a[key], b[key], atol=5, rtol=0)
        for stop, item in a["at_stop"].items():
            np.testing.assert_allclose(item, b["at_stop"][stop], atol=5, rtol=0)
        target = np.array(a["target"]) / unit
        assert a["next_price"] / unit - target[0] > 0.35
        assert target[7] - a["next_cut_rise"] / unit > 0.31
        assert abs(a["flat_loss"] / unit) < 0.0002
        old = profile[arm]
        np.testing.assert_allclose(
            target[:6],
            np.array([old["duration_and_phase"][0], *old["shell"]]) / profile["unit"],
            rtol=0,
            atol=1e-7,
        )
        assert abs(target[6] - colour[arm][0][1] / colour["unit"]) < 1e-7
        win, second = np.array(a["at_stop"]["17"]) / unit
        assert win - second > 0.028
        assert win - 0.000121 - 0.00028 > a["minimum_loss"] / unit
        assert a["other_weight_cap"] / unit < 0.02
        low, high = np.array(a["lower"]) / unit, np.array(a["upper"]) / unit
        assert min(low[[1, 6, 7, 8]] - [0.0075, 0.162, 2, 2]) > 0
        if arm == "N":
            for t in (1, 5, 9, 13):
                line, best = np.array(a["at_stop"][str(t)]) / unit
                assert best - line > 0.002
            assert max(high[2:4]) < -0.23 and min(low[4:6]) > 0.144
        else:
            assert low[8] > 3.14 and high[3] < -0.028
    assert (data["N"]["lower"][0] - data["P"]["upper"][0]) / unit > 0.121


def test_binary_copy_instead_of_phase_flip():
    # Independent inverse iteration from the archived profile receipt.
    ref = json.loads((HERE / "profile.json").read_bytes())
    stored = json.loads((HERE / "selector.json").read_bytes())
    u = s.u
    g = u.profile.source.guide(False)
    gates = [g.layer(k) for k in u.split_cost.LAYERS]
    for arm, c in (("N", 4), ("P", 5)):
        phase = ref[arm]["duration_and_phase"][1]
        x, _ = u.profile.line(g, {"unit": ref["unit"], arm: {"phase": phase}}, arm, c)
        fields = g.data[3]
        yes = np.repeat((fields[:, 2] - fields[:, 8]) % 2 == 0, 5)
        # Columns one and two are distinct retained records on the copied arm.
        copies = np.column_stack((x, x * yes, x * (~yes)))
        for t in range(1, 18):
            copies = gates[(t - 1) % 4] @ copies
            total = (abs(copies) ** 2).sum(0)
            np.testing.assert_allclose(
                [total[0], total[1:].sum()], 1, rtol=0, atol=1e-11
            )
            last = max(n for n in s.STOPS if n <= t)
            p = (abs(copies[yes]) ** 2).sum(0)
            assert (
                abs(
                    2 * (p[0] - p[1:].sum())
                    - stored[arm]["at_stop"][str(last)][0] / stored["unit"]
                )
                < 1e-7
            )
