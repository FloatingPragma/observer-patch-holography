"""Challenge the angle reconstruction, forecasts and false positive controls."""

import json
from math import pi

import numpy as np
import pytest

from ...dynamics import RATE
from ..port_motion import replay as local
from . import reader, replay


def records(e, spacing=1):
    y = np.sin(np.array(reader.TIMES)*e*spacing)**2/24
    return np.rint(np.array([np.zeros_like(y), y])*reader.TRIALS).astype(np.int64)


def test_doubled_clock_is_not_a_free_choice_of_winding():
    # The doubled records coincide for these two rates.
    slow, fast = .25, pi/2-.25
    assert np.max(abs(records(slow, 2)-records(fast, 2))) < 10
    a, b = reader.read(records(slow), doubled=records(slow, 2))
    assert a < slow < b
    with pytest.raises(ValueError, match="Ambiguous"):
        reader.read(records(fast), doubled=records(fast, 2))
    with pytest.raises(ValueError):
        reader.read(records(0.))
    with pytest.raises(ValueError):
        reader.infer((.1, .2), (.15, .16))
    with pytest.raises(ValueError):
        reader.infer((1., 1.1), (.1, .2))


def test_active_receivers_and_held_out_third_turn():
    result = replay.run()
    json.dumps(result, allow_nan=False)
    assert len(result["rows"]) == 6
    for row in result["rows"]:
        assert row["ramp"]["leak"] < 1e-9
        assert row["ramp"]["common"] < 1e-10
        assert abs(row["ramp"]["switch"]-row["ramp"]["floor"]) < 1e-9
        bill = row["admit"]
        for part in bill.values():
            assert abs(part["switch"]) < 1e-10
            assert part["retained"] < 1e-18
        price = bill["addition"]["receiver"]
        assert bill["addition"]["middle"] < 1e-18
        for key in ("work", "donor", "clock"):
            lo, hi = row[key]["price"]
            assert lo < price < hi
        m = row["motion"]
        lo, hi = m["fit"]["price"]
        assert lo < price < hi and hi-lo < 6e-9
        assert m["fit"]["gain"][0] < RATE < m["fit"]["gain"][1]
        assert local.intersects(m["fit"]["gain"], result["neutral"])
        assert row["probe"]["excess"][0] < 1 < row["probe"]["excess"][1]
        assert row["probe"]["charge"][0] < 3*(2*row["side"]-1) < row["probe"]["charge"][1]
        for trial in m["checks"]:
            assert local.intersects(trial["angle"], reader.angle(m["fit"], trial["strength"]))
        assert m["checks"][1]["refusal"] == "Unresolved early angle"
        assert m["training"][0]["background"]["kick"] > 21
        for trial in m["training"]+m["checks"]+[m["test"]]:
            assert max(abs(v) for v in trial["addition"].values()) < 1e-10
        for y, pred in zip(reader.excess(m["test"]["counts"]), m["expected"], strict=True):
            assert local.intersects(pred, [y-reader.RADIUS, y+reader.RADIUS])
        if "controls" in row:
            c = row["controls"]
            assert c["reversed"]["addition"]["retained"] > .12
            assert c["one_sided"]["addition"]["retained"] > .03
            assert c["reversed"]["background"]["switch"] > 6.
            assert abs(c["bill"]["addition"]["receiver"]-price) < 1e-10
            changed = reader.excess(c["test"]["counts"])
            assert np.max(abs(changed-np.mean(m["expected"], axis=1))) > .26
