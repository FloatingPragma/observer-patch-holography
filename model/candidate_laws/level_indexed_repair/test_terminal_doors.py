"""Receipt clocks inferred from terminal doors on whole and bounded openings."""

from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).resolve().parent / "experiments" / "clock_crossing" / "common_source" / "phase"
W = run_path(str(HERE / "withheld.py"))
V = W["V"]
F = run_path(str(HERE / "flights.py"))


@pytest.mark.parametrize("level", [0, 1])
@pytest.mark.parametrize("flip", [False, True])
def test_whole_sphere(level, flip):
    counts = V["score"](V["load"](level)[flip], level, flip)
    assert counts == {
        "closed": (779, 204)[level],
        "withheld": (1143, 16392)[level],
        "repeated": (388, 5180)[level],
        "return": (64, 302)[level],
        "changed ratios": (45, 314)[level],
        "multiple": ((1601, 1605), (110, 108))[level][flip],
        "pair cuts": (34217, 10424)[level],
        "in flight": ((15914, 15895), (8334, 8333))[level][flip],
        "double": (123, 4)[level],
    }


@pytest.mark.parametrize("level", [0, 1])
def test_withhold_current_door(level):
    assert W["score"](level) == {
        "receipts": (2034, 95272)[level],
        "ties": (135, 2750)[level],
        "intervals": (1220, 76278)[level],
        "changed payer": (10, 224)[level],
        "changed panel": (5, 112)[level],
    }


def test_reject_leakage_and_bad_calibration():
    d = V["load"](0)[0]
    reader = V["prepare"](d, 0, False)
    with pytest.raises(ValueError, match="missing receiver"):
        reader.incoming(reader.initial, (0, 1), 0)
    with pytest.raises(ValueError, match="Leave the receiver out"):
        reader.hidden(reader.initial, 1, 0)
    with pytest.raises(ValueError, match="Invalid door"):
        reader.observe([3, *reader.initial[1:]])
    with pytest.raises(ValueError, match="integer check"):
        V["Reader"](reader.chart, reader.initial, reader.taps, reader.scale - 1)
    with pytest.raises(ValueError, match="same reading"):
        V["Reader"](reader.chart, reader.initial, reader.taps[:2], reader.scale)


def test_symmetry_and_rounding_controls():
    meter = F["Meter"]({0: [1, 2, 3], 1: [0, 2, 3]})
    with pytest.raises(ValueError, match="displacements coincide"):
        F["Grid"](meter, 40).calibrate()
    with pytest.raises(ValueError, match="unique"):
        meter.locate(0, meter.register())
    with pytest.raises(ValueError, match="lose"):
        F["Grid"](meter, 2).closed(0)
    with pytest.raises(ValueError, match="exterior contact"):
        F["Meter"]({u: [v for v in range(4) if v != u] for u in range(4)})


def test_bounded_panel_and_marked_returns():
    small, large = F["check"]()
    assert small == {
        "equal endpoints": 1144, "ordered": 28458, "opening reports": 2,
        "launcher reports": 18, "steps": 492,
    }
    assert large == {
        "collector": 6, "returns": 608, "steps": 13336, "launches": 474,
        "complete": 66, "fresh": 162, "older": 6, "reports": 237,
        "gaps": 396, "changed ratios": 106, "groups": 14, "different gaps": 8,
    }
