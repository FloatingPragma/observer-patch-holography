"""An independent gain check, timing controls and two deliveries of one repair."""

import numpy as np
import pytest
from ..unison import observer
from ..unison_loom.circuit_work.release import compare
from . import law, gate, read
from .node import Band
from .forecast import METER, reserve
from .clocks import carried
from .predict import CAL
from .hour import turns, weigh
from ..unison_opposed.wave import align
from ..unison_tally.meters import OPEN, OTHER


def release(name, arm):
    first = law.trial(name, 1, 63192, arm)
    second = law.trial(name, 1, 63192, arm, reverse=True)
    compare(first, second, hands=True)
    a = observer.delivered(*first, who=0, corner_bundle=True)
    b = observer.delivered(*second, who=79, corner_bundle=True)
    result = read.read(*a[:2], name, arm)[0]
    assert result == read.read(*b[:2], name, arm)[0]
    return a[0], a[1], result


@pytest.mark.parametrize(
    "hand,standing,sign",
    [("spindle", 0.375, 1), ("loom", 0.5, 1), ("spindle", 0.375, -1)],
)
def test_two_weighings(hand, standing, sign):
    arm = "charged" if sign > 0 else "reverse"
    info, tape, r = release(hand, arm)
    assert r["Wup"] > 0 and r["Wdown"] > 0 and r["charge"] == [sign]
    assert r["reached"] >= 10
    for key in ["junction", "whole"]:
        assert Band(*r[key]["weight"]).admits(standing)
    if sign > 0:
        assert r["junction"]["example"][0]["mass"] == pytest.approx(
            CAL[hand].values(), abs=1.0e-10
        )
        value = r["whole"]["example"]["mass"]
        assert METER[hand].l <= value[0] and value[1] <= METER[hand].h
    assert r["test"]["counts"]["predicted"] >= 15
    output = r["future"]["counts"]
    assert output["took"] and output["gave"] and output["positive"] >= 10
    assert output["reject"] == output["predicted"]
    assert r["clock"]["plain_time_misses"] > 0
    assert r["clock"]["plain_phase_misses"] > 0
    assert r["clock"]["phase_only"] > 0
    # Reweigh after erasing all meters except whole marks, balances and voltages.
    lab = tape["lab"].copy()
    lab[:, :, -23:-12] = 0
    lab[:, :, -6:] = 0
    n = lab.shape[1]
    near, _, _, _ = align(info, lab, law.WIDTH)
    marks = lab[:, :, -law.WIDTH]
    unit = lab[:, :, OTHER].max(0) - lab[:, :, OPEN].max(0)
    i, k = np.where(np.arange(n)[:, None] < near)
    y = lab[:, :, -24] * 1.0e-6
    g = lab[:, i, k - 12] * 1.0e-6
    h = lab[:, i, k - 9] * 1.0e-6
    reduced = weigh(list(turns(near, marks, unit, y, g, h, i, near[i, k])), marks)
    assert reduced == r["whole"]
    for column, reason in [
        (-19, "opening"),
        (-24, "compact"),
        (-20, "pilot|tone"),
        (-12, "orientation"),
        (-23, "ledger"),
    ]:
        lab = tape["lab"].copy()
        lab[-1, 0, column] += 500000
        with pytest.raises(ArithmeticError, match=reason):
            read.read(info, dict(tape, lab=lab), hand, arm)


@pytest.mark.parametrize("arm", ["left", "right"])
def test_free_return(arm):
    _, _, r = release("spindle", arm)
    f = r["free"]
    assert r["charge"] == [0]
    assert f["tested"] == f["exclude_rest"] == 35
    assert Band(*f["speed"]).admits(0.8)
    assert Band(*f["phase"]).admits(0.225)
    assert f["reunion"]["elapsed"] == 25
    assert f["reunion"]["separation_at_least"] > 0


@pytest.mark.parametrize("arm", ["second", "opposite"])
def test_second_launch(arm):
    _, _, r = release("spindle", arm)
    assert Band(*r["free"]["speed"]).admits(0.6)
    assert Band(*r["free"]["phase"]).admits(0.3)
    assert r["energy"] == pytest.approx([0.46875, 0.46875], abs=4.0e-6)
    assert r["free"]["exclude_rest"] == 35


def test_silent_controls():
    _, _, r = release("loom", "right")
    assert r["free"]["exclude_rest"] == 0 and r["charge"] == [-1, 0, 1]
    assert Band(*r["free"]["phase"]).admits(0.5)
    _, _, r = release("spindle", "rest")
    assert Band(*r["free"]["phase"]).admits(0.375)
    assert r["free"]["speed"][0] == 0
    for seed, rows in ((61191, 0), (60191, 5)):
        sample = law.trial("spindle", 0, seed, "charged")
        a = observer.delivered(*sample, who=0, corner_bundle=True)
        assert read.read(*a[:2], "spindle", "charged")[0] == dict(rows=rows)


def test_gain_from_both_arms():
    counts = set()
    for a, b in [(0.2, 0.2), (0.01, 0.5), (0.7, 0.3), (0.4, 0.1)]:
        for q in (-1, 0, 1):
            for y in (0.1, 0.5, 0.75):
                for v in (-5.0, -1.0, -0.01, 0.0, 0.1, 2.0):
                    args = a, b, y, v, q, 1.0
                    r = gate.first(*args)
                    gate.audit(*args, r)
                    kind, t, x, f, h = r
                    counts.add(kind)
                    assert f * h == pytest.approx(a * b)
                    assert (f + h) - (a + b) == pytest.approx(
                        (v * v - (v - q * x) ** 2) / 2, abs=1.0e-10
                    )
                    assert abs(x) < t
                    action = (a + b) * t - (a - b) * x
                    interval = t * t - x * x
                    g = q * (v - q * x / 2)
                    m = Band(2 * np.sqrt(a * b))
                    arc = carried(m, Band(action), Band(g))
                    assert arc.mid() == pytest.approx(np.sqrt(interval), abs=1.0e-10)
                    assert action**2 == pytest.approx(
                        (4 * a * b + g * g * interval / 4) * interval, abs=1.0e-10
                    )
    assert counts == {"turn", "end", "span"}


def test_uncertain_crossing():
    # The upper time to the next home is too long. No extrapolation.
    assert reserve(Band(0.37, 0.38), Band(0.01), Band(0.5), Band(0), Band(1)) is None
    with pytest.raises(ZeroDivisionError):
        Band(0.1) / Band(-0.1, 0.1)
