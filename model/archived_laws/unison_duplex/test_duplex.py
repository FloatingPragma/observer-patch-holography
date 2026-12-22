"""Adversarial detector checks, replay and a separate matrix calculation."""

import numpy as np
import pytest
from ..unison import observer
from ..chime import memory
from ..unison_loom.circuit_work.release import compare
from ..unison_loom.connection import Mesh, H, Y
from . import law, read
from .radial import radial
from .reunion import durations


def release(hand, arm):
    original = law.trial(hand, 1, 63192, arm)
    reverse = law.trial(hand, 1, 63192, arm, reverse=True)
    compare(original, reverse, hands=True)
    a = observer.delivered(*original, who=0, corner_bundle=True)
    b = observer.delivered(*reverse, who=79, corner_bundle=True)
    result = read.read(*a[:2], hand, arm)[0]
    assert result == read.read(*b[:2], hand, arm)[0]
    return a[0], a[1], result


@pytest.mark.parametrize("hand,period", [("spindle", 3), ("loom", 2)])
def test_two_deliveries_moving_and_held(hand, period):
    info, tape, m = release(hand, "ordinary")
    assert m["pulses"] == 25 and m["mixed"] > 10
    assert m["minimum"] > 0 and m["shared"] > 0 and m["rejected"] > 0
    assert m["loops"] > 0 and m["hops"] == m["observed"]["moved"]
    assert m["observed"]["lengths"] == [period]
    assert m["observed"]["returns"] == m["cycles"] > 0
    assert (m["shared_wrong"] > 0) == (hand == "spindle")
    assert m["meter"]["rank"] == 2
    visits = m["reunion"]["same"]
    assert visits["roundtrips"] > 0
    if hand == "spindle":
        example = visits["example"]
        assert example["home"] == 51 and example["origin"] == example["reference"] == 50
        assert example["marks"] == [1091, 1097, 1123, 1133]
        assert (example["elapsed"], example["carried"], example["range"]) == (5, 3, 1)
    else:
        assert visits["unique"] == visits["excludes"] == 0
    assert np.all(np.linalg.eigvalsh(m["meter"]["cov"]) > 0)
    # Replace the noisy bank by calibrated comparators, then remove
    # the return current from those comparators alone. Both columns
    # should be recoverable even though the waves overlap.
    near = np.asarray(info["neighbors"])
    i, k = np.where(np.arange(len(near))[:, None] < near)
    ports = memory.chart(info)[2][i, k]
    panel = tape["lab"][:, :, -25:]
    electric = panel[:, i, k + 15] * 1.0e-6
    kick = panel[:, i, k + 12] * 1.0e-6
    gradient = np.cumsum(np.where(abs(kick) > 0.8, np.sign(kick), 0.0) - kick, axis=0)
    for scale in [0.0, 1.0]:
        close = tape["close"].copy()
        close[:, ports] = electric + scale * gradient
        x = read.read(info, dict(tape, close=close), hand, "ordinary")[0]
        assert x["meter"]["beta"] == pytest.approx([1.0, 1.0 - scale], abs=0.0001)
    _, _, held = release(hand, "held")
    assert held["meter"]["rank"] == 1
    assert held["hops"] == held["reached"] == 0
    assert held["observed"]["lengths"] == [period]
    assert held["cycles"] == held["pulses"] * (held["rows"] // period)
    # A digital alteration to any one bank must not pass as a valid report.
    for column, reason in [
        (-21, "aggregate phase"),
        (-19, "reciprocity"),
        (-9, "central"),
        (-22, "charge"),
        (-7, "initial reading"),
    ]:
        lab = tape["lab"].copy()
        lab[-1, 0, column] += 10000
        with pytest.raises(ArithmeticError, match=reason):
            read.read(info, dict(tape, lab=lab), hand, "ordinary")


@pytest.mark.parametrize("hand,peak", [("spindle", 3 / 32), ("loom", 1 / 6)])
def test_isolated_cost(hand, peak):
    info, tape, m = release(hand, "single")
    assert m["work"]["tested"] == m["cycles"] > 0
    assert m["work"]["bursts"] > 0 and m["work"]["minimum_burst"] > 0
    assert abs(m["radial"]["peak"] - peak) <= m["radial"]["peak_error"]
    with pytest.raises(ArithmeticError, match="launch mismatch"):
        read.read(info, tape, hand, "ordinary")


def test_empty_and_incomplete_surveys():
    for seed, rows in ((61191, 0), (60191, 5)):
        sample = law.trial("spindle", 0, seed, "single")
        packet = observer.delivered(*sample, who=0, corner_bundle=True)
        assert read.read(*packet[:2], "spindle", "single")[0] == dict(rows=rows)


def test_phase_winding_and_clock_rejection():
    assert durations(-1j, 3, -1j, 5) == ([3], True)
    assert durations(-1j, 3, -1j, 15) == ([3, 15], False)
    assert durations(1.0, 2, 1.0, 5) == ([0, 2, 4], False)
    # A reversed quarter turn does not recover the travelling interval.
    assert durations(-1j, 3, 1j, 5) == ([], False)
    # A test of continuous advance cannot select the winding branch.
    assert durations(-1j, 3, -1j, 7) == ([3], False)


def test_current_alone_and_a_silent_common_offset():
    # A synthetic triangle of simultaneous launches plus a vacant reference.
    near = np.array([[j for j in range(4) if j != h] for h in range(4)])
    rev = np.array(
        [[list(near[j]).index(h) for j in row] for h, row in enumerate(near)]
    )
    start = np.array([1.0, -1.0, 1.0, 0.0])
    r = np.array([0.0, 0.25, 0.25, 0.0])[:, None] * abs(start)
    grad = r[:, :, None] - r[:, near]
    kick = -np.diff(grad, axis=0)
    # The three internal currents cancel exactly. The vacancy fixes the offset.
    result, opened, _, _ = radial(start, kick, near, rev)
    assert result["returns"] == 3 and result["lengths"] == [3]
    assert opened[1].tolist() == [True, True, True, False]
    with pytest.raises(ArithmeticError, match="vacancy"):
        radial(np.ones(4), np.zeros_like(kick), near, rev)
    for value, reason in [(0.75, "ambiguous transfer"), (0.02, "other paths")]:
        bad = kick.copy()
        bad[1, 0, 0] = value
        bad[1, 1, 0] = -value
        with pytest.raises(ArithmeticError, match=reason):
            radial(start, bad, near, rev)


def test_mutual_ties():
    near = np.array([[j for j in range(4) if j != h] for h in range(4)])
    rev = np.array(
        [[list(near[j]).index(h) for j in row] for h, row in enumerate(near)]
    )
    present = np.array([True, True, False, False])
    gain = np.array(
        [
            [0, 600000, 600000],
            [0, 600000, 500000],
            [-600000, -600000, 0],
            [-600000, -500000, 0],
        ]
    )
    assert not read.offers(near, rev, gain, present, present, False)[0].any()
    gain[1, 1] += 1
    gain[2, 1] -= 1
    assert np.argwhere(
        read.offers(near, rev, gain, present, present, False)[0]
    ).tolist() == [[1, 1]]


def test_gradient_drops_out_of_every_loop(monkeypatch):
    # Calculation on the law. Evolve another mesh with the same ternary transfers
    # and center moves but no currents from the spreading and returning waves.
    saved = {}
    move = law.Gate.move
    step = Mesh.step

    def capture(self, u, flux, bare):
        result = move(self, u, flux, bare)
        spoke = (abs(self.echo[self.near, self.back]) ** 2) / 3
        assert np.max(abs(spoke - spoke[:, :1])) < 1.0e-10
        scalar = spoke[:, 0]
        saved["delta"] = scalar[self.i] - scalar[self.j]
        kick = self.kick[self.i, self.a]
        saved["flux"] = flux + np.where(abs(kick) > 5.0 / 6, np.sign(kick), 0.0)
        return result

    def check(self, u, e, flux, gradient=None):
        x, y = step(self, u, e, flux, gradient)
        a, b = step(self, saved.get("u", u), saved.get("e", e), saved["flux"])
        saved["u"], saved["e"] = a, b
        phase = saved.get("phase", 0.0) - H * saved["delta"]
        saved["phase"] = phase
        assert np.max(abs(y - b + saved["delta"][:, None, None] * Y)) < 1.0e-8
        rot = np.exp(phase[:, None] * np.diag(Y))
        assert np.max(abs(x - a * rot[:, None, :])) < 1.0e-8
        assert np.max(abs(self.loops(x) - self.loops(a))) < 1.0e-8
        return x, y

    monkeypatch.setattr(law.Gate, "move", capture)
    monkeypatch.setattr(Mesh, "step", check)
    sample = law.trial("spindle", 1, 63192, "ordinary")
    assert sample[0]["passes"] > 10 and np.max(abs(saved["phase"])) > 0.1
