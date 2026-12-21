"""Independent charge tests and a change of the mixing operation."""

import numpy as np
import pytest

from ..unison import observer
from ..unison_aperture.watch import law as mixed
from . import law, local, read


def test_only_transmission_and_reflection_keep_the_two_rows_orthogonal():
    values = np.sqrt([0.3, 0.2])
    swap = np.eye(2)[::-1]
    even = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    T = np.stack([np.eye(2), swap, even, even @ swap])
    selected = law.route(T)
    np.testing.assert_array_equal(selected, [np.eye(2), swap, np.eye(2), np.eye(2)])
    for matrix in selected:
        a, b = matrix @ np.diag(values)
        assert np.vdot(a, b) == 0
    a, b = even @ np.diag(values)
    assert abs(np.vdot(a, b)) > 0.04
    with pytest.raises(ValueError):
        law.trial("loom", 1, 63192, "aligned")


def test_voltage_only():
    # Build detector readings by selecting endpoint momenta, not by using
    # either inverse or the solver for the two pressure beams.
    for mass in (0.25, 0.43, 0.67):

        def volts(a, b):
            speed = (a + b) / (np.hypot(mass, a) + np.hypot(mass, b))
            return np.round([b - a + speed / 2, b - a - speed / 2], 6)

        for sign in (-1, 1):
            assert read.launch(sign * volts(0, 0.33)).admits(mass)
            for reflect in (-1, 1):
                u = sign * volts(0.17, 0.28)
                v = reflect * sign * volts(0.28, 0.65)
                m, e, p = read.electrical(u, v)
                assert m.admits(mass)
                assert e.admits(np.hypot(mass, 0.65))
                assert p.admits(0.65 * reflect * sign)

    assert read.launch([1, 1]) is None
    assert read.electrical([0.31, 0.2], [0.4, 0.29]) is None
    assert read.electrical([0.31, 0.2], [-0.4, -0.29]) is None


@pytest.mark.parametrize("hand", ["spindle", "loom"])
def test_weighing_at_one_home(hand):
    target = np.sqrt(3) / 4 if hand == "spindle" else 0.5
    source = law.trial(hand, 1, 63192, "axial")
    readings = []
    for h in (0, 79):
        info, tape = observer.delivered(*source, who=h, corner_bundle=True)[:2]
        row = read.read(info, tape, hand, "axial")[0]
        readings.append(row)
        counts = row["counts"]
        assert counts["span"] == counts["guide"] > 250
        assert counts["known"] == counts["overlap"] > 0
        assert counts["match"] == counts["common"] == counts["weighed"] > 0
        assert counts["rate"] == counts["holds"]
        assert counts["distinct"] == counts["joint"] == counts["released"] > 0
        for key in ("launch", "brake", "voltage", "hold", "ratio"):
            lo, hi = row["bounds"][key]
            assert lo <= target <= hi
        if hand == "loom":
            # A stop can leave a residual turn below voltage resolution.
            # Check the delivered interval before testing eligibility.
            bank = tape["lab"][:, 44, -law.WIDTH :]
            port = list(info["neighbors"][44]).index(47)
            (release,) = bank[bank[:, 0] == 1086, 6:-18].reshape(-1, 3, 26)[:, port]
            np.testing.assert_array_equal(
                release[[1, 2, 8, 9, 10, 14, 15]],
                [local.U, -338679, 169254, 0, local.U, -551899, -213220],
            )
            if release[0] == local.U:
                assert counts["complete"] == counts["issue"] == 1
                assert row["example"]["edge"] == [44, 47]
                assert row["example"]["to"] == 45
            else:
                assert release[0] == 2 * local.U
                assert counts.get("issue", 0) == counts.get("complete", 0) == 0
                assert row["example"] is None
    assert readings[0] == readings[1]


def test_loom_crossing_and_clock_at_level_two():
    # Keep an unconditional positive forecast on the published crossing.
    source = law.trial("loom", 2, 100193, "axial")
    readings = []
    for h in (0, 319):
        info, tape = observer.delivered(*source, who=h, corner_bundle=True)[:2]
        row = read.read(info, tape, "loom", "axial")[0]
        readings.append(row)
        assert row["counts"]["complete"] == row["counts"]["issue"] == 3
        hit = row["example"]
        assert (hit["origin"], hit["mark"], hit["q"]) == ([217, 219], 1161, -1)
        assert hit["edge"] == [219, 217] and hit["to"] == 230
        assert hit["valid"] and hit["clock"]
        assert hit["fraction"][0] <= hit["actual"] <= hit["fraction"][1]
        assert hit["predicted"][0] <= hit["observed"] <= hit["predicted"][1]
        assert hit["actual"] == pytest.approx(0.244616, abs=5e-7)
        assert hit["observed"] == pytest.approx(0.846490, abs=5e-7)
    assert readings[0] == readings[1]


@pytest.mark.parametrize("hand", ["spindle", "loom"])
def test_aperture_control(hand):
    sample = mixed.trial(hand, 1, 63192, "axial")
    info, tape = observer.delivered(*sample, who=0, corner_bundle=True)[:2]
    control = read.read(info, tape, hand, "axial")[0]
    c = control["counts"]
    assert c["rate"] == 0 < c["holds"]
    assert c["guide"] == 0 < c["span"]
    assert c["overlap"] == 0 < c["known"]
    if hand == "spindle":
        # The one whole launch is unresolved. A missing weight cannot
        # count as evidence against the held phase.
        assert c["released"] == 1 and c.get("weighed", 0) == 0
        assert "launch" not in control["bounds"]
    else:
        assert c["recovered"] == 0 < c["weighed"]


def test_only_the_opening_drive_enters_the_forecast():
    sample = law.trial("spindle", 1, 63192, "axial")
    info, tape = observer.delivered(*sample, who=0, corner_bundle=True)[:2]
    h = 20
    own = tape["lab"][:, h].copy()
    higher = np.array(info["neighbors"][h]) > h
    port = list(info["neighbors"][h]).index(78)
    before = local.single(own, higher)
    (key,) = [k for k, item in before.items() if k[1] == port and item["mark"] == 1062]
    row = before[key]
    assert row["match"] and row["q"] == -1
    s = int(np.flatnonzero(own[:, -law.WIDTH] == row["mark"])[0])
    release = own[s + 1, -law.WIDTH + 6 : -18].reshape(3, 26)[port]
    volts = release[14:16] / local.U
    assert read.agree(read.launch(volts), read.Band(*row["rate"]))
    if release[0] == local.U:
        assert row["agrees"] and row["weighed"] is not None
    else:
        assert release[0] == 2 * local.U
        assert not row["agrees"] and row["weighed"] is None
    # Hide the controller, fine timer, analyzers, fringes and second meter.
    masked = own[: s + 2].copy()
    bank = masked[:, -law.WIDTH :]
    bank[:, -18:] = 0
    arm = bank[:, 6:-18].reshape(len(bank), 3, 26)
    arm[:, :, [1, 4, 5, 6, 7, 16]] = 0
    arm[:, :, 17:] = 0
    # Change every input on the next row except its mark and opening drive.
    opening = int(arm[s + 1, port, 14])
    arm[s + 1] = 0
    arm[s + 1, port, 14] = opening
    altered = local.single(masked, higher)[key]
    assert altered["predicted"] == row["predicted"]
    assert not altered["match"] and altered["weighed"] is None
    # Without a resolved stationary drive the hold is ambiguous.
    arm[s, port, 14:16] = 0
    assert key not in local.single(masked, higher)


def test_rest_voltage_and_distance():
    for charge in (-1, 1):
        for v in (0.12, 0.25, 0.6):
            mass = 0.43
            opening = 2 * mass * v / (1 - v * v) + v / 2
            sign = 1 if charge > 0 else -1
            expected = opening - v
            for polarity in (1, -1):
                share = 0.05 if polarity * sign > 0 else 0.95
                got = local.predict(read.Band(mass), polarity, share, sign * opening)
                assert got.admits(sign * expected) and got.width() < 1e-4
                assert (
                    local.predict(read.Band(mass), polarity, 1 - share, sign * opening)
                    is None
                )
