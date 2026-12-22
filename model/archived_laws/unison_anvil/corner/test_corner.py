"""What the two-bend calibration identifies, and which rivals survive."""

import math
from itertools import product

import numpy as np
import pytest

from ...unison import observer
from ...unison_aperture import law as base
from ...unison_loom.circuit_work.release import compare
from ...unison_return_field.replay import two
from ..interference import law as phase, routes
from . import atlas, contact, fit, law, local, reader, summary
from .assess import score
from .forecast import predict


def matrix(q):
    a, b, c, d = q
    return (
        a * phase.I - 1j * np.einsum("i,ijk->jk", [b, c, d], phase.AXES)
    ) / math.hypot(*q)


def test_all_contact_alignments_are_proper():
    for k, l in product(range(3), repeat=2):
        a = law.link(k, l)
        np.testing.assert_array_equal(a, law.link(k, l, True))
        np.testing.assert_array_equal(a @ law.link(l, k), np.eye(3))
        assert np.linalg.det(a) == 1
        assert a[k, l] == -1


def test_two_letter_competitor_and_minimum():
    assert local.minimum() == (48, [2, 8, 29, 43, 48])
    # Compare one more gate from *every* possible memory state,
    # including a return to the last home instead of a through flight.
    for first, parity in product(range(3), range(2)):
        for letters in routes.ALL:
            q = local.output(letters, first, parity)
            rotor = matrix(q)
            # Reconstruct the outgoing basis by rotating each Pauli operator.
            axes = []
            for j in (0, 1, 2):
                v = [0, 0, 0]
                v[j] = 1
                _, *col = local.output((0, *v), first, parity)
                pauli = np.einsum("i,ijk->jk", col, phase.AXES)
                R = rotor @ pauli @ rotor.conj().T
                axes.append(np.einsum("ijk,kj->i", phase.AXES, R).real / 2)
            axes = np.rint(axes).astype(int)
            for back, side in product(range(2), repeat=2):
                incoming = axes if not back else [-axes[0], axes[2], axes[1]]
                gate = phase.lift(incoming[0], incoming[1 + side], True)
                nxt = local.step(letters, side, back)
                assert nxt in routes.ALL
                expected = gate @ rotor
                actual = matrix(local.output(nxt, first, parity ^ back))
                np.testing.assert_allclose(actual, expected, atol=2e-15, rtol=0)


def test_signs_and_uncertainty():
    unit = fit.Band
    allowed = {k: [unit(int(k[0] != k[1]))] for k in fit.CELLS}
    turns = [(i, j) for i in range(3) for j in range(3) if i != j]
    for bends in product(turns, repeat=3):
        F = np.eye(3, dtype=int)
        word = phase.I
        for n, (x, y) in enumerate(bends):
            if n:
                F = F @ law.link(bends[n - 1][1], x)
            word = phase.lift(-F[:, x], F[:, y], True) @ word
            if n:
                value = word[0, 0].real
                result, _ = predict(bends[: n + 1], allowed, 1e-12)
                assert any(v.admits(value) for v in result)
                assert fit.reversal(result) == (value < -0.25)
    assert fit.reversal([unit(-0.25)]) is None
    assert fit.reversal([unit(-1), unit(1)]) is None
    assert fit.reversal(fit.three([unit(0)], [unit(0)], 0.2)) is None
    assert not fit.common([unit(-1, -0.1), unit(0.1, 1)], [unit(-0.01, 0.01)])


def test_unconstrained_twist_and_tight_extremes():
    # Keep both adjacent dots fixed and range the remaining twist.
    v = np.array([0.0, 0.0, 1.0])
    for d, e in product((-0.95, -0.1, 0.15, 0.7, 0.999), repeat=2):
        bounds = fit.hull(fit.three([fit.Band(d)], [fit.Band(e)], 1.0e-13))
        u = np.array([math.sqrt(1 - d * d), 0.0, d])
        attained = []
        for t in np.arange(16) * math.pi / 8:
            w = np.array([math.cos(t), math.sin(t), 0.0]) * math.sqrt(1 - e * e) + v * e
            word = phase.I
            for z in (u, v, w):
                word = (
                    (phase.I - 1j * np.einsum("i,ijk->jk", z, phase.AXES))
                    @ word
                    / math.sqrt(2)
                )
            value = word[0, 0].real
            assert bounds.admits(value)
            attained.append(value)
        assert abs(min(attained) - bounds.l) < 1e-11
        assert abs(max(attained) - bounds.h) < 1e-11


def test_two_power_assignments_and_false_visibility():
    V = reader.U
    for q in routes.ALL:
        for f, g in [(1.2, 0.3), (0.25, 0.75)]:
            edge = np.zeros(26, dtype=int)
            edge[11] = round((f + g) * V)
            edge[16] = round((f - g) * V)
            z = matrix(q)[0, 0]
            ratio = 2 * f * z / (f + g + (f - g) * abs(z) ** 2)
            ref = np.exp(0.9j)
            test = ref * ratio
            taps = np.rint(
                V * np.array([ref.real, ref.imag, test.real, test.imag])
            ).astype(int)
            assert any(r.admits(z.real) for r in reader.scalar(edge, taps))
    with pytest.raises(ArithmeticError, match="reference"):
        reader.response([V // 2, 0, V, 0])
    with pytest.raises(ArithmeticError, match="test"):
        reader.response([V, 0, V + 1, 0])


def test_fitting_rejects_missing_or_incompatible_evidence():
    pairs = [
        (k, 0.001, [fit.Band(0.125 if k[0] == k[1] else 0.875)]) for k in fit.CELLS
    ]
    values, _ = fit.learn(pairs)
    assert values["00"][0].admits(0.75)
    assert values["01"][0].admits(-0.75)
    with pytest.raises(ArithmeticError, match="no common"):
        fit.learn(pairs + [("00", 0.001, [fit.Band(0.5)])])
    with pytest.raises(ArithmeticError, match="incomplete"):
        fit.learn(pairs[1:])


@pytest.mark.parametrize("arm", ["native", "blind"])
def test_short_delivery_clock_and_steering(arm):
    args = ("loom", 1, 127192, arm)
    actual = law.trial(*args)
    alt = base.trial(*args, apparatus=local.Local)
    compare(actual, alt, hands=True)
    assert two(actual) == two(alt)
    info, tape = observer.delivered(*actual, who=0, corner_bundle=True)[:2]
    near = info["neighbors"]
    assert atlas.circuits(near) == dict(five=12, six=30)
    # Exact settings for this instrumentation test, not the measured calibration.
    dots = {k: [fit.Band(int(k[0] != k[1]))] for k in fit.CELLS}
    row, _ = score(info, tape, "loom", arm, dots=dots)
    assert row["echo"]["sync"] == 79
    c = row["counts"]
    assert c["complete"] == c["eligible"] == 3
    assert c["vs_ordinary_won" if arm == "native" else "vs_ordinary_lost"] == 1
    assert c["pairs_learned"] == 4
    recount = summary.counts_for(row["events"])
    assert recount["complete"] == 3
    flight = next(e["flight"] for e in row["events"] if e.get("flight"))
    flight["observed"][0] = [-10, -5]
    assert summary.counts_for(row["events"])["complete"] == 2
    lab = tape["lab"].copy()
    marks = reader.unpack(info, tape, "loom")[0][:, :, 0]
    # A smaller, spurious stamp leaves the maximum unchanged.
    for column in (atlas.OPEN, atlas.OTHER, atlas.FROM_ZERO, 4 + near[1][0]):
        stamps = lab[:, 1, column]
        [event] = np.flatnonzero(stamps)
        other = (event + 1) % len(stamps)
        stamps[other] = stamps[event] - 1
        with pytest.raises(ArithmeticError, match="duplicate stamp"):
            atlas.clocks(near, lab, marks)
        stamps[other] = -1
        with pytest.raises(ArithmeticError, match="negative stamp"):
            atlas.clocks(near, lab, marks)
        stamps[other] = 0
    lab[:, 1, atlas.OPEN] = 0
    with pytest.raises(ArithmeticError, match="missing opening"):
        atlas.clocks(near, lab, marks)
    lab[:, 1, atlas.OPEN] = tape["lab"][:, 1, atlas.OPEN]
    lab[:, 1, atlas.FROM_ZERO] = 0
    with pytest.raises(ArithmeticError, match="zero challenge"):
        atlas.clocks(near, lab, marks)


def test_separate_opposite_axis_constraint():
    B = fit.Band
    # Observing each of the two transverse choices beside a single
    # contact constrains the normal without any other guide.
    rows = [("01", [B(0.99, 1)]), ("10", [B(0.99, 1)])]
    allowed, det = contact.check(rows)
    assert allowed and det.h < -0.96 and det.admits(-1)
    allowed, det = contact.check([("00", [B(0.99, 1)]), ("11", [B(0.99, 1)])])
    assert not allowed and det.l > 0.96
    # Even though both choices overlap, the unit-circle test can fail.
    assert not contact.check([("00", [B(0.2)]), ("01", [B(0.3)])])[0]
    # An ambiguity between assignments cannot be filled with a convex hull.
    assert not contact.check([("10", [B(-1), B(1)]), ("01", [B(0)])])[0]
    rows = [dict(path=[[41, 8], [6, 14]], bends=[(1, 0), (0, 2)], eps=0, tap=[[0, 0]])]
    assert contact.observations(rows)[6, 41][0][0] == "10"


def test_recount_rejects_repeated_run_or_changed_training():
    unit = dict(training={}, cases={"k": {}})
    with pytest.raises(ArithmeticError, match="duplicated"):
        summary.summarize([unit, unit])
    with pytest.raises(ArithmeticError, match="calibration changed"):
        summary.summarize([unit, dict(unit, training={"d": 0})])
