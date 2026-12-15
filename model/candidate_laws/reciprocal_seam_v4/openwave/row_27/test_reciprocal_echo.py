"""Clock and contamination controls on the same six-holder echo."""

from fractions import Fraction as F
import json

import numpy as np

from . import reciprocal_echo as e


def test_mirrored_echo():
    got = e.report()
    saved = json.loads(e.OUT.read_bytes())
    for m in ("5", "7"):
        row = got["remote_stops"][m]
        base = saved["remote_stops"][m]
        np.testing.assert_allclose(
            row.pop("reference_scaled"), base.pop("reference_scaled"), atol=1, rtol=0
        )
    assert got == saved
    x = e.r.witness()
    out, late = e.response(x, e.ZERO, 5)
    assert F(late) / e.DEN == -F(5, 20736)
    assert out[0, 0] == 0
    assert out[1, 0] == e.DEN / 1584
    assert not np.any(out[:, 1])
    assert F(out[0, 2]) / (3 * e.DEN) == -F(81425, 233570304)
    assert F(out[1, 2]) / (3 * e.DEN) == -F(1037915, 3737124864)


def test_clean_return_on_actual_arms():
    tag = np.diag([0, 1, 0])
    x = e.replace(e.r.witness(), 0, tag)
    for t in range(2, 7):
        x = e.r.step(x, t % 2)
        if t not in (4, 6):
            continue
        # Apply all five erasures, scaled up by 3 per operation.
        z = x
        for j in range(5):
            z = e.replace(z, j, np.eye(3))
        assert z.trace() == 0
        for age in range(1, 9):
            z = e.r.step(z, (t + age) % 2)
            passed = F(e.read(z, 0, tag)) / (243 * e.DEN)
            expected = (
                F(0)
                if t == 4 or age < 6
                else -F(1, 1584) * (F(1, 32) if age < 8 else F(17, 64))
            )
            assert passed == expected


def test_return_phase_and_gain():
    # Test a complex off-diagonal signal, not only the three colour levels.
    h = np.array([1, 1j, 0])
    tag = np.outer(h, h.conj()) / 2
    x = np.kron(np.eye(243), 3 * tag - np.eye(3))
    gains = e.gain()
    assert gains[:8] == [0] * 5 + [F(1, 32)] * 2 + [F(17, 64)]
    for j, gain in enumerate(gains):
        x = e.r.step(x, (1 + j) % 2)
        expected = (3 * tag - np.eye(3)) * float(243 * gain)
        np.testing.assert_array_equal(e.r.marginal(x, [0]), expected)


def test_occupied_relay():
    ref = json.loads(e.OUT.read_bytes())["fresh_relay"]
    p, q = [F(v, e.SCALE) for v in ref["passes_scaled"]]
    a, b = map(F, ref["slopes_from_288"])
    assert (a, b) == (-F(1, 1584), F(5, 20736))
    t = F(1, 400)

    def back(x, y):
        # Sum over all three possible letters read and retransmitted.
        first = [x, (1 - x) / 2, (1 - x) / 2]
        second = [y, (1 - y) / 2, (1 - y) / 2]
        return sum(i * j for i, j in zip(first, second, strict=True))

    assert back(p + t * a, p - t * a) == back(p - t * a, p + t * a)
    assert back(p + t * a, p - t * a) - back(p, p) == F(ref["first_change_at_limit"])
    diff = back(p + t * a, q - t * b) - back(q + t * b, p - t * a)
    assert abs(diff / (2 * t) - F(ref["first_then_late_slope_scaled"], e.SCALE)) < F(
        1, e.SCALE
    )
    assert abs(diff) > F(1, 10**7)
