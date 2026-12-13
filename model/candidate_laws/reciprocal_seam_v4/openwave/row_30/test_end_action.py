"""Interval wall bounds, local readings and independent first-order propagation."""

import json
from math import pi
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from ...runner import check
from . import end_action as m

DOC = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_ends_and_locations():
    check(m.read(), DOC)
    a, b, c, d, neutral = DOC["panels"]
    for first, reverse, lo, hi in [
        (a, c, 0.000485, 0.000486),
        (b, d, 0.00435, 0.00436),
    ]:
        assert lo < first["angle"] < hi
        assert first["zero_pitch_overlap"][0] > 0.44
        for setting in (first, reverse):
            x = np.array(setting["ports"]["sharp"])
            for stop in setting["stops"]:
                np.testing.assert_allclose(stop["sharp"], x, rtol=0, atol=2e-14)
            assert max(abs(setting["marked_count_two"] - x)) > 0.0036
            assert setting["marked_cost"] > 0.99
        assert sum(first["ports"]["sharp"][-2:]) > 0.22
        np.testing.assert_allclose(
            first["ports"]["sharp"], reverse["ports"]["sharp"][::-1], rtol=0, atol=1e-13
        )
    np.testing.assert_allclose(neutral["ports"]["sharp"], 0.1, rtol=0, atol=1e-14)
    assert neutral["angle"] == neutral["interior_gap"] == 0


def test_action_and_local_continuity():
    # Use all input columns and coherences, including both boundaries.
    links = m.waves.wiring(False)
    for row in DOC["panels"]:
        f = row["f"]
        s, ix, _ = m.waves.short.alternating(links, f, m.waves.PATH)
        flip = np.repeat((-1) ** np.arange(5), 2)
        t = np.stack([s.evolve(2, np.eye(10)[j])[ix] for j in ix], axis=1)
        t *= np.exp(2j * (np.mean(s.electric) + pi / 4)) * np.outer(flip, flip)
        parts = m.boundary(0 if f is None else (6 * f + 9) / 216)
        k = m.stiffness(parts, 5)
        identity = np.eye(10)
        # Full finite variational equation, including the two reflected terms.
        np.testing.assert_allclose(t + t.conj().T, 2 * identity - k, rtol=0, atol=4e-14)
        h = (t - t.conj().T) / (2j)
        np.testing.assert_allclose(h @ h, k - k @ k / 4, rtol=0, atol=5e-14)
        for j in range(2, 10, 2):
            proj = identity[j:].T @ identity[j:]
            # All motion into the right block traverses just the cut.
            a, _ = m.neutral.layers(s, ix)
            local = np.outer(identity[j], identity[j])
            diff = t.conj().T @ proj @ t - proj
            cross = t.conj().T @ local @ t - a.conj().T @ local @ a
            np.testing.assert_allclose(h @ diff @ h, h @ cross @ h, rtol=0, atol=5e-14)
        pulse = row["pulse"]
        assert 0 <= pulse["right_yes_before"] <= 1
        assert (
            abs(
                pulse["right_port_before"]
                - pulse["right_yes_before"] * pulse["right_weight_before"]
            )
            < 1e-14
        )
        assert (
            abs(
                pulse["right_port_after"]
                - pulse["weights"][4] * pulse["after"]["yes"][4]
            )
            < 1e-14
        )
        assert (
            abs(
                pulse["right_port_after"]
                - pulse["right_port_before"]
                - pulse["action_to_right"]
            )
            < 1e-14
        )
        assert pulse["action_to_right"] < -0.265 and pulse["charge_arrival"] > 0.2499
        for x, rec in zip(
            (identity[3], t[:, 3]), (pulse["before"], pulse["after"]), strict=True
        ):
            y = t @ x
            energy = (np.linalg.norm(y - x) ** 2 + np.vdot(y, k @ x).real) / 2
            assert abs(energy - sum(rec["density"])) < 1e-14
            np.testing.assert_allclose(
                abs(h @ x) ** 2,
                np.multiply(rec["yes"], pulse["weights"]),
                rtol=0,
                atol=1e-14,
            )
        # Compare the port decoder on a complex trial with nonzero end terms.
        u = np.exp(1j * np.arange(10) ** 2) / np.sqrt(10)
        assert abs(m.infer(parts, m.ports(u)) - np.vdot(u, k @ u)) < 1e-14


def test_all_lengths_from_two_intervals():
    iv = MPIntervalContext()
    iv.dps = 38
    g = iv.pi / 4
    for denom, low, high in [(72, ".00046", ".00050"), (24, ".0041", ".0044")]:
        d = iv.mpf(1) / denom
        w = iv.sqrt(g * g + d * d)
        c, u, v = iv.cos(w), d * iv.sin(w) / w, g * iv.sin(w) / w
        p = v * v
        mu2 = 4 * u * u

        def form(s):
            # s=+1 evaluates the left end, s=-1 the right.
            a = iv.cos(g + s * d) - c
            b = iv.sin(g + s * d) - s * u
            diag = p - 2 * (a * c - s * b * u)
            off = iv.mpc(v * b, -s * v * a)
            rad = iv.sqrt((diag - p) ** 2 + 4 * abs(off) ** 2)
            return diag, off, (diag + p - rad) / 2, (diag + p + rad) / 2

        x, lft, small, _ = form(1)
        y, rgt, neg, large = form(-1)
        assert neg < 0 < small and large > 0
        chi = -neg
        alpha = p / (p + chi)
        assert 0 < alpha < 1
        # Overlap of L with the normalized negative vector of R.
        product = x * p + p * y + 2 * (lft.real * rgt.real + lft.imag * rgt.imag)
        overlap = (large * (x + p) - product) / (large - neg)
        assert small < chi * alpha and overlap < chi * alpha
        bottom = mu2 - chi * (1 - alpha)
        assert 4 * iv.sin(iv.mpf(low) / 2) ** 2 < bottom + small - chi * alpha
        assert bottom < 4 * iv.sin(iv.mpf(high) / 2) ** 2 < mu2
        assert max(x, y, p) < iv.mpf(".6")
        assert max(abs(lft), abs(rgt)) < iv.mpf(".51")
