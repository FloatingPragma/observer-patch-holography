"""Controls, finite bands and the first moment of the two-port experiment."""

import json
import math

import numpy as np
from flint import acb, arb, ctx

from . import two_port as t


def test_registered_experiment():
    saved = json.loads(t.OUT.read_bytes())
    assert json.loads(json.dumps(t.run())) == saved
    for row in saved["runs"]:
        l, r, s = row["bd"], row["hj"], row["sign"]
        x, tail, gates = t.flight(l, r, s)
        y = t.predict(l, r, s)
        assert abs(tail) < 1e-20
        # Match the full joint signal including the unnormalized coherence.
        np.testing.assert_allclose(
            x[:, :, None] * x[:, None, :].conj(),
            y[:, :, None] * y[:, None, :].conj(),
            atol=1e-13,
            rtol=0,
        )
        for n in t.AT:
            for axis in "XYZ":
                pupil = t.sky.PAULI["XYZ".index(axis)]
                before = y[n - 1]
                expect = np.vdot(before, pupil @ before).real
                u, v = t.observe(gates, x[n - 1], axis)
                assert abs((u - v) - expect) < 1e-13


def enclosure(d):
    """Complex balls, independent closed exponential for the active outer pair."""
    delta = -arb(2) * d / 27
    g = arb.pi() / 4
    i = acb(0, 1)
    r, b = (1 - i) / 2, (1 + i) / 2
    w = (g**2 + (delta / 2) ** 2).sqrt()
    assert 0 < w < arb.pi() / 2
    phase = (-i * (g + delta / 2)).exp()
    y = phase * (w.cos() + i * (delta / 2) * w.sin() / w)
    u = phase * i * g * w.sin() / w
    z = phase * (w.cos() - i * (delta / 2) * w.sin() / w)
    far = (-i * delta).exp()
    ans = [r]
    a, c = b, 0
    for _ in range(1, t.STOP):
        a, c = y * a + u * c, u * a + z * c
        ans.append(b * a)
        a, c = r * a, far * c
    return ans


def test_held_numbers_and_tail():
    with ctx.workprec(432):
        ref = enclosure(0)
        for d, p, mean in (
            (0, "0", "0"),
            (1, ".02502076", "12.721733"),
            (-1, ".02300573", "11.804302"),
            (2, ".06429758", "10.077356"),
        ):
            side = enclosure(d)
            masses = [(abs(x - y) / 2) ** 2 for x, y in zip(ref, side, strict=True)]
            all_hits = [
                (abs(x) ** 2 + abs(y) ** 2) / 2 for x, y in zip(ref, side, strict=True)
            ]
            weight = sum(masses)
            moment = sum(j * h for j, h in enumerate(masses, 1))
            # The trace telescope gives total mass 1 and total mean 3.
            left = 1 - sum(all_hits)
            rest = 3 - sum(j * h for j, h in enumerate(all_hits, 1))
            assert abs(left) < arb("1e-20") and abs(rest) < arb("1e-18")
            assert abs(weight - arb(p)) + left < arb("1e-8")
            if d:
                assert abs(moment / weight - arb(mean)) + (
                    rest + 13 * left
                ) / weight < arb("1e-6")
            assert sum((j - 3) ** 2 * h for j, h in enumerate(all_hits, 1)) < 11
            if d == 2:
                x = -(ref[3].conjugate() * side[3]).imag
                assert arb("-.056660") < x < arb("-.056658")


def test_joint_bands_and_controls():
    # A bin includes its own failures in the denominator. A mean is a
    # separate statistic, never the sum of 256 one-bin error bounds.
    N = t.TRIALS
    band = 0.0036
    tol = 0.03
    bins = 0

    def check(seen, law):
        nonlocal bins
        assert np.max(abs(np.asarray(seen) / N - law)) < band
        bins += np.size(seen)

    doc = json.loads(t.OUT.read_bytes())
    for row in doc["runs"]:
        l, r, s = row["bd"], row["hj"], row["sign"]
        y = t.predict(l, r, s)
        p = abs(y) ** 2
        k = np.zeros_like(p)
        for n, a, c in row["stops"]:
            k[n - 1] = a, c
        assert k.sum() + row["late"] == N
        check(k, p)
        check(k.sum(0), p.sum(0))
        check(row["late"], 1 - p.sum())
        moments = (np.arange(1, t.STOP + 1) - 3) @ (k / N - p)
        assert max(abs(moments)) < tol and abs(moments.sum()) < tol
        for n, axis, hi, lo, other in row["analysers"]:
            v = y[n - 1]
            mass = p[n - 1].sum()
            signed = np.vdot(v, t.sky.PAULI["XYZ".index(axis)] @ v).real
            assert hi + lo + other == N
            check(
                [hi, lo, other],
                np.array([(mass + signed) / 2, (mass - signed) / 2, 1 - mass]),
            )
    for d, *k in doc["arm_record"]:
        p = t.mark_arm(0, d, 1)
        mixed = abs(t.predict(0, d)) ** 2
        np.testing.assert_allclose(p.sum(1), mixed.sum(1), atol=1e-14, rtol=0)
        np.testing.assert_allclose(p[1:, 0], p[1:, 1], atol=1e-14, rtol=0)
        check(k, np.array([0, 0.5, 0.25, 0.25, 0]))
    for start, stop, stay, go in doc["local_calibration"]:
        assert start - stop == 4 and stay + go == N
        g = math.pi / 4
        w = math.hypot(g, (stop**2 - start**2) / 216)
        flip = (g * math.sin(w) / w) ** 2
        check([stay, go], np.array([1 - flip, flip]))
    # Include cumulative rounding and numerical error at the stated scales.
    assert bins < 3300 and 2 * bins * math.exp(-2 * N * (band - 1e-10) ** 2) < 2e-8
    h = tol - 1e-7
    assert 36 * math.exp(-N * h * h / (2 * (11 + 255 * h / 3))) < 1e-12
