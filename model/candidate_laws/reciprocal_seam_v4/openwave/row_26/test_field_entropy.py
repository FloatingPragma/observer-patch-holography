"""Clock-domain checks, entropy with overflow, and outward interval bounds."""

import json
from math import factorial, pi

import numpy as np
from flint import arb, ctx
from scipy.integrate import quad

from . import field_entropy as f


def test_clock_transform_and_thermal_spectrum():
    # Fourier integral in the receiver's clock, no polynomial recursion.
    R = 0.25
    for x in (-3.25, -0.05, 0.1, 2.25):
        k, w = np.polynomial.legendre.leggauss(12)
        k = 2.5 + k / 2
        w = w * k**2
        w /= w.sum()

        def raw(s):
            y = R * np.tanh(s / 2)
            return float(w @ np.cos(s * x - k * y)) / (4 * np.cosh(s / 2) ** 4)

        value = quad(raw, -28, 28, epsabs=1e-13, limit=200)[0]
        scale = 2 * pi * abs(x) * (1 + x * x) / (3 * np.sinh(pi * abs(x)))
        assert abs(value / scale - f.packet(np.asarray(x), R, (2, 3))) < 1e-10
        assert (
            abs(
                scale**2 / (4 * pi**2 * f.h2(abs(x)))
                - abs(x) * (1 + x * x) / (6 * pi**2)
            )
            < 1e-13
        )
    # In the analytic strip at imaginary delay pi, integrate both frequencies.
    test = quad(lambda x: x * (1 + x * x) / (6 * pi**2 * np.sinh(pi * x)), 0, 25)[0]
    assert abs(test - 1 / (16 * pi**2)) < 1e-13
    leading = quad(lambda x: 4 * pi * x * f.h2(x), 0, 25)[0]
    assert abs(leading - 8 * pi**2 / 15) < 1e-12


def test_actual_capped_entropy_and_first_variation():
    def probs(n, cap):
        q = n / (1 + n)
        return np.r_[(1 - q) * q ** np.arange(cap), q**cap]

    def entropy(n, cap):
        p = probs(n, cap)
        return -p @ np.log(p)

    for n, cap in [(0.25, 1), (1.4, 7), (80, 1957)]:
        dh = (entropy(n * 1.00001, cap) - entropy(n * 0.99999, cap)) / (2e-5 * n)
        assert abs(dh - f.entropy_weight(n, cap)) < 1e-9
    # Correlation tangent and noncommuting perturbation leave both marginals fixed.
    p = np.kron(probs(1.4, 1), probs(0.25, 1))
    change = np.diag([1.0, -1.0, -1.0, 1.0])
    change[0, 3] = change[3, 0] = 1
    for full in [False, True]:

        def tilted(t):
            q = (
                np.linalg.eigvalsh(np.diag(p) + t * change)
                if full
                else p + t * np.diag(change)
            )
            return -q @ np.log(q)

        assert abs(tilted(1e-6) - tilted(-1e-6)) < 1e-14


def test_independent_bounds():
    with ctx.workprec(100):
        p = arb.pi()
        # x^2(1+x^2) <= 272 exp(x-4) on [4,infinity).
        tail = 20 * p * 272 * (-8 * p).exp() / (1 - (-8 * p).exp()) ** 2 / (2 * p - 1)
        assert tail < arb("0.000001")
        assert 5 / p * f.LOW * (1 + f.LOW**2) < arb("0.00311")
        loss = [arb(0), arb(0)]
        for a, b, m in f.edges():
            x, y = p * a, p * b
            spread = (y - x) ** 2 * (y.sinh() / x.sinh()) ** 2 / (4 * x * x.tanh())
            overflow = (-2 * x * (m - 1)).exp() * (1 + m * (1 + 1 / (2 * x)))
            assert spread + overflow < arb("0.00457")
            upper = 5 * p * b**2 * (1 + b**2) / x.sinh() ** 2
            poly = [arb(1), arb(b) / 2]
            for i in range(1, 19):
                poly.append((2 * b * poly[-1] + i * poly[-2]) / (i + 4))
            for j, ell in enumerate([arb(1) / 8, arb(1) / 4]):
                error = 2 * (10 * ell) ** 20 / factorial(20)
                for d in range(2, 20, 2):
                    error += sum(
                        poly[i]
                        * poly[d - i]
                        * (2 * ell) ** i
                        * (3 * ell) ** (d - i)
                        / (factorial(i) * factorial(d - i))
                        for i in range(d + 1)
                    )
                loss[j] += upper * (b - a) * error
        assert loss[0] < arb("0.03942") and loss[1] < arb("0.16429")


def test_receipt_and_resolution():
    data = json.loads(f.OUT.read_text())
    assert data == f.receipt()
    assert data["bins_per_component"] == 192
    assert data["largest_overflow_threshold"] == 1957
    for ell in (0, 1 / 8, 1 / 4):
        calc = f.detector(ell, order=18)
        record = data["relative_to_leading_ball"][str(ell)]
        for name, value in calc.items():
            assert abs(value / (8 * pi**2 / 15) - record["ratios"][name]) < 1e-9
        assert 0.53 < record["ratios"]["occupied_or_empty"] < 0.57
        assert abs(1 - record["ratios"]["finite"]) < sum(f.bound(ell).values())


def test_joint_tangent_in_purified_thermal_oscillators():
    # Keep coherent cross terms while computing the full two-mode word law.
    # Each observed mode has a partner. Their squeezed vacuum has weight q**n.
    size = 24
    n = np.arange(size)
    means = (0.12, 0.2)
    caps = (3, 4)

    def vacuum(mean):
        q = mean / (1 + mean)
        return np.diag(np.sqrt((1 - q) * q**n))

    base = np.multiply.outer(*(vacuum(mean) for mean in means))

    def step(v, axis, direction):
        shape = [1] * 4
        shape[axis] = size
        scale = np.sqrt(n).reshape(shape)
        if direction == 1:
            return scale * np.roll(v, 1, axis)
        return np.roll(scale * v, -1, axis)

    def create(v, mode):
        # Local inverse Bogoliubov transformation, a†=u b†−v c.
        return sum(
            weight
            * (
                np.sqrt(1 + means[i // 2]) * step(v, i, 1)
                - np.sqrt(means[i // 2]) * step(v, i ^ 1, -1)
            )
            for i, weight in enumerate(mode)
        )

    a = np.array([1, 2, 3, 4]) / np.sqrt(30)
    b = np.array([2, -1, 4, -3]) / np.sqrt(30)
    assert abs(a @ b) < 1e-14
    pair = create(create(base, a), b)
    assert abs(np.sum(pair**2) - 1) < 1e-13

    def law(t):
        full = ((base + t * pair) ** 2 / (1 + t**2)).sum(axis=(1, 3))
        return np.add.reduceat(
            np.add.reduceat(full, np.arange(caps[0] + 1), axis=0),
            np.arange(caps[1] + 1),
            axis=1,
        )

    parts = []
    fisher = 0
    for i, (mean, cap) in enumerate(zip(means, caps, strict=True)):
        dn = (
            2
            * np.sqrt(mean * (mean + 1))
            * (a[2 * i] * b[2 * i + 1] + a[2 * i + 1] * b[2 * i])
        )
        score = np.r_[np.arange(cap) - mean, cap] * dn / (mean * (1 + mean))
        parts.append(score)
        fisher += dn**2 * (1 - (mean / (1 + mean)) ** cap) / (mean * (1 + mean))
    t = 1 / 8
    slope = (law(t) - law(-t)) * (1 + t * t) / (2 * t)
    np.testing.assert_allclose(slope, law(0) * np.add.outer(*parts), atol=1e-14, rtol=0)
    assert abs((slope**2 / law(0)).sum() - fisher) < 1e-13


def test_all_rotated_electric_and_magnetic_components():
    # Two distinct clock bins, same joint measurement. Their amplitudes at
    # positive and negative frequencies use different packet transforms.
    y, w = np.polynomial.legendre.leggauss(18)
    R = 1 / 4
    axes = np.eye(3)
    rot = np.array([[1, 2, 2], [2, 1, -2], [-2, 2, -1]]) / 3
    np.testing.assert_allclose(rot @ rot.T, np.eye(3), atol=1e-14)
    assert np.linalg.det(rot) > 0
    for axis, factor in [(axes[0], 1), (axes[2], 2), (-axes[2], 0)]:
        for rotation in [axes, rot]:
            coeff = []
            for band, d in zip(f.pair.BANDS, [axes[2], axis], strict=True):
                amplitudes = []
                for lo, hi, _ in list(f.edges())[132:134]:
                    x = (lo + hi + (hi - lo) * y) / 2
                    wt = f.h2(x) * w * (hi - lo) / 2
                    amp = [
                        wt @ f.packet(sign * x, R, band) / np.sqrt(wt.sum())
                        for sign in [1, -1]
                    ]
                    amplitudes.append(amp)
                direction = np.r_[rotation @ axes[1], rotation @ np.cross(d, axes[1])]
                coeff.append(
                    np.array(amplitudes)[:, :, None] * direction[None, None, :]
                )
            # Rows model b and b† vacuum-to-packet amplitudes. A single
            # root-of-unity average kills all nonconstant quadratic terms.
            p, q = coeff
            dn = 2 * (p[:, 0] * q[:, 1] + q[:, 0] * p[:, 1])
            weight = 2 * (p[:, 0, :3] * q[:, 1, :3] + q[:, 0, :3] * p[:, 1, :3]).sum(
                axis=1
            )
            np.testing.assert_allclose(dn.sum(axis=1), factor * weight, atol=1e-14)
            if rotation is rot and factor == 1:
                assert np.all(abs(dn) > 1e-7)
            phases = np.exp(2j * pi * np.arange(25)[:, None] * np.arange(1, 13) / 25)
            z = phases * np.linspace(0.2, 1.3, 12)

            def linear(a):
                return z @ a[:, 1].ravel() - z.conj() @ a[:, 0].ravel()

            tangent = 2 * (linear(p) * linear(q)).real.mean()
            assert abs(tangent + np.abs(z[0]) ** 2 @ dn.ravel()) < 1e-13
