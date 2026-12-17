"""Cross-check the two total-rate readers against the exact guide."""

import json
from math import pi

import numpy as np
from flint import acb, arb, arb_mat, ctx
from scipy.linalg import eigh, toeplitz

from . import guide_power as power
from . import guide_wien as wien


def saved():
    return json.loads((wien.HERE / "guide_power.json").read_text())


def test_calibrated_lines():
    e, d = wien.signs()
    w = e * d
    r = saved()
    assert r["source"] == wien.digest(wien.SOURCE)
    assert r["manifest"] == wien.digest(wien.MAN)
    np.testing.assert_allclose(w[:768], power.continuation(768), atol=2e-14, rtol=0)
    for n in power.SIZES:
        trial = power.all_lines(w, n)
        for setting in ("interval", "ramp", "flat"):
            for name, value in trial[setting].items():
                np.testing.assert_allclose(
                    value, r["finite"][str(n)][setting][name], rtol=3e-6, atol=1e-9
                )
    finish = r["finite"]["768"]
    assert 0.0601 < finish["interval"]["above_eight"] < 0.0602
    assert 7.11 < finish["interval"]["last_gain_ratio"] < 7.13
    assert abs(finish["interval"]["gain"] - 16 / (9 * pi**3)) < 0.0004
    longer = r["binomial_extension"]["1536"]
    assert pi**4 / 15 < longer["interval"]["total"] < finish["interval"]["total"]
    assert longer["ramp"]["total"] < finish["ramp"]["total"] < pi**4 / 15


def test_opposite_norms_by_generalized_eigenproblem():
    # Solve C v = t S v directly and use the negative lines' own frequencies.
    n = 192
    c = toeplitz(power.continuation(n))
    t, v = eigh(c, c.real, driver="gv")
    weak = t[t < 1][::-1]
    x = np.log((2 - weak) / weak)
    dx = np.gradient(x)
    s = (np.arange(n) + 0.5) / n
    r = np.log(s / (1 - s)) / (2 * pi)
    y = []
    for col, f in enumerate(x):
        u = v[:, len(x) - 1 - col]
        a = (4 * s * (1 - s)) ** 2 * np.exp(1j * f * r)
        y.append(abs(np.vdot(u, c.real @ a)) ** 2)
    p = np.array(y)
    ref = (x >= 0.5) & (x <= 1.5)
    gain = (p[ref] * (2 - 2 * weak[ref])).sum() / (x[ref] @ dx[ref])
    # Apply the difference in modular time on each eigenvector.
    rate = abs(n * (np.exp(1j * x / n) - np.exp(-1j * x / n)) / 2) ** 2
    total = (rate * weak) @ p / gain
    expected = saved()["finite"][str(n)]["interval"]
    np.testing.assert_allclose(
        [gain, total], [expected["gain"], expected["total"]], rtol=2e-9
    )


def test_delay_controls():
    e, d = wien.signs()
    w = e * d
    r = saved()["delayed"]
    for n in power.SIZES:
        np.testing.assert_allclose(power.delayed(w, n), r["raw"][str(n)], atol=2e-8)

    def estimate(z, **kw):
        return power.extrapolate([power.delayed(z, n, **kw) for n in power.SIZES[1:]])

    coeff = estimate(w)
    np.testing.assert_allclose(coeff, r["triples"]["768"], atol=2e-8)
    np.testing.assert_allclose(estimate(w.conj()), -coeff, atol=2e-8)
    fixed = estimate(w, clock="fixed")
    assert abs(fixed[2] - coeff[2]) < 4e-6 and fixed[1] < -3
    assert abs(estimate(w, clock="uniform")[2]) < 0.0005
    assert estimate(w, den=16)[2] < 6 and estimate(w, average=False)[2] > 54
    assert abs(estimate(e * e)[2]) < 1e-6 and abs(estimate(d * d)[2]) < 1e-6


def test_delay_allowance():
    # Enclose all input probabilities first, then solve for the polynomial
    # coefficients in ball arithmetic. No error model for a finite shot count.
    tape = json.loads(wien.SOURCE.read_bytes())["probabilities"]
    with ctx.workprec(155):

        def lag(n):
            a = tape[n]["AA"]

            def sign(j, k):
                re, im = a[j][k]
                return 2 * acb(arb(re, 1e-12), arb(im, 1e-12)) - acb(1, 1)

            e = (sign(0, 0) + sign(1, 0)) / arb(2).sqrt()
            d = (sign(0, 1) + sign(1, 1) - sign(2, 1) - sign(3, 1)) / 2
            return e * d

        gain = -2 * lag(1).imag
        t = [arb(j) / 8 for j in range(1, 7)]
        p = arb.pi()
        u = [x.atanh() / p for x in t]
        inv = arb_mat([[x ** (2 * i) for i in range(6)] for x in u]).inv()
        exact = arb_mat([[-((p * x / (p * x).sinh()) ** 2)] for x in u])
        stencil = -(inv * exact)[2, 0]
        assert -0.00009156 < stencil - p**4 / 15 < -0.00009155

        def estimate(h):
            def sample(i):
                n = (i + 1) * h // 8
                v = (
                    lag(n).real / 2
                    + (
                        9 * (lag(n - 1).real + lag(n + 1).real)
                        - lag(n - 3).real
                        - lag(n + 3).real
                    )
                    / 32
                )
                return p**3 * h**2 * u[i] ** 2 * (1 - t[i] ** 2) * v

            y = arb_mat([[sample(i)] for i in range(6)])
            return -(inv * y)[2, 0] / gain

        total = power.extrapolate([estimate(h) for h in power.SIZES[1:]])
        assert 6.4855 < total < 6.5029
        assert total.contains(saved()["delayed"]["triples"]["768"][2])
        assert total.contains(p**4 / 15)
