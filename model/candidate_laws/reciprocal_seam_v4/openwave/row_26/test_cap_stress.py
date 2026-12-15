"""Check both moments, held third radius, rounded limits and sharpness."""

from fractions import Fraction as F
import json
from math import isclose, pi, sqrt

import numpy as np

from . import cap_stress as c


def slope(length, n, masses):
    # Integrate the cap field's normal component directly.
    return 2 * pi * length * sum(e * max(0, z - n) for z, e in masses) / sqrt(1 - n * n)


def test_signed_source_held_third_and_shell():
    length = 3
    n = (0.8, 0.6, 0.2)
    r = [length * sqrt(1 - z * z) for z in n]
    masses = [(0.95, 3), (0.85, -1)]
    s = [slope(length, z, masses) for z in n]
    e, k = c.secants(r[:2], n[:2], s[:2])
    np.testing.assert_allclose([e, k], [2, 2], rtol=1e-13)
    # Move the negative weight closer to the centre to separate the gains.
    masses = [(0.95, 3), (1.0, -1)]
    s = [slope(length, z, masses) for z in n]
    e, k = c.secants(r[:2], n[:2], s[:2])
    np.testing.assert_allclose([e, k], [2, 1.85], rtol=1e-13)
    assert isclose(s[2], 2 * pi * length**2 * (k - n[2] * e) / r[2])
    extra = [(0.4, 0.5)]
    assert [slope(length, z, masses + extra) for z in n[:2]] == s[:2]
    assert slope(length, n[2], masses + extra) > s[2] + 1
    # A unit atom halfway in lapse contributes .5 proper and .4 static.
    first = [slope(length, z, [(0.7, 1)]) for z in n[:2]]
    np.testing.assert_allclose(c.secants(r[:2], n[:2], first), [0.5, 0.4])
    np.testing.assert_allclose(
        c.secants((2, 3), (1, 1), (pi * 3 / 2, pi * 8 / 3)), [1, 1]
    )


def test_rational_outward_bounds():
    assert c.receipt() == json.loads(c.OUT.read_bytes())
    data = c.bounds(
        json.loads(c.compact_action.OUT.read_bytes())["slopes_millionths"], 4110
    )
    x, y, u, v = data
    assert u > x > 0 and v > y > 0 and x * v < y * u
    k0 = F(y, v)
    assert k0 > F("0.996329")
    e = (1 - k0 * k0) / (1 + k0 * k0)
    # atanh(e) <= e/(1-e²).
    assert e / (1 - e**2) < F("0.003678")
    assert c.ratio(data, k0) < F("0.00977")
    assert c.ratio(data, F(0)) < F("0.49")
    q = F(".99")
    n = F(".328451")
    assert (1 - q) * n + q * e * n * n > e
    # h = a/b decreases in the inner lapse at fixed q.
    h = F(".998798")
    assert h**2 * (1 - q * q * n * n) < 1 - n * n
    assert c.ratio(data, h * q) < F(".0195")


def test_tight_extended_control():
    # Saturate exactly the two outer cap allowances in each independent column.
    data = c.bounds(
        json.loads(c.compact_action.OUT.read_bytes())["slopes_millionths"], 4110
    )
    x, y, u, v = np.array(data) / 1e6
    for q in [0.1, 0.5, 0.99, 0.999]:
        n, m = c.tight_rims(data, q)
        a, b = sqrt(1 - n * n), sqrt(1 - m * m)
        inner, outer = 2 * pi * (1 - n) / a, 2 * pi * (1 - m) / b
        xt = [(1, x / inner), (n, (u - outer * x / inner) * b / (2 * pi * (n - m)))]
        total = sum(z * e for z, e in xt)
        # Extra energy outside both rims keeps the same total static weight.
        yt = [(1, y / inner), (m / 2, (total - y / inner) / (m / 2))]
        assert all(e > 0 for _, e in xt + yt)
        np.testing.assert_allclose(
            [[slope(1, z, t) for t in [xt, yt]] for z in [n, m]],
            [[x, y], [u, v]],
            rtol=1e-11,
        )
        assert isclose(yt[0][1] / total, c.ratio(data, q * a / b), rel_tol=1e-11)


def test_stationary_vertical_assignment():
    from flint import arb, ctx
    from . import survey_kernel as survey

    labels = survey.rl
    labels.exclusion()
    with ctx.workprec(160):
        lo, hi, flat, weights = survey.calibration()

        def minimum(s):
            q = (1 - s).sqrt()
            return (
                arb.pi() ** 2
                / 4
                * sum(
                    p * (1 - z * z) / ((1 - s * z * z).sqrt() + q)
                    for z, p in zip((lo, hi), weights, strict=True)
                )
            )

        assert abs(minimum(arb(0)) - flat) < arb("1e-7")
        limit = arb(labels.HIGH)
        assert minimum(arb(".037472")) < limit < minimum(arb(".037473"))
        assert (1 - arb(".037473")).sqrt() > arb(".9810846")
        beta = minimum(arb(".04"))
        assert arb("1.2214015") < beta < arb("1.2214025")
        terms = [arb(x) / labels.rs.UNIT for x in labels.NEAR]
        witness = sum(
            u * v
            for u, v in zip(terms, labels.labels(labels.rs.target(beta)), strict=True)
        )
        assert witness < arb("-.000062")
        c, _, a, _ = terms
        k = arb(3).sqrt() / 2
        assert abs(3 * c / 2 - k) + abs(3 * c / 2 + k) + abs(3 * c + a) < arb("3.10")
