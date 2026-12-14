"""Check the reported entropy and the analytic thin-layer comparison."""

from fractions import Fraction as F
from itertools import product
import json
from math import comb, log1p, sqrt

import numpy as np
import pytest

from . import interior_stress as m
from ...runner import check

K = 2**26


def test_entropy_and_clock_budget():
    raw = json.loads(m.entropy.OUT.read_bytes())
    ref = raw["reference"]
    floor = m.entropy_floor(ref)
    assert m.NET < F(".000899") < floor
    # Independent inversion followed by direct entropy on the 26 channels.
    a, b = (1 - 1 / sqrt(7)) / 2, (1 + 1 / sqrt(7)) / 2
    bank = np.array([[1, 1, 1], [0, a, b], [0.5, a - 0.25, b - 0.25]])
    for dr, dc in product((-0.00010001, 0, 0.00010001), repeat=2):
        w = np.linalg.solve(
            bank, [1, 3 - 4 * (ref["repeat_16"] + dr), ref["match_0_12"] + dc]
        )
        assert min(w) > 0
        if dr == dc == 0:
            np.testing.assert_allclose(w, ref["inferred"], atol=2e-15, rtol=0)
        counts = np.array([10, 8, 8])
        p = np.repeat(w / counts, counts)
        changed = 0.99 * p + 0.01 / 26
        gain = p @ np.log(p) - changed @ np.log(changed)
        assert float(floor) < gain < 0.001
    with pytest.raises(ValueError):
        m.entropy_floor(raw["uniform"])
    # Independent one-bin ambiguity and eight counts of lag per experiment.
    d = 2**29
    assert F(d + 9, d - 9) < 1 + m.EPS
    with pytest.raises(ValueError):
        m.implications(m.NET)
    assert m.implications(m.NET / (2 * m.EPS))["signed_radial_tension_lower"] == 0


def moments(a, u):
    # Integrate monomials, including the part within ~1/K of the surface.
    # q=m(x)/x, m'=q+xq'. Use the positive series of 1/sqrt(1-2q).
    def power(n, r=0):
        return sum(
            comb(n, i) * a ** (n - i) * (u - a) ** i / (1 + r + 4 * (n - i) + K * i)
            for i in range(n + 1)
        )

    D = J = T = F(0)
    for n in range(10):
        c = F(comb(2 * n, n), 2**n)
        T += 2**n * power(n + 1, 2)  # integral of x² q/(1-2q), positive series
        if n:
            D += 3 * c * power(n, 2)
        # Proper energy is the integral of m'/y. Integrate x q' q^n by parts.
        J += c * (u ** (n + 1) + n * power(n + 1)) / (n + 1)
    tail = (2 * u) ** 10 / (1 - 2 * u)
    assert 0 < a < u < F(1, 100) and tail < F(1, 10**16)
    return D, J, T, tail


def test_matching_rectangle_and_signs():
    # Both moments increase in a,u since q=a(x^4-x^K)+u x^K.
    # Opposite corners therefore bound each pair of parallel edges.
    u0, u1 = F(".0096"), F(".0098")
    a0, a1 = F(".005"), F(".0055")
    small, high, _, err = moments(a0, u1)
    large, low, _, err2 = moments(a1, u0)
    assert small + err < F(".00225") < F(".00227") < large
    assert low + u0 * err2 < F(".00978") < F(".00979") < high
    # All x in [0,1], all parameters in the rectangle. Write r=x q',
    # f=1-2q, w=k x^K. In units 4πG r_areal², s=q+r, p=f w-q,
    # 2t=f w(K+w)-r(1+w). These are the three Einstein components.
    f = 1 - 2 * u1
    k = u1 / f
    b = u0 - a1
    assert F(".97") ** 2 < f and k < 1
    # p>=-q, t>=-r(1+k)/2. Upper bounds use r>=K b x^K.
    assert k < (K + 1) * b and (K + k) * k - K * b < 2 * (K + 1) * b
    # Strong energy: s+p+2t=w[f(x)(K+1+w)-r], r<=K q.
    assert f * (K + 1) > K * u1
    # Uniform upper bound on the accumulated lapse drift.
    assert 2**29 * k / (K - k) < F(1, 10)


def test_source_and_integral_identities():
    out = m.run()
    check(out, json.loads(m.OUT.read_bytes()))
    c = out["synthetic"]
    assert (
        c["power"] == K + 1 and out["measured_stress"] is out["measured_mass"] is None
    )
    a, u = (F(str(c[key])) for key in ("a", "GM_over_R"))
    assert F(".005") < a < F(".0055") and F(".0096") < u < F(".0098")
    assert abs(float(u - a) - c["b"]) < 1e-16
    target = json.loads(m.source.OUT.read_bytes())["synthetic"]["profiles"]["no_offset"]
    D, J, T, tail = moments(a, u)
    assert abs(float(D) - c["volume_excess"]) < 1e-13
    assert abs(float(J) - c["J"]) < 1e-13
    assert abs(float(D) - (target["radius_ratio"] ** -3 - 1)) < 1e-13
    assert abs(float(J) - target["J"]) < 1e-13
    k = u / (1 - 2 * u)
    assert abs(K * log1p(c["relative_lapse_excess"]) - float(k)) < 1e-15
    # Integrate x⁴(−p_r)U² from the radial identity. The tension bound
    # adds the nonnegative square (U−1)²/2 to D/3 before subtracting drift.
    assert T > (D + tail) / 3
    tension = T - k / (K + 3)
    assert F(".00075365") < tension < tension + u * tail < F(".00075366")
    bound = out["conditional"][0]
    assert float(D) > bound["volume_excess_lower"]
    assert (
        float(tension)
        > float(D) / 3 - float(k) / (K + 3)
        > bound["signed_radial_tension_lower"]
    )

    # Signed anisotropy integral is a lower bound on its positive part.
    def q(n):
        return a / (7 + n) + (u - a) / (K + 3 + n)

    def r(n):
        return 4 * a / (7 + n) + K * (u - a) / (K + 3 + n)

    def fw(n):
        return F(1, 3 + n) - 2 * q(n)

    anis = ((K - 2) * k * fw(K) + k * k * fw(2 * K) - r(0) - k * r(K) + 2 * q(0)) / 2
    required = bound["positive_anisotropy_lower_if_y_above_097"]
    assert float(anis) > required > 0.001704
    for b in out["conditional"]:
        tension = b["signed_radial_tension_lower"]
        assert abs(tension - (b["volume_excess_lower"] / 3 - float(m.EPS))) < 1e-15
        assert (
            abs(
                b["positive_anisotropy_lower_if_y_above_097"]
                - tension * 2.5 * 0.97**2 / (1 + float(m.EPS))
            )
            < 1e-15
        )
