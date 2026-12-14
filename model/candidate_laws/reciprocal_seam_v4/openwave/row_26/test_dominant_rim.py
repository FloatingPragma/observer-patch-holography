"""Check the uniform trial, endpoint margins and smooth pressure controls."""

from decimal import Decimal, localcontext
from fractions import Fraction as F
import json
from math import ceil, sqrt

from . import dominant_rim as m
from ...runner import check

OUT = json.loads(m.OUT.read_bytes())


def test_uniform_and_reference():
    check(m.read(), OUT)
    # Long pressure-free check via the scalar odd-sign recurrence in long_tags.
    with localcontext() as ctx:
        ctx.prec = 55
        c, s = Decimal(1), Decimal(0)
        for bit in bin((m.pair.D - 4) // 2)[2:]:
            c, s = c * c - 63 * s * s, 2 * c * s
            if bit == "1":
                c, s = (c - 63 * s) / 8, (c + s) / 8
        assert abs(c * c + 63 * s * s - 1) < Decimal("1e-43")
        rows = []
        for f, a, b, d, n in m.pair.m.seeds(F(4, 13), True):
            const = 4 * a - b + 4 * d
            osc = 7 * a - const
            odd = (const + osc * c + (56 * b - 8 * const - osc) * s) / 7
            rows.append(float((5 * f + 3 * odd) / (12 * n)))
    rates = OUT["full_tag"]
    assert abs(rates["first_match"] - 77 / 156) < 5e-6
    assert abs(rates["second_match"] - sum(rows[:2])) < 5e-6
    for v, key in zip(
        rows,
        ["second_after_hit", "second_after_miss", "omitting_first_test"],
        strict=True,
    ):
        assert abs(rates[key] - v) < 5e-6
    assert rows[-1] - sum(rows[:2]) > 0.00027
    assert OUT["measured_radius"] is OUT["measured_stress"] is None


def test_rim_bound():
    # Every h on this grid below .2915 fails the volume requirement, every
    # h from .315 up fails the proper action requirement. The proof is continuous.
    for i in range(1850, 10001):
        h = F(i, 10000)
        for c, slack in [(3, F(".0011")), (F("2.9"), F(".0031"))]:
            b = m.cap(h, c, slack)
            condition = b + 3 * m.D * m.C > F("1.22895") and m.energy(h, c, slack) > F(
                ".7143"
            )
            if condition:
                assert c == 3 and F(".2915") < h < F(".315")
                assert (1 / b**2 - h * h) / (1 - h * h) > F(".58")
    # Dropping the tangential bound restores an old thin-layer example.
    old = json.loads(m.strength_sweep.OUT.read_bytes())["synthetic_at_L_1p35"]["zero"][
        "profiles"
    ][1]
    assert sqrt(1 - 2 * old["u"]) < 0.185


def test_controls():
    # Extreme corners cover plateau and rim values at the enclosed solutions.
    for spec in OUT["controls"]:
        low, high = spec["plateau_interval"]
        lo, hi = spec["rim_interval"]
        assert 1 / high + 1e-9 < spec["k"] ** -3 < 1 / low - 1e-9
        assert m.mean(low) - hi + 7e-6 < spec["J"] < m.mean(high) - lo - 7e-6
        # w goes from 0 to 1 across the core. q=x^K. Evaluate bounded
        # dimensionless pressures at both layers, including the thin rim.
        for Y in [low, high]:
            for h in [lo, hi]:
                a = (1 / h - h) / 2
                for v, q in [(j / 16, 0.0) for j in range(17)] + [
                    (1.0, j / 16) for j in range(1, 17)
                ]:
                    y = Y + (1 - Y) * (1 - v * v) ** 3 - (Y - h) * q
                    dy = -6 * (1 - Y) * v * v * (1 - v * v) ** 2 - m.K * (Y - h) * q
                    A = a * q
                    mass = (1 - y * y) / 2
                    s = mass - y * dy
                    p = y * A - mass
                    t = (y * (m.K * A + dy) + A * A) / 2
                    assert abs(p) <= s + 1e-13
                    assert (
                        -s / 2 - 1e-13
                        <= t
                        <= s * spec["upper_tangential_fraction"] + 1e-13
                    )
                assert abs(p) < 1e-14
                assert (m.pair.D + 4) * a / (m.K * h - a) < 2e-5


def test_sampled_relays():
    for spec in OUT["controls"]:
        L = spec["flat_radius"]
        for distance in [L, *spec["one_way_interval"]]:
            long = 0.9995
            short = distance - long
            assert 0.001 < short < 0.38
            for z in [1, 1 + 3e-14]:
                for r in [1, z]:
                    for start in [0, 64, 128, m.pair.D]:
                        k = start + 1
                        assert ceil((start + short) / r) == k
                        assert ceil((k * z + long) / z) == start + 2
                    for start in [0, 2, 3, 4, 63, 64, 65, 66, 128, m.pair.D]:
                        k = start + 2 - start % 2
                        assert ceil(((k - 1) * z + long) / r) == k
                        assert k * r <= k * z < (k + 1) * r
                        assert ceil(k * z + short) == k + 1
                    elapsed = 4 * z + short
                    assert 4 < elapsed < 5 and 0 < elapsed - 2 * distance < 2
                    if L == 1.35:
                        assert elapsed - 2 * distance < 1.651
