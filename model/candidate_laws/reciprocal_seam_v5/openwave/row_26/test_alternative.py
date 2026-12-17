"""Radial nonuniqueness and two finite angular-delay predictions."""

import json
from math import log, sqrt

from flint import arb, ctx
from scipy.integrate import quad

from . import ruler


def test_shared_radial_records():
    data = json.loads(ruler.OUT.read_bytes())
    for path in ("guide", "fork"):
        for arm, alpha in (("plus", 0.9), ("minus", 0.1)):
            rows = data[path][arm]["stations"]
            if arm == "plus":
                rows = [*rows, data["further"][path]]
            for row in rows:
                j = row["direct"]["range"]
                f = 1 - alpha / j
                assert abs(row["clock"] / data["attempts"] - sqrt(f / 2)) < 0.005
                assert row["direct"]["source_writes"] == j
                for da, b, gain in ((1, 0.1 / f, sqrt(0.1)), (f, f, 1)):
                    assert abs(gain * da / sqrt(f * b) - 1) < 1e-14


def excess(j, first, k):
    def dt(x):
        f = 1 - 0.9 / x
        a, da, b = (x, 1, k / f) if first else (x - 0.9 * log(x), f, f)
        impact = 0.05 / sqrt(0.1)
        # Set ray energy to one and use the radial null equation.
        speed = sqrt(b * (1 / f - impact**2 / a**2))
        return da / (f * speed) - da / sqrt(f * b)

    return quad(dt, 1, j, epsabs=1e-13)[0]


def test_distinct_echo_ratios():
    bound = (40 / 39) ** 1.5
    for first, k in ((True, 0.1), (True, 1), (False, 1)):
        exact = excess(3, first, k) / excess(2, first, k)
        if first:
            limit = 64 / 39
            assert limit * bound < 1.71
            assert abs(exact - 1.64033) < 5e-6
        else:
            limit = (1 - 1 / (3 - 0.9 * log(3))) / (1 - 1 / (2 - 0.9 * log(2)))
            assert limit / bound > 1.77
            assert abs(exact - 1.83863) < 5e-6
        assert limit / bound < exact < limit * bound


def test_launch_and_clock_tolerances():
    with ctx.workprec(128):
        first = arb(64) / 39

        def integral(j):
            return 1 - 1 / (j - arb(".9") * arb(j).log())

        second = integral(3) / integral(2)

        def factor(s):
            w = (1 - 7 * s**2).sqrt()
            return 2 / (w * (1 + w))

        for s_max, ratio, err, upper, lower in (
            (".08", arb(1), ".01", "1.733", "1.742"),
            (".0505", arb(101) / 99, ".001", "1.735", "1.740"),
        ):
            e = arb(err)
            margin = factor(arb(s_max)) * ratio**2 * (1 + e) / (1 - e)
            assert first * margin < arb(upper) < arb(lower) < second / margin
        # Fixed denominator launch and continuous variation at the outer mirror.
        fixed = factor(arb(".05"))
        assert first * fixed < second / fixed
        assert first * (arb(11) / 10) ** 2 / fixed > second * fixed
        assert 7 * arb(".055") ** 2 < 1
