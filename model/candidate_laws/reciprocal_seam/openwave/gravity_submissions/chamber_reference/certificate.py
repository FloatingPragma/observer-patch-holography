"""Exact positive-mixture certificate in the stationary 30-word chamber."""

from math import factorial

import sympy as sp

Q = sp.Rational
ORDER = 64


def certify(h, swaps, settings):
    size = h.rows
    unit = sp.eye(size)
    m = 18 * h - 45 * unit
    simple = m.charpoly().as_poly()
    assert simple.gcd(simple.diff()).degree() == 0
    bound = max(sum(abs(x) for x in m.row(i)) for i in range(size))
    moments = []
    traces = []
    power = unit
    for k in range(size + ORDER):
        traces.append(power.trace())
        if k < size:
            row = []
            for setting in settings:
                if isinstance(setting, int):
                    row.append(power[setting, setting])
                else:
                    edge, i, j, sign = setting
                    assert i < j and sign in (-1, 1) and swaps[edge][i, j] == 1
                    row.append((power[i, i] + power[j, j] + 2 * sign * power[i, j]) / 2)
            moments.append(row)
        power = m * power
    inverse = sp.Matrix(moments).inv(method="DM")
    # For an operator error of norm e, its kth moment changes by <= size * bound**k * e.
    amplification = [
        size * sum(abs(x) * bound**k for k, x in enumerate(inverse.row(i)))
        for i in range(size)
    ]
    results = {}
    for beta in (Q(1, 8), Q(1, 4)):
        rho = beta * bound / 18
        assert rho < 1
        coefficients = [(-beta / 18) ** j / factorial(j) for j in range(ORDER + 1)]
        target = sp.Matrix(
            [
                sum(c * traces[k + j] for j, c in enumerate(coefficients))
                for k in range(size)
            ]
        )
        remainder = rho ** (ORDER + 1) / factorial(ORDER + 1) / (1 - rho / (ORDER + 2))
        weights = inverse * target
        # Certify first that the exact exponential is inside the positive simplex.
        assert all(
            w > amp * remainder for w, amp in zip(weights, amplification, strict=True)
        )
        z = sum(weights)
        lower = min(
            (w - amp * remainder) / (z + size * remainder)
            for w, amp in zip(weights, amplification, strict=True)
        )
        assert lower > Q(1, 10000)
        # A reproducible finite selector for that instrument, rounded at fixed total quota.
        denominator = 2**40
        quotas = [int(denominator * w / z) for w in weights]
        fractions = [
            denominator * w / z - v for w, v in zip(weights, quotas, strict=True)
        ]
        for j in sorted(range(size), key=fractions.__getitem__, reverse=True)[
            : denominator - sum(quotas)
        ]:
            quotas[j] += 1
        assert sum(quotas) == denominator and min(quotas) > 0
        # Trace norm difference from ideal Gibbs: polynomial normalization then rounding.
        selector_error = 2 * size * remainder / (z - size * remainder) + Q(
            size, denominator
        )
        # Existing finite dephasing bound in trace distance is sqrt(30)*1e-8.
        trace_norm_error = selector_error + Q(11, 10**8)
        # exp(-2 rho)/size > 1/(9*size), since rho<1 and exp(1)<3.
        least_population = Q(1, 9 * size)
        # Resolvent identity for log, and trace norm <=2 between normalized preparations.
        slope_error = 2 * trace_norm_error / (least_population - trace_norm_error)
        assert slope_error < Q(6, 100000)
        results[str(beta)] = dict(
            quotas=quotas,
            denominator=denominator,
            exact_min_weight_lower=float(sp.floor(lower * 10**9) / 10**9),
            selector_trace_norm_upper=3e-11,
            finite_entropy_slope_error_upper_nats=0.00006,
        )
        assert selector_error < Q(3, 10**11)
    return results, int(bound)
