"""Conditional echo tests on independently dated G-reference records.

No pulse appointment or optical delay is supplied to the clock readers.
The combinatorics concern possible matched events, not new detections.
"""

import json
from fractions import Fraction
from itertools import combinations

import sympy as s
from flint import arb, ctx

from .registration import HERE, digest

PAIRS = list(combinations(range(11), 2))
ORDERED = [(a, b) for a, b in combinations(PAIRS, 2) if a[0] < b[0] and a[1] < b[1]]
PLACES = 10**9


def lower(z):
    v = (int(float(z.lower()) * PLACES) - 2) / PLACES
    assert arb(v) < z
    return v


def upper(z):
    return -lower(-z)


def marks(dates):
    # Widen the stored floating endpoints before evaluating any function.
    assert dates[0] == [0, 0] and len(dates) == 11
    pad = arb(1) / 10**13
    k = 2 * arb.pi()
    X = [(arb(1), arb(1))]
    for lo, hi in dates[1:]:
        X.append(((-k * (arb(hi) + pad)).exp(), (-k * (arb(lo) - pad)).exp()))
    return X


def compatibility(dates):
    X = marks(dates)
    drops = {(i, j): (X[i][0] - X[j][1], X[i][1] - X[j][0]) for i, j in PAIRS}
    assert all(lo > 0 for lo, _ in drops.values())
    assert len(drops) == 55 and len(ORDERED) == 825
    best = None
    n = 0
    for a, b in ORDERED:
        (u, v), (x, y) = drops[a], drops[b]
        if u > y:
            ratio = u / y
            n += 1
        elif x > v:
            ratio = x / v
        else:
            raise ArithmeticError(f"Possible equal drops at {a},{b}")
        assert ratio > arb("1.01709")
        score = lower(ratio)
        if best is None or score < best[0]:
            best = (score, [list(a), list(b)])
    # Prospective challenge: if 0->1 is an echo, repeat the same pulse
    # immediately at 1, or on an independent copy at 2.
    k = 2 * arb.pi()
    lo = -(2 * X[1][1] - 1).log() / k
    hi = -(2 * X[1][0] - 1).log() / k
    assert lo > dates[3][1] and hi < dates[4][0]
    assert drops[0, 1][0] > X[2][1]
    # For a bounded interval c is measured at send 0. If a signal
    # sent at 2 can return, (1-X1)(1+c X2) < X2(1+c)(1+c X1).
    # Test the lower bound with the most permissive date endpoints.
    a, b = X[1][1], X[2][1]
    c = arb(".283")
    assert (1 - a) * (1 + c * b) > b * (1 + c) * (1 + c * a)
    assert b < arb(".319")
    cap = -(1 - X[10][1]).log() / k
    assert cap < arb(".000510")
    return {
        "ordered_comparisons": len(ORDERED),
        "earlier_drop_larger": n,
        "later_drop_larger": len(ORDERED) - n,
        "minimum_larger_over_smaller_lower": best[0],
        "closest": best[1],
        "X_at_2_upper": upper(b),
        "if_0_to_1_repeat_at_1_return_in_modular_units": [lower(lo), upper(hi)],
        "if_0_to_1_repeat_at_2_required_over_available_lower": lower(
            drops[0, 1][0] / b
        ),
        "if_return_from_2_interval_c_must_exceed": 0.283,
        "if_return_from_10_initial_duration_upper": upper(cap),
    }


def polynomial_schedules():
    # For r in (0,1), equality of two geometric drops with increasing
    # sends requires strictly increasing durations. Remove r^i*(1-r).
    z = s.Symbol("r")
    identities = {}
    for a, b in ORDERED:
        i, j = a
        k, l = b
        if j - i >= l - k:
            continue
        form = s.Poly(1 - z ** (j - i) - z ** (k - i) + z ** (l - i), z)
        poly = form.exquo(s.Poly(1 - z, z))
        assert poly.eval(0) > 0 and poly.eval(1) < 0
        identities[a, b] = poly
    assert len(identities) == 330
    levels = {2: {pair: f for pair, f in identities.items()}}
    for depth in (3, 4, 5):
        level = {}
        for seq, old in levels[depth - 1].items():
            for nxt in PAIRS:
                if (seq[-1], nxt) not in identities:
                    continue
                g = old.gcd(identities[seq[0], nxt])
                if g.degree() > 0 and g.count_roots(0, 1):
                    assert g.eval(0) * g.eval(1) < 0 and g.count_roots(0, 1) == 1
                    level[(*seq, nxt)] = g
        levels[depth] = level
    assert [len(x) for x in levels.values()] == [330, 15, 2, 0]
    base = ((0, 1), (2, 4), (3, 6), (4, 9))
    assert list(levels[4]) == [base, tuple((i + 1, j + 1) for i, j in base)]
    target = s.Poly(z**3 + z**2 - 1, z)
    assert all(poly == target for poly in levels[4].values())
    return {
        "number_of_feasible_patterns": {str(m): len(v) for m, v in levels.items()},
        "three_and_four_echoes": [
            {
                "pattern": [list(a) for a in seq],
                "common_polynomial": str(poly.as_expr()),
            }
            for m in (3, 4)
            for seq, poly in levels[m].items()
        ],
    }


def lag_control(a, b):
    """Unknown constant home-port latencies give an affine return in X."""
    lo, hi = (-2 * arb.pi() * b).exp(), (-2 * arb.pi() * a).exp()
    short = long = 0
    best = None
    for (i, j), (k, l), (m, n) in combinations(PAIRS, 3):
        if not (i < k < m and j - i < l - k < n - m):
            continue

        # Ratio of secants return vs send. Powers are positive and
        # monotone. No independence of the two intervals is required.
        def edge(x, y, times=(i, j, k, l, m, n)):
            i, j, k, l, m, n = times
            return (
                x ** (l - k - j + i)
                * (1 - y ** (n - l))
                * (1 - y ** (k - i))
                / ((1 - x ** (l - j)) * (1 - x ** (m - k)))
            )

        p, q = edge(lo, hi), edge(hi, lo)
        if p > 1:
            short += 1
            err = p - 1
        else:
            assert q < 1
            long += 1
            err = 1 - q
        value = lower(err)
        if best is None or value < best[0]:
            best = (value, [[i, j], [k, l], [m, n]])
    assert short + long == 462 and best[0] > 0.00431
    return {
        "triples_above_one": short,
        "triples_below_one": long,
        "minimum_absolute_deviation_lower": best[0],
        "example_nearest": best[1],
    }


def rate_control(reference):
    # The fixed oriented mode makes the dates a progression. Intersect
    # every independent recorded interval with that constraint.
    lo = max(
        Fraction(str(a)) / i for i, (a, b) in enumerate(reference["consensus"]) if i
    )
    hi = min(
        Fraction(str(b)) / i for i, (a, b) in enumerate(reference["consensus"]) if i
    )
    assert reference["step"][0] < lo < hi < reference["step"][1]
    a = arb(lo.numerator) / lo.denominator - arb(1) / 10**12
    b = arb(hi.numerator) / hi.denominator + arb(1) / 10**12
    r = arb(".75487766624669")
    t = arb(".75487766624670")
    assert r**3 + r**2 < 1 and t**3 + t**2 > 1
    Kmin = -t.log() / b
    Kmax = -r.log() / a
    assert Kmax < arb.pi()
    # If two independently measured echoes at sends 0 and 2 give
    # 1 <= R <= 1.01 with full errors included, the following is forced.
    err = arb(".01") / (1 - arb("1.01") * arb(".319"))
    c = (1 + err).sqrt() - 1
    assert err < arb(".0148")
    return {
        "fixed_2pi_with_two_constant_home_delays": lag_control(a, b),
        "per_return_modular_interval": [lower(a), upper(b)],
        "unknown_scale_r": [lower(r), upper(t)],
        "unknown_scale_kappa": [lower(Kmin), upper(Kmax)],
        "unknown_scale_relative_to_2pi": [
            lower(Kmin / (2 * arb.pi())),
            upper(Kmax / (2 * arb.pi())),
        ],
        "if_ratio_at_most_1.01": {
            "metric_factor_excess_upper": upper(err),
            "expansion_rate_relative_error_upper": upper(2 * c / (1 + c)),
            "spatial_curvature_relative_error_upper": upper(4 * c / (1 + c) ** 2),
            "temporal_curvature_relative_error_upper": upper(2 * c / (1 + c) ** 2),
        },
    }


def make():
    files = [HERE / f"rail_{stem}.json" for stem in ("clock", "reference")]
    clock, alt = [json.loads(p.read_bytes()) for p in files]
    assert all(digest(HERE / name) == value for name, value in clock["inputs"].items())
    assert alt["inputs"][files[0].name] == digest(files[0])
    assert all(clock["source"][k] == v for k, v in alt["source"].items())
    assert clock["gap"] == alt["G_gap"] and clock["gap"][0] > 0 > alt["extended_gap"][1]
    with ctx.workprec(160):
        check = {
            h: compatibility(record["times"]) for h, record in clock["panels"].items()
        }
        check["joint"] = compatibility(clock["consensus"])
        rate = rate_control(clock)
    return {
        "source": clock["source"],
        "inputs": {p.name: digest(p) for p in files},
        "scope": "2b. Conditional tests for two-way light returns to a fixed comoving path. No measured echo or identification of modular rate with current flow.",
        "clock_failure_upper": clock["failure_upper"],
        "reference_sign_control": {
            "same_G_gap": clock["gap"],
            "alternative_gap": alt["extended_gap"],
            "additional_failure_upper": alt["sampling_failure_upper"],
        },
        "fixed_2pi": check,
        "common_step_unknown_gain": polynomial_schedules(),
        "predictions": rate,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
