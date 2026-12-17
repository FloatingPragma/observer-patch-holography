"""Round statistical ball implied by the four distinct AC histories.

Certify the geodesic test using arbitrary-precision interval comparisons.
One angular coordinate is u=L/a, not an elapsed time.
"""

import json
from fractions import Fraction
from math import log

from flint import arb, ctx

from ..pilot import transmission as pilot
from .signal import stream


def data(x, u):
    p = arb.pi()
    a = 2 * (1 - x).sqrt()
    s, c = u.sin(), u.cos()
    f = u - s * c
    area = 4 * p * a * a * s * s
    volume = 2 * p * a**3 * f
    derivative = -8 * p * (2 * s * s - 3 * c * f / s)
    return a * u, volume, area, derivative, -derivative / area


def root(fn, lower, upper):
    """Monotone comparisons. A sign-straddling interval cannot choose a half."""
    assert fn(lower) < 0 < fn(upper)
    for _ in range(90):
        mid = (lower + upper) / 2
        test = fn(mid)
        if test < 0:
            lower = mid
        else:
            assert test > 0
            upper = mid
    assert upper - lower < arb("1e-25")
    return lower.union(upper)


def histories(n):
    # First pair of outcomes BD, then AC. Each active pair has one
    # monitored fair exchange per visit. Both detectors stay on throughout.
    nwords = 2 ** (n + 1)
    return {
        "visits": n,
        "full_words": 2 * nwords,
        "exterior_dimension": nwords - 1,
        "AC_completions": nwords,
        "one_inside_word_completions": 1,
        "entropy_slope_per_x": log(nwords),
    }


def num(x):
    assert x.rad() < arb("1e-16") and x.is_finite()
    return float(x)


def test_probes():
    x = arb(1) / 2
    p = arb.pi()
    lim = data(x, p / 6)
    results = {"inradius": num(lim[0]), "largest_relative_drop": num(lim[-1])}
    for label in pilot.LABELS:
        r = pilot.coefficients(pilot.law.Q[label])[-1]
        outside, inside = (r[0] + r[2]) / 2, (r[1] + r[3]) / 2
        target = 2 * (outside - inside) / (outside + inside)
        u = root(lambda v, target=target: data(x, v)[-1] - target, p / 12, p / 4)
        assert u > p / 6 if label == 1 else u < p / 6
        results[str(label)] = {
            "relative_drop": num(target),
            "at_reference_matching_radius_extended": num(u * arb(2).sqrt()),
            "admitted": label == 5,
        }
    return results


def compute():
    with ctx.workprec(224):
        p = arb.pi()
        x = arb(1) / 2
        rows = []
        for L in (arb(1) / 8, arb(1) / 4, arb(1) / 2):
            u = L / arb(2).sqrt()
            ref = data(x, u)
            assert ref[3] < 0
            row = {
                "reference_length": num(L),
                "volume": num(ref[1]),
                "area": num(ref[2]),
                "area_derivative": num(ref[3]),
                "slope_over_L4": num(-ref[3] / L**4),
                "relative_drop": num(ref[4]),
                "entropy_over_drop": num(-arb(4).log() / ref[3]),
            }
            for move in (Fraction(2, 5), Fraction(3, 5)):
                t = arb(move.numerator) / move.denominator
                w = root(lambda v, t=t, ref=ref: data(t, v)[1] - ref[1], p / 100, p / 6)
                r, vol, area, *_ = data(t, w)
                assert vol.overlaps(ref[1])
                assert (area < ref[2] and r > L) if t > x else (area > ref[2] and r < L)
                row[str(move)] = {
                    "length": num(r),
                    "area": num(area),
                    "volume_at_reference_length": num(
                        data(t, L / (2 * (1 - t).sqrt()))[1]
                    ),
                }
            rows.append(row)
        lengths = {}
        for m in (0, 1):
            # Flat conformal kernel using one contact as length/time unit.
            beta_over_pi = 4 * (m + 1) * arb(2).log() / p**2
            homogeneous = beta_over_pi * 5 / 2
            pair = (beta_over_pi + (beta_over_pi**2 + 1).sqrt()) / 2
            lengths[str(m)] = {
                "minimum_central": num(beta_over_pi),
                "uniform": num(homogeneous),
                "two_midpoint_sites": num(pair),
            }
        return {
            "manifest": stream.PIN,
            "monitor": [histories(n) for n in range(4)],
            "lengths_in_one_contact_units": lengths,
            "aperture": test_probes(),
            "matched_balls": rows,
            "limit": num(4 * p / 5),
        }


if __name__ == "__main__":
    print(json.dumps(compute(), indent=2))
