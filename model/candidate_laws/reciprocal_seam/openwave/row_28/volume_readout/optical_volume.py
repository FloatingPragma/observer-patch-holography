"""Finite four-volume enclosures from independently bounded optical shells.

The CLI builds analytic controls, not Reciprocal Seam measurements. The
enclosure itself uses only per-shell intervals, which need not come from a
de Sitter model. In the controls, area is in units of a common 4*pi.
"""

import argparse
from fractions import Fraction as F
import json
from math import cosh, log, tanh
from pathlib import Path


HERE = Path(__file__).resolve().parent


def volume_bounds(tip, shells):
    """Bound V/(common area unit) using (start, end, q_lo, q_hi, A_lo, A_hi).

    Each interval must bound the entire annulus, not just contain a station
    reading at its ends. Not valid for clocks with different unknown gains.
    """
    if tip <= 0:
        raise ValueError("Require a positive optical tip length")
    at, low, high = F(0), F(0), F(0)
    for start, end, qlo, qhi, alo, ahi in shells:
        if start != at or not (start < end <= tip and 0 < qlo <= qhi and 0 <= alo <= ahi):
            raise ValueError("Require valid bounds on consecutive annuli ending at the tip")
        # Exact integral of 2 * (tip - u) over this annulus.
        weight = (tip - start) ** 2 - (tip - end) ** 2
        low += weight * qlo**2 * alo
        high += weight * qhi**2 * ahi
        at = end
    if at != tip:
        raise ValueError("Clock/ruler survey does not cover the whole diamond")
    return low, high


def ratio_bounds(num, den):
    if not (0 < den[0] <= den[1] and 0 <= num[0] <= num[1]):
        raise ValueError("Require ordered volume intervals and a positive denominator")
    return num[0] / den[1], num[1] / den[0]


def exp_bounds(x):
    # For x in [0, 8], bound the tail by a geometric series with ratio x/42.
    if not 0 <= x <= 8:
        raise ValueError("Argument outside the analytic control")
    term = partial = F(1)
    for n in range(1, 41):
        term *= x / n
        partial += term
    return partial, partial + term * (x / 41) / (1 - x / 42)


def outward(lo, hi, scale=10**12):
    return F((lo * scale).__floor__(), scale), F((hi * scale).__ceil__(), scale)


def static_de_sitter_point(k, u):
    elo, ehi = exp_bounds(2 * k * u)
    # If z=exp(2 k u), a^2=tanh(k u)^2 is increasing in z
    # and q^2=sech(k u)^2=1-a^2 is decreasing.
    s_lo, s_hi = (((z - 1) / (z + 1)) ** 2 for z in (elo, ehi))
    return outward(s_lo / k**2, s_hi / k**2), outward(1 - s_hi, 1 - s_lo)


def panels(k, step, count, q_gain=F(1), area_gain=F(1)):
    # Synthetic complete profiles. An actual survey needs an independently
    # warranted bound between stations and proof of staticity and coverage.
    points = [
        (static_de_sitter_point(k, i * step) if k else
         (((i * step) ** 2,) * 2, (F(1), F(1))))
        for i in range(count + 1)
    ]
    result = []
    for i, ((a, qsq), (b, rsq)) in enumerate(zip(points, points[1:])):
        result.append((i * step, (i + 1) * step, rsq[0] * q_gain, qsq[1] * q_gain,
                       a[0] * area_gain, b[1] * area_gain))
    return result


def volume_bounds_from_squared_rates(tip, shells):
    """Same enclosure as volume_bounds, for already squared clock-rate intervals."""
    # Integrator shared with the unsquared-rate interface by absorbing the
    # known positive squared lapse into the annular area bounds.
    weighted = []
    for a, b, q2lo, q2hi, alo, ahi in shells:
        if not (0 < q2lo <= q2hi and 0 <= alo <= ahi):
            raise ValueError("Require ordered independent clock and area bounds")
        weighted.append((a, b, F(1), F(1), q2lo * alo, q2hi * ahi))
    return volume_bounds(tip, weighted)


def closed_form(k, u):
    if not k:
        return float(u**4 / 6)
    x = float(k * u)
    return (2 * log(cosh(x)) - tanh(x)**2) / (3 * float(k)**4)


def fail_unless(good, msg):
    if not good:
        raise RuntimeError(msg)


def report():
    n, tip = 96, F(9, 20)
    step = tip / n
    rows = {}
    for k in (F(0), F(1, 2), F(1), F(2)):
        data = panels(k, step, 4 * n)
        volumes = {m: volume_bounds_from_squared_rates(m * tip, data[:m * n])
                   for m in (1, 2, 4)}
        for m, (a, b) in volumes.items():
            fail_unless(float(a) < closed_form(k, m * tip) < float(b),
                        "Independent analytic diamond volume outside enclosure")
        ratios = {m: ratio_bounds(volumes[m], volumes[1]) for m in (2, 4)}
        rows[k] = ratios
        # Change unknown common area and rate-squared gains without changing
        # radial-range calibration. Check that the ratio enclosure is exact.
        gained = [(a, b, 9 * c, 9 * d, 7 * e, 7 * f) for a,b,c,d,e,f in data]
        gained_base = volume_bounds_from_squared_rates(tip, gained[:n])
        for m in (2, 4):
            fail_unless(ratio_bounds(volume_bounds_from_squared_rates(
                m * tip, gained[:m * n]), gained_base) == ratios[m], "Gain changed ratio")
    for m in (2, 4):
        for a, b in zip(rows, list(rows)[1:]):
            fail_unless(rows[b][m][1] < rows[a][m][0], "Reference cases overlap")

    # Freeze an inverse bracket from the first ratio alone. For either
    # dilation m>1 the analytic de Sitter volume ratio decreases with H*T.
    inverse_comparators = {}
    nf = 4 * n
    for ht in (F(4, 5), F(1)):
        data = panels(ht / (2 * tip), tip / nf, 4 * nf)
        base = volume_bounds_from_squared_rates(tip, data[:nf])
        inverse_comparators[ht] = {
            m: ratio_bounds(volume_bounds_from_squared_rates(m * tip, data[:m * nf]), base)
            for m in (2, 4)
        }
    h_small, h_large = inverse_comparators.values()
    target = rows[F(1)]
    fail_unless(h_large[2][1] < target[2][0] <= target[2][1] < h_small[2][0],
                "First ratio did not certify the frozen inverse bracket")
    prediction = h_large[4][0], h_small[4][1]
    fail_unless(prediction[0] <= target[4][0] <= target[4][1] <= prediction[1],
                "Held ratio missed the forecast")
    for k, ratios in rows.items():
        if k != 1:
            fail_unless(ratios[4][1] < prediction[0] or prediction[1] < ratios[4][0],
                        "Held forecast did not distinguish a comparison control")

    # Change horizontal scale by four and leave the two vertical gains free.
    # This check uses transformed synthetic data; it is not native transfer.
    scaled = [(4*a, 4*b, c, d, 25*e, 25*f)
              for a,b,c,d,e,f in panels(F(1), step, 4 * n)]
    scaled_base = volume_bounds_from_squared_rates(4 * tip, scaled[:n])
    for m in (2, 4):
        fail_unless(ratio_bounds(volume_bounds_from_squared_rates(
            4 * m * tip, scaled[:m * n]), scaled_base) == rows[F(1)][m], "Shape transfer failed")

    # Independent, regular-center static profile, not the flat or vacuum de
    # Sitter controls. Test that the reader does not force either geometry.
    def q(u):
        return 1 - u**2 / 16

    other = []
    for i in range(4 * n):
        a, b = i * step, (i + 1) * step
        other.append((a, b, q(b), q(a), a**2, b**2))
    other_volumes = {}
    for m in (1, 2, 4):
        u = m * tip
        actual = u**4 / 6 - u**6 / 120 + u**8 / 7168
        lo, hi = volume_bounds(u, other[:m * n])
        fail_unless(lo < actual < hi, "Independent polynomial control outside enclosure")
        other_volumes[m] = [actual, (lo, hi)]
    return {
        "scope": "synthetic optical controls only",
        "tip_optical_length": str(tip),
        "annuli_per_base_tip": n,
        "durations_multiples": [1, 2, 4],
        "entries": [
            {"H_in_inverse_length_units": str(k),
             "volume_ratio_bounds": {
                 str(m): [str(x) for x in outward(*ratios[m], scale=10**6)]
                 for m in (2, 4)
             },
             "analytic_reference_ratios": {
                 str(m): round(closed_form(k, m * tip) / closed_form(k, tip), 9)
                 for m in (2, 4)
             }}
            for k, ratios in rows.items()
        ],
        "target_inverse_using_first_ratio_only": {
            "H_times_T_interval": [str(ht) for ht in inverse_comparators],
            "held_ratio_prediction_bounds": [str(x) for x in outward(*prediction, scale=10**6)],
        },
        "independent_non_de_sitter_control": {
            "profile": "q=1-u^2/16, A/(4*pi)=u^2",
            "analytic_reference_ratios": {
                str(m): round(float(other_volumes[m][0] / other_volumes[1][0]), 9)
                for m in (2, 4)
            },
            "volume_ratio_bounds": {
                str(m): [str(x) for x in outward(
                    *ratio_bounds(other_volumes[m][1], other_volumes[1][1]), scale=10**6)]
                for m in (2, 4)
            },
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    actual = json.dumps(report(), indent=2) + "\n"
    if args.verify:
        fail_unless(actual == (HERE / "optical-volume.json").read_text(), "Receipt differs")
        print("Verified optical four-volume controls")
    else:
        print(actual, end="")


if __name__ == "__main__":
    main()
