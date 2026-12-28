"""Reproduce a terrestrial Sachs-form-factor comparison in natural units."""

import csv
import math
from pathlib import Path


def weight_terms(bandwidth, s):
    """Unnormalized density in s = Q², written constant + reciprocal / s."""
    limit = bandwidth**2
    if s < limit / 4:
        return 1.5 / limit, 0.0
    if s < limit:
        return -0.5 / limit, 0.5
    return 0.0, 0.0


def window_analysis(bands, xs):
    """Linear-interpolation weights and error factor for a unit curvature cap."""
    q_limit = max(b for b, _ in bands) ** 2
    if xs[0] != 0 or xs[-1] < q_limit:
        raise ValueError("The window must fit within the tabulated domain")
    weights = [0.0] * len(xs)
    error_factor = 0.0
    changes = {v for b, _ in bands for v in (b**2 / 4, b**2)}
    for i, (x0, x1) in enumerate(zip(xs, xs[1:])):
        if x0 >= q_limit:
            break
        edges = sorted({x0, x1} | {v for v in changes if x0 < v < x1})
        for start, end in zip(edges, edges[1:]):
            flat = reciprocal = 0.0
            for b, sign in bands:
                a, c = weight_terms(b, (start + end) / 2)
                flat += sign * a / math.log(2)
                reciprocal += sign * c / math.log(2)
            # Split at any zero of the combined weight to integrate its modulus.
            cuts = [start, end]
            if flat and start < -reciprocal / flat < end:
                cuts.insert(1, -reciprocal / flat)
            for lo, hi in zip(cuts, cuts[1:]):
                m0 = flat * (hi - lo) + (
                    reciprocal * math.log(hi / lo) if reciprocal else 0
                )
                m1 = flat * (hi**2 - lo**2) / 2 + reciprocal * (hi - lo)
                m2 = flat * (hi**3 - lo**3) / 3 + reciprocal * (hi**2 - lo**2) / 2
                weights[i] += (x1 * m0 - m1) / (x1 - x0)
                weights[i + 1] += (m1 - x0 * m0) / (x1 - x0)
                # Pointwise interpolation error is ≤ K (s-x0)(x1-s)/2.
                error_factor += abs(-m2 + (x0 + x1) * m1 - x0 * x1 * m0) / 2
    assert math.isclose(sum(weights), sum(sign for _, sign in bands), abs_tol=1e-12)
    return weights, error_factor


def conditional_box(weights, ys, down, up):
    center = sum(w * y for w, y in zip(weights, ys))
    lower = center + sum(min(-w * d, w * u) for w, d, u in zip(weights, down, up))
    upper = center + sum(max(-w * d, w * u) for w, d, u in zip(weights, down, up))
    return center, lower, upper


def main():
    with Path(__file__).with_name("neutron.csv").open() as source:
        data = list(csv.DictReader(source))
    xs = [0.0] + [float(row["q2_gev2"]) for row in data]
    ys = [0.0] + [float(row["ge"]) for row in data]
    down = [0.0] + [float(row["stat"]) + float(row["sys_minus"]) for row in data]
    up = [0.0] + [float(row["stat"]) + float(row["sys_plus"]) for row in data]
    broad, broad_factor = window_analysis([(0.60, 1)], xs)
    narrow, narrow_factor = window_analysis([(1.20, 1)], xs)
    annulus, annulus_factor = window_analysis([(0.60, 1), (1.20, -1)], xs)
    assert all(
        math.isclose(a, b - n, abs_tol=1e-12) for a, b, n in zip(annulus, broad, narrow)
    )
    for label, weights in [
        ("narrow", narrow),
        ("broad", broad),
        ("broad - narrow", annulus),
    ]:
        central, lower, upper = conditional_box(weights, ys, down, up)
        print(f"{label:15} {central:+.6f}  [{lower:+.6f}, {upper:+.6f}]")

    # In t = 4Q/1.20 the two normalized weights cross once at 4/sqrt(7).
    norm_difference = 2 * math.log(4 / math.sqrt(7)) / math.log(2)
    annulus_upper = conditional_box(annulus, ys, down, up)[2]
    print(
        f"Sufficient uniform inter-bin error for annular sign: < {-annulus_upper / norm_difference:.6f}"
    )

    narrow_lower = conditional_box(narrow, ys, down, up)[1]
    broad_lower = conditional_box(broad, ys, down, up)[1]
    for label, margin, factor in [
        ("narrow", narrow_lower, narrow_factor),
        ("broad", broad_lower, broad_factor),
        ("annulus", -annulus_upper, annulus_factor),
    ]:
        limit = margin / factor
        b4 = 60 * limit * 0.1973269804**4
        print(
            f"{label:15} |error|/K ≤ {factor:.8f} GeV⁴; K < {limit:.6f} GeV⁻⁴; B4 < {b4:.6f} fm⁴"
        )

    # Remove the first finite-Q² measurement and reconstruct it from its neighbours.
    frac = (xs[1] - xs[0]) / (xs[2] - xs[0])
    held = conditional_box(
        [1 - frac, frac], [ys[0], ys[2]], [down[0], down[2]], [up[0], up[2]]
    )
    print(
        f"Withheld Herberg: interpolated {held[0]:.6f} [{held[1]:.6f}, {held[2]:.6f}], "
        f"measured {ys[1]:.6f} [{ys[1] - down[1]:.6f}, {ys[1] + up[1]:.6f}]"
    )

    # The 1971 Galster shape was fixed before the 2010 Hall A measurement.
    q2 = xs[-1]
    tau = q2 / (4 * 0.939565**2)
    prediction = 1.91304 * tau / (1 + 5.6 * tau) / (1 + q2 / 0.71) ** 2
    err = math.hypot(float(data[-1]["stat"]), float(data[-1]["sys_minus"]))
    print(f"Galster at {q2} GeV²: {prediction:.6f}, data {ys[-1]:.6f} ± {err:.6f}")
    print(f"Residual / experimental error: {(ys[-1] - prediction) / err:+.2f}")


if __name__ == "__main__":
    main()
