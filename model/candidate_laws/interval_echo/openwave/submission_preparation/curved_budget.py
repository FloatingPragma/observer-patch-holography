"""Independently check the equal-ticket abundance bound on curved FLRW backgrounds."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
import hashlib
import json
from math import ceil, floor, isqrt, lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import astronomical_budget as radial  # noqa: E402
from row_19.curved_coverage import certified_coverage  # noqa: E402

CERTIFICATE = HERE / "row_19/data/curved_cap_1.json"
SCALE = 10**24
PANELS = 256
GROUPS = 8


def square_root_bounds(value, scale=SCALE):
    n = isqrt(value.numerator * scale**2 // value.denominator)
    low = F(n, scale)
    return low, low if low**2 == value else F(n + 1, scale)


def rounded_interval(mean, variance, sigma):
    _, width = square_root_bounds(sigma**2 * variance, 10**55)
    grid = 10**12
    return F(floor((mean - width) * grid), grid), F(ceil((mean + width) * grid), grid)


def observations():
    files = {}
    for key, digest in radial.HASHES.items():
        raw = (radial.DATA / f"desi_gaussian_bao_ALL_GCcomb_{key}.txt").read_bytes()
        assert hashlib.sha256(raw).hexdigest() == digest
        files[key] = [
            line.split()
            for line in raw.decode().splitlines()
            if line.strip() and not line.startswith("#")
        ]
    means = [(F(z), F(y), kind) for z, y, kind in files["mean"]]
    cov = [list(map(F, line)) for line in files["cov"]]
    assert len(means) == len(cov) == 13 and all(len(row) == 13 for row in cov)
    # Positive pivots of the symmetric Schur complements certify an ellipsoid.
    reduced = [row.copy() for row in cov]
    for i in range(13):
        assert reduced[i][i] > 0
        for j in range(i + 1, 13):
            assert cov[j][i] == cov[i][j]
            factor = reduced[j][i] / reduced[i][i]
            for k in range(i + 1, 13):
                reduced[j][k] -= factor * reduced[i][k]
    return means, cov


def powers(z):
    x = 1 + z
    return x**3 - 1, x**2 - 1, x**4 - 1


def shape_limits(means, cov, cap):
    radial_bins = [
        (z, *rounded_interval(y, cov[i][i], F(5)))
        for i, (z, y, kind) in enumerate(means)
        if kind == "DH_over_rs"
    ]
    clocks = []
    for z, y, stat, syst in radial.CLOCKS:
        low, high = rounded_interval(F(y), F(stat) ** 2 + F(syst) ** 2, F("2.65"))
        clocks.append((F(z), (low / 100) ** 2, (high / 100) ** 2))
    # Row order matches the integer indices in the certificate. Each row is a·θ ≤ b.
    limits = []
    for zi, li, _ in radial_bins:
        for zj, _, uj in radial_bins:
            coeff = [
                li**2 * a - uj**2 * b
                for a, b in zip(powers(zi), powers(zj), strict=True)
            ]
            limits.append((coeff, uj**2 - li**2))
    for zi, li, _ in clocks:
        for zj, _, uj in clocks:
            coeff = [
                li * a - uj * b for a, b in zip(powers(zj), powers(zi), strict=True)
            ]
            limits.append((coeff, uj - li))
    matter = (1 + cap) * radial.BARYON_MAX + radial.NEUTRINO_MAX
    radiation = radial.RADIATION_MAX
    for z, low, _ in clocks:
        for component, budget in ((0, matter), (2, radiation)):
            coeff = [
                low * (j == component) - budget * a for j, a in enumerate(powers(z))
            ]
            limits.append((coeff, budget))
    limits.extend([((1, 1, 1), 1), ((-1, 0, 0), 0), ((0, 0, -1), 0)])
    # Nonnegative vacuum implies H(z)^2/[100(1+z)]^2 ≤ h²+ω_m z+ω_r[(1+z)²−1].
    h2 = max(
        low / (1 + z) ** 2 - matter * z - radiation * ((1 + z) ** 2 - 1)
        for z, low, _ in clocks
    )
    assert h2 > 0
    return limits, (matter / h2, F(1), radiation / h2)


def common_shape_domain(record, means, cov):
    limits, maximum = shape_limits(means, cov, F(record["cap"]))
    dual = [(int(i), F(w)) for i, w in record["curvature_dual"].items()]
    assert all(w <= 0 for _, w in dual)
    assert [sum(w * limits[i][0][j] for i, w in dual) for j in range(3)] == [0, 1, 0]
    curvature = sum(w * limits[i][1] for i, w in dual)
    assert curvature == F(record["curvature_lower_bound"]) > 0
    low, high = (tuple(map(F, end)) for end in record["initial_box"])
    assert low == (0, 0, 0) and all(a <= b for a, b in zip(maximum, high, strict=True))
    return limits, low, high


def fourth_derivative_bound(theta, x, inverse_root):
    """Upper bound for |(P^-1/2)''''| from P'…P'''' and an upper bound on P^-1/2."""
    m, k, r = theta
    d1 = 3 * m * x * x + 2 * k * x + 4 * r * x**3
    d2 = 6 * m * x + 2 * k + 12 * r * x * x
    d3 = 6 * m + 24 * r * x
    v = inverse_root
    return (
        F(105, 16) * d1**4 * v**9
        + F(45, 4) * d1**2 * d2 * v**7
        + (F(9, 4) * d2**2 + 3 * d1 * d3) * v**5
        + 12 * r * v**3
    )


@cache
def radial_integral(theta, z):
    """Bound ∫dz/E and 1/E(z) with integer square roots and composite Simpson errors."""
    denom = lcm(*(p.denominator for p in theta))
    m, k, r = (int(p * denom) for p in theta)
    b = 2 * PANELS * z.denominator
    q = denom * b**4
    scaled = SCALE**2 * q
    nodes = []
    for j in range(2 * PANELS + 1):
        x = b + j * z.numerator
        p = q + m * b * (x**3 - b**3) + k * b * b * (x * x - b * b) + r * (x**4 - b**4)
        nodes.append(isqrt(scaled // p))
    total = nodes[0] + nodes[-1] + 4 * sum(nodes[1:-1:2]) + 2 * sum(nodes[2:-1:2])
    low = z * total / (6 * PANELS * SCALE)
    high = low + z / SCALE
    error = F(0)
    # Bound all panel errors in a group by its largest derivatives and smallest P.
    for group in range(GROUPS):
        x = 1 + z * (group + 1) / GROUPS
        v = F(nodes[group * 2 * PANELS // GROUPS] + 1, SCALE)
        error += fourth_derivative_bound(theta, x, v)
    error *= (PANELS // GROUPS) * (z / PANELS) ** 5 / 2880
    return (
        F(floor((low - error) * SCALE), SCALE),
        F(ceil((high + error) * SCALE), SCALE),
        F(nodes[-1], SCALE),
        F(nodes[-1] + 1, SCALE),
    )


def transverse(curvature, distance, upper):
    """Positive sinh series, with a geometric majorant for its tail."""
    w = curvature * distance**2
    term = total = distance
    for j in range(1, 15):
        term *= w / ((2 * j) * (2 * j + 1))
        total += term
    if upper:
        ratio = w / (32 * 33)
        assert ratio < 1
        total += term * w / (30 * 31) / (1 - ratio)
        return F(ceil(total * SCALE), SCALE)
    return F(floor(total * SCALE), SCALE)


def cube_root(value, upper):
    n = floor(value * SCALE**3)
    x = 1 << ((n.bit_length() + 2) // 3)
    while x:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            break
        x = y
    low = F(x, SCALE)
    assert low**3 <= value < F(x + 1, SCALE) ** 3
    return F(x + 1, SCALE) if upper else low


def distance_bound(z, kind, low, high, upper):
    # Assemble conservative endpoints independently in curvature and expansion.
    il, iu, hl, hu = radial_integral(low if upper else high, z)
    hubble = hu if upper else hl
    if kind == "DH_over_rs":
        return hubble
    dm = transverse(high[1] if upper else low[1], iu if upper else il, upper)
    if kind == "DM_over_rs":
        return dm
    assert kind == "DV_over_rs"
    return cube_root(z * dm**2 * hubble, upper)


def verify(record):
    means, cov = observations()
    limits, low, high = common_shape_domain(record, means, cov)
    proof = iter(record["proof"])
    counts = Counter()

    def cover(lo, hi):
        tag, *payload = next(proof)
        if tag == "S":
            axis, endpoint = payload
            mid = F.from_float(float.fromhex(endpoint))
            assert 0 <= axis < 3 and lo[axis] < mid < hi[axis]
            counts["split"] += 1
            cover(lo, hi[:axis] + (mid,) + hi[axis + 1 :])
            cover(lo[:axis] + (mid,) + lo[axis + 1 :], hi)
        elif tag == "L":
            (idx,) = payload
            a, b = limits[idx]
            assert (
                sum(
                    c * (lower if c >= 0 else upper)
                    for c, lower, upper in zip(a, lo, hi, strict=True)
                )
                > b
            )
            counts["linear"] += 1
        else:
            assert tag == "E"
            (w,) = payload
            center = sum(c * m[1] for c, m in zip(w, means, strict=True))
            variance = sum(
                w[i] * cov[i][j] * w[j] for i in range(13) for j in range(13)
            )
            assert center > 0 and center**2 > 25 * variance
            support = sum(
                c * distance_bound(z, kind, lo, hi, c >= 0)
                for c, (z, _, kind) in zip(w, means, strict=True)
                if c
            )
            assert support <= 0
            counts["cone"] += 1

    cover(low, high)
    assert next(proof, None) is None and dict(counts) == record["counts"]
    return counts


def likelihood_bounds(covariance, residuals):
    """Bound rᵀΣ⁻¹r by eliminating correlated residual intervals in the same basis."""
    matrix = [row.copy() for row in covariance]
    ranges = list(residuals)
    lower = upper = F(0)
    for i in range(len(matrix)):
        pivot = matrix[i][i]
        assert pivot > 0
        a, b = ranges[i]
        lower += max(0, a, -b) ** 2 / pivot
        upper += max(abs(a), abs(b)) ** 2 / pivot
        for j in range(i + 1, len(matrix)):
            rate = matrix[j][i] / pivot
            low, high = ranges[j]
            ranges[j] = (low - max(rate * a, rate * b), high - min(rate * a, rate * b))
            for k in range(i + 1, len(matrix)):
                matrix[j][k] -= rate * matrix[i][k]
    return lower, upper


def verify_control(row):
    means, cov = observations()
    theta = tuple(map(F, row["normalized_parameters"]))
    h, gain = F(row["h"]), F(row["ruler_gain_c_over_H0rd"])
    density = {k: F(v) for k, v in row["physical_densities"].items()}
    assert h > 0 and gain == F("299792.458") / (100 * h * F(row["ruler_Mpc"])) > 0
    m, k, r = theta
    assert [density[k] for k in ("matter", "curvature", "radiation", "vacuum")] == [
        h * h * x for x in (m, k, r, 1 - m - k - r)
    ]
    assert min(density.values()) >= 0 and density["radiation"] <= radial.RADIATION_MAX
    baryon, neutrino = density["baryon"], density["neutrino"]
    assert 0 < baryon <= radial.BARYON_MAX and neutrino <= radial.NEUTRINO_MAX
    fraction = (m * h * h - baryon - neutrino) / baryon
    assert fraction == F(row["extra_cold_per_baryon"]) == density["extra_cold"] / baryon
    for z, mean, stat, syst in radial.CLOCKS:
        lo, hi = rounded_interval(F(mean), F(stat) ** 2 + F(syst) ** 2, F("2.65"))
        assert lo**2 <= (100 * h) ** 2 * (1 + radial.dot(theta, powers(F(z)))) <= hi**2
    residuals = [
        (
            gain * distance_bound(z, kind, theta, theta, False) - mu,
            gain * distance_bound(z, kind, theta, theta, True) - mu,
        )
        for z, mu, kind in means
    ]
    ids = [i for i, (_, _, kind) in enumerate(means) if kind == "DH_over_rs"]
    radial_cov = [[cov[i][j] for j in ids] for i in ids]
    return (
        fraction,
        likelihood_bounds(cov, residuals),
        likelihood_bounds(radial_cov, [residuals[i] for i in ids]),
    )


if __name__ == "__main__":
    record = json.loads(CERTIFICATE.read_text())
    assert F(record["cap"]) == 1
    counts = verify(record)
    coverage, _, _ = certified_coverage()
    assert coverage > F(".9526")
    controls = json.loads((CERTIFICATE.parent / "curved_controls.json").read_text())
    large, full_large, _ = verify_control(controls["full_vector_positive_control"])
    small, full_small, radial_small = verify_control(
        controls["radial_projection_control"]
    )
    assert large > 1 and full_large[1] < 25
    assert 0 <= small <= F(11, 32) and radial_small[1] < 25 < full_small[0]
    print(
        f"Free curvature and sound ruler, extra cold stock per baryon ≤ 1 excluded. "
        f"Verified {counts['linear']} linear and {counts['cone']} distance-cone leaves."
    )
    print(
        f"Joint coverage above {float(coverage):.6%}. The low-stock radial control gives "
        f"Q {float(radial_small[1]):.3f} in six coordinates and {float(full_small[0]):.3f} "
        f"in thirteen. The high-stock control gives full Q {float(full_large[1]):.3f}."
    )
