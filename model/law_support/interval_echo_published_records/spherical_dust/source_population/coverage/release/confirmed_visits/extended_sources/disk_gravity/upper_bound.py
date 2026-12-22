"""Positive rational upper bounds on any directional pull at fixed radial source inventory."""

from fractions import Fraction as Q
from math import ceil, isqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EXT = (
    HERE.parent
    if (HERE.parent / "disk_bounds.py").is_file()
    else HERE.parent / "extended_sources"
)
disk = runpy.run_path(str(EXT / "disk_bounds.py"), run_name="_spherical_exposure")
raw = disk["B"]
UNIT = raw["UNIT"]
A = raw["A"]
PI = raw["PI_HIGH"]
L = 23


def sqrt_bound(x, up):
    """Directed square root on a grid of 10^-9. All subsequent operations are rational."""
    scale = 10**9
    numerator = x.numerator * scale**2
    a = isqrt(numerator // x.denominator)
    if up and a * a * x.denominator < numerator:
        a += 1
    return Q(a, scale)


def to_rational(xs):
    return [Q(str(x)) for x in xs]


def mesh(radii, edges, end, step):
    # Keep rational mesh coordinates short and split exactly at each force branch change.
    stops = {Q(0), end, *radii, *(2 * r for r in radii), *edges}
    x = Q(0)
    while x < end:
        stops.add(x)
        x += max(step, Q(int(16 * x), 1000))
    return sorted(x for x in stops if 0 <= x <= end)


def exposure_cells(row, step):
    edges = to_rational(row["edges"])
    surface = to_rational(row["surface_msun_pc2"])
    radii = to_rational(row["radius_kpc"])
    mass = [
        PI * 10**6 * d * (b * b - a * a)
        for d, a, b in zip(surface, edges[:-1], edges[1:], strict=True)
    ]
    end = max(Q(320), 4 * max(radii), 4 * edges[-1])
    grid = mesh(radii, edges, end, step)
    bins = []
    for lo, hi in zip(grid[:-1], grid[1:], strict=True):
        _, spherical = disk["exposure_without_pi"]((hi + lo) / 2, edges, surface)
        multiplier = (1 + (hi - lo) / (2 * max(A, lo - edges[-1]))) ** 4
        mean_exposure = PI * spherical * multiplier / 4
        # A point may receive emission from the closest allowed point in each annulus.
        point_exposure = (
            sum(
                m * (A / max(A, a - hi, lo - b)) ** 4
                for m, a, b in zip(mass, edges[:-1], edges[1:], strict=True)
            )
            / 4
        )
        bins.append((lo, hi, mean_exposure, point_exposure))
    # For r > end > 2R the scaled most positive angular kernel is at most one.
    remainder = L * sum(mass) * A**4 / (12 * (end - edges[-1]) ** 3)
    return bins, remainder


def cells(row, lower_m0, step, geometry=None, linear=False):
    bins, tail = geometry if geometry is not None else exposure_cells(row, step)

    def response(q):
        if linear:
            return L * q / lower_m0
        return Q(disk["fresh_upper"](q / lower_m0), UNIT)

    result = []
    for lo, hi, mean, point in bins:
        cap = response(point)
        result.append((lo, hi, min(cap, response(mean)), cap))
    return result, tail / lower_m0


def force_integral(R, bins, remainder):
    total = 0
    for lo, hi, mean, cap in bins:
        if not cap:
            continue
        if hi <= R:
            f = mean / cap
            d = sqrt_bound((R - lo) ** 2 + 4 * R * hi * f, True)
            # As measured from the galaxy, the optimal mass fills its near-side angular cap.
            cap_integral = (
                cap * (hi**2 + (hi * d - lo * (R * R - hi**2) / d) / 2) / (2 * R**2)
            )
            value = min(cap * hi**2 / R**2, cap_integral)
            if hi < R:
                value = min(value, mean * hi**2 / (R - hi) ** 2)
        else:
            assert lo >= R
            # A full shell only receives credit for the positive part of its directional force.
            value = cap / (2 * (1 + sqrt_bound(1 - (R / lo) ** 2, False)))
            if lo >= 2 * R:
                value = min(value, mean * (hi / (hi + R)) ** 2)
            elif lo > R:
                denom = 3 * R * sqrt_bound(3 * (lo * lo - R * R), False)
                if denom:
                    value = min(value, mean * hi * hi / denom)
        assert value >= 0
        total += ceil(UNIT * (hi - lo) * value)
    return Q(total, UNIT) + remainder


def certify(row, G, m0_low, rho_high, step=Q(7, 100), geometry=None):
    bins, tail = cells(row, Q(m0_low), step, geometry)
    radii = to_rational(row["radius_kpc"])
    original = to_rational(row["baryons_kms"])
    needed = [
        max(0, v - 2 * e) ** 2 - b * b
        for v, e, b in zip(
            to_rational(row["observed_kms"]),
            to_rational(row["error_kms"]),
            original,
            strict=True,
        )
    ]
    caps = [
        ceil(1000 * 4 * PI * G * r * Q(rho_high) * force_integral(r, bins, tail))
        for r in radii
    ]
    return dict(
        extra_speed_squared_upper_in_1e3_kms_squared=caps,
        deficient_radii_kpc=[
            float(r)
            for r, v, y in zip(radii, caps, needed, strict=True)
            if Q(v, 1000) < y
        ],
        shell_cells=len(bins),
    )
