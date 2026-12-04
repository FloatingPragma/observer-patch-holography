"""Calibrate an exterior shell-volume reader in static spherical Einstein geometry."""

from math import log, pi, sqrt
from scipy.integrate import quad
from scipy.optimize import brentq


def proper_volume(radius, core, mass):
    """Regular uniform-density core and vacuum exterior, in mass-length units."""

    def volume_element(r):
        enclosed = mass * (r / core) ** 3 if r < core else mass
        return 4 * pi * r * r / sqrt(1 - 2 * enclosed / r)

    return sum(
        quad(volume_element, lo, hi, epsabs=1e-10, epsrel=1e-13)[0]
        for lo, hi in ((0, core), (core, radius))
    )


def shell_volume(inner, outer, mass):
    return quad(
        lambda r: 4 * pi * r * r / sqrt(1 - 2 * mass / r),
        inner,
        outer,
        epsabs=1e-10,
        epsrel=1e-13,
    )[0]


def compare():
    # Grant one common scale before any forecast. The six-owner contrast then
    # fixes a target area in these units, independently of all release data.
    eta = 1 / 4
    delta_area = -log(5) / (264 * eta)
    radius, core, mass = 10, 4, 0.05
    held_radius = sqrt(radius**2 + delta_area / (4 * pi))
    target = proper_volume(radius, core, mass)
    concentrated_core = brentq(
        lambda b: proper_volume(held_radius, b, mass) - target, 1, core, xtol=1e-13
    )
    heavier_mass = brentq(
        lambda m: proper_volume(held_radius, core, m) - target,
        mass,
        2 * mass,
        xtol=1e-14,
    )
    cases = []
    for name, b, m in (
        ("same exterior mass", concentrated_core, mass),
        ("increased exterior mass", core, heavier_mass),
    ):
        if not (0 < 2 * m / b < 8 / 9 and 0 < b < held_radius):
            raise ValueError("Uniform-density static star outside its regular regime")
        matched = proper_volume(held_radius, b, m)
        # A second independent shell survey yields m without a force reading.
        # Use the difference of full volumes with their own integration bounds.
        lo, hi, forecast = 12, 15, 20
        observed = proper_volume(hi, b, m) - proper_volume(lo, b, m)
        inferred = brentq(
            lambda z: shell_volume(lo, hi, z) - observed, 0, 0.2, xtol=1e-14
        )
        if abs(matched - target) > 2e-10 or abs(m - inferred) > 2e-12:
            raise ValueError("Matched-ball or exterior shell calibration failed")
        cases.append(
            dict(
                construction=name,
                core_radius=b,
                mass_length=m,
                matched_volume=matched,
                exterior_shell_volume=observed,
                inferred_mass_length=inferred,
                held_acceleration_change=-(inferred - mass) / forecast**2,
            )
        )
    return dict(
        scope="spherical matched-volume reference geometries",
        eta=eta,
        reference_radius=radius,
        reference_core=core,
        reference_mass=mass,
        held_radius=held_radius,
        area_change=delta_area,
        matched_volume=target,
        independent_shell_radii=[lo, hi],
        held_radius_for_release=forecast,
        cases=cases,
    )
