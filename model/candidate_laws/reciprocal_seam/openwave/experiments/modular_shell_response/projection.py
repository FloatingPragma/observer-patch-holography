"""Forecast the motion and light observables of a supplied spherical shell population."""

from math import sqrt
from scipy.integrate import quad


def forecast(shells, orbit_radius, impact):
    """Return r Δv²/(G m_unit) and c² b Δα/(4 G m_unit) in source-count units."""
    if not (
        orbit_radius > 0 and impact > 0 and all(radius > 0 for radius, _ in shells)
    ):
        raise ValueError("Orbit, impact and shell radii must be positive.")
    inside = cylinder = 0.0
    for radius, count in shells:
        if radius <= orbit_radius:
            inside += count
        x = min(impact / radius, 1.0)
        # Two polar caps of a uniform thin shell. Rationalized to retain small caps.
        cylinder += count * x * x / (1 + sqrt(1 - x * x))
    return inside, cylinder


def check():
    output = []
    for outside in (0, 4):
        shells = [(1, 1), (5, outside)]
        orbit, cylinder = forecast(shells, 2, 3)

        # Independent ray calculation integrates transverse Newtonian acceleration
        # along the undeflected ray. GR with negligible slip supplies the factor 2.
        def acceleration(z):
            radius = sqrt(9 + z * z)
            enclosed = sum(n for r, n in shells if r <= radius)
            return 3 * enclosed / radius**3

        # b/4 times twice the potential gradient integrated over the full line.
        ray = 3 * (quad(acceleration, 0, 4)[0] + quad(acceleration, 4, float("inf"))[0])
        assert abs(cylinder - ray) < 1e-10 and orbit == 1
        output.append(
            dict(
                outer_count=outside,
                normalized_orbit=orbit,
                normalized_light=round(ray, 10),
            )
        )
    assert output[1]["normalized_light"] == 1.8
    return output
