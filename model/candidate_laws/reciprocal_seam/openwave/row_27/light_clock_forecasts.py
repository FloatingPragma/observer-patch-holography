"""Local clock and bearing forecasts for the two specified six-owner metrics."""

from math import asin, atan, cos, pi, sin, sqrt
import json
from pathlib import Path

from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def endpoints(curvature, epsilon):
    """Time and sight a reflected null ray between two fixed marked beacons."""
    radius = 0.5
    root_k = sqrt(curvature)

    def rim(s):
        return sin(root_k * s) / root_k

    def lapse(s):
        return 1 + epsilon * s**2

    # At closest approach the spatial ray is tangent. For h=ds²+S²dφ²
    # its unit spatial tangent makes angle ψ with the outward radial marker.
    # Fermat's metric h/N² gives conserved (S/N) sin ψ. Integrate using
    # proper spatial path length; each static beacon reads N dt on its clock.
    def flight(closest):
        def rhs(_, state):
            s, psi, _, _ = state
            return [
                cos(psi),
                (2 * epsilon * s / lapse(s) - cos(root_k * s) / rim(s)) * sin(psi),
                sin(psi) / rim(s),
                1 / lapse(s),
            ]

        def reaches_beacon(_, state):
            return state[0] - radius

        reaches_beacon.terminal = True
        reaches_beacon.direction = 1
        integration = solve_ivp(
            rhs,
            (0, 2 * radius),
            (closest, pi / 2, 0, 0),
            events=reaches_beacon,
            method="DOP853",
            atol=1e-14,
            rtol=1e-12,
        )
        if not integration.success or len(integration.y_events[0]) != 1:
            raise ValueError("Ray failed to reach the marked beacon")
        return integration.y_events[0][0]

    # The observers mark a right angle at the centre before sending the ray.
    closest = brentq(lambda s: flight(s)[2] - pi / 4, 0.30, 0.41, xtol=1e-14)
    s, bearing, angle, transit = flight(closest)
    bearing_check = asin(rim(closest) * lapse(s) / (lapse(closest) * rim(s)))
    if abs(bearing - bearing_check) > 2e-12 or abs(2 * angle - pi / 2) > 2e-12:
        raise ValueError("Ray integral or beacon separation failed its check")
    radial_return = (
        2 * radius if epsilon == 0 else 2 * atan(sqrt(epsilon) * radius) / sqrt(epsilon)
    )
    return dict(
        nearby_clock_ticks_per_40000_central_ticks=40000 * lapse(radius),
        radial_return_on_central_clock=radial_return,
        bearing_to_radial_marker_radians=bearing,
        off_axis_return_on_beacon_clock=4 * lapse(s) * transit,
    )


def measure():
    evidence = Path(__file__).resolve().parents[1] / "row_26/shell_mass/readings.json"
    witness = json.loads(evidence.read_text())["source"]["spacetime"]["chart_98"][
        "constant_curvature_witness"
    ]
    uniform = endpoints(witness["sectional_curvature"], 0)
    varied = endpoints(witness["sectional_curvature"], 1e-4)
    # For a uniform clock the ray is the short great-circle chord of h.
    radius = 0.5
    k = sqrt(witness["sectional_curvature"])
    chord_return = 4 * asin(sin(k * radius) * sin(pi / 4)) / k
    if abs(uniform["off_axis_return_on_beacon_clock"] - chord_return) > 2e-12:
        raise ValueError(
            "Uniform-clock return disagrees with the exact spherical chord"
        )
    return {"uniform_clock": uniform, "varying_clock": varied}


if __name__ == "__main__":
    print(json.dumps(measure(), indent=2))
