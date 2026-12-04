"""Certified smooth, finite-survey alternatives for the radial release reading."""

from math import exp, sqrt
from scipy.integrate import quad, solve_ivp
import sympy as sp

from ..signed_loop import require


def held_releases(stations, targets):
    """Read supported station clocks and integrate a newly released ideal probe in each comparison chart."""
    rows = []
    for signs in ((0, 0), (1, 1), (1, -1)):
        shells = [
            (
                t["chart_radius"],
                t["available_half_width"],
                sign / t["squared_chart_radius"],
            )
            for t, sign in zip(targets, signs, strict=True)
        ]

        def lapse(r):
            value, gradient = 1.0, 0.0
            for centre, width, slope in shells:
                delta = r - centre
                y = delta / width
                if abs(y) >= 1:
                    continue
                t = 1 / (1 - y * y)
                chi = exp(1 - t)
                logfirst = -2 * y * t * t
                logsecond = -2 * t * t - 8 * y * y * t**3
                value += slope * (delta * chi + delta**2 * chi * logfirst / (2 * width))
                gradient += slope * (
                    chi
                    + 2 * y * chi * logfirst
                    + y * y * chi * (logfirst**2 + logsecond) / 2
                )
            return value, gradient

        endpoints = sorted({b + c * w for b, w, _ in shells for c in (-1, 0, 1)})

        def range_read(r):
            points = [p for p in endpoints if 0 < p < r]
            return (
                r
                + quad(
                    lambda u: lapse(u)[0] - 1,
                    0,
                    r,
                    points=points,
                    epsabs=1e-15,
                    epsrel=1e-12,
                )[0]
            )

        range_error = max(abs(range_read(r) - r) for r in stations)
        require(
            range_error < 2e-11 and all(lapse(r)[0] == 1 for r in stations),
            "A marked station can resolve a changed lapse or radial range",
        )
        releases = []
        for centre, width, slope in shells:
            # Integrate with supported station coordinate time. Radial nulls have
            # unit coordinate speed, so the station's signed radar distance is
            # the displacement from centre and its local radar time is t.
            def rhs(t, y):
                position, speed = y
                om, derivative = lapse(position)
                return (speed, -derivative / om * (1 - speed**2))

            duration = 1.0
            solution = solve_ivp(
                rhs,
                (0, duration),
                (centre, 0),
                method="DOP853",
                rtol=1e-12,
                atol=1e-13,
                t_eval=[duration / 2, duration],
            )
            require(solution.success, "Held body could not be released")
            short, long = solution.y[0] - centre
            a_short = 2 * short / (duration / 2) ** 2
            a_long = 2 * long / duration**2
            recovered = (4 * a_short - a_long) / 3
            require(
                abs(recovered + slope) < 2e-10 and abs(long) < width / 10,
                "Held radar read disagrees with the independently chosen gradient",
            )
            releases.append(
                dict(
                    radius=centre,
                    measured_acceleration=recovered,
                    returns_at_half_and_full_time=[float(short), float(long)],
                )
            )
        rows.append(
            dict(
                gradient_signs=signs,
                max_granted_station_range_error=range_error,
                releases=releases,
            )
        )
    return rows


def radial_control(positions, witnesses):
    # Omega = 1 + F'. F has compact support around each selected radius,
    # vanishes with its first derivative at every surveyed radius, and has
    # independently selectable second derivatives at the test radii.
    z, b, h, gain = sp.symbols("z b h gain", real=True, positive=True)
    # In the plateau of the smooth cutoff, F=(gain/2)*(r-b)^2.
    f = gain * (z - b) ** 2 / 2
    omega = 1 + sp.diff(f, z)
    # A supported clock records dτ=Ωdt. At rest the geodesic equation in this
    # static conformal chart gives d²r/dτ²=−Ω'/Ω³. The relative radial proper
    # distance has acceleration −Ω'/Ω² measured at the coincident station.
    proper_accel = -sp.diff(omega, z) / omega**2
    require(
        omega.subs(z, b) == 1
        and f.subs(z, b) == 0
        and proper_accel.subs(z, b) == -gain,
        "Release or radial calibration differs",
    )
    radii2 = {a: sum(i * i for i in p) for a, p in positions.items()}
    rads = sorted({sqrt(v) for v in radii2.values()})
    target = []
    for a in witnesses:
        r = sqrt(radii2[a])
        gap = min(abs(r - y) for y in rads if y != r)
        target.append(
            dict(
                witness=a,
                squared_chart_radius=radii2[a],
                chart_radius=r,
                available_half_width=gap / 3,
                inward_gradient_for_unit_mass_length=f"1/{radii2[a]}",
                zero_gradient="0",
            )
        )
    # Differentiate the small geodesic ball at α=0 where Ω=1+αr².
    alpha = sp.symbols("alpha", real=True)
    om = 1 + alpha * z**2
    radius = sp.integrate(om, (z, 0, h))
    vol = sp.integrate(4 * sp.pi * z**2 * om**3, (z, 0, h))
    area = 4 * sp.pi * h**2 * (1 + alpha * h**2) ** 2

    def fixed(value, held):
        dh = -sp.diff(held, alpha) / sp.diff(held, h)
        return sp.factor(
            (sp.diff(value, alpha) + sp.diff(value, h) * dh).subs(alpha, 0)
        )

    dV = fixed(vol, radius)
    dA = fixed(area, vol)
    require(
        dV == 16 * sp.pi * h**5 / 15
        and dA == 16 * sp.pi * h**4 / 5
        and sp.simplify(dV - h * dA / 3) == 0,
        "Proper-radius and fixed-volume variations differ from the small-ball identity",
    )
    return dict(
        radii=target,
        fixed_radius_volume_derivative=str(dV),
        fixed_volume_area_derivative=str(dA),
        held_release_controls=held_releases(rads, target),
        sources_tested=[
            "flat exterior",
            "inward at both releases",
            "reversed at second release",
        ],
    )


def protected_probe(kernel, row, peers, witnesses):
    taps = {}
    for home in witnesses:
        adjacent, record = row(home)
        slots = peers(home)
        checks = 0
        for partner in slots.values():
            require(home in peers(partner).values(), "Missing opposite receipt")
            for label in range(1, 6):
                for other in range(7):
                    for left, right, charge, weight in kernel["columns"][
                        f"{label},{other}"
                    ]:
                        require(
                            weight > 0 and (left, right, charge) == (label, other, 0),
                            "An unsupported single was displaced at a native primary",
                        )
                    checks += 1
        taps[home] = dict(
            booked_partners=sorted(slots.values()),
            checked_local_input_columns=checks,
            archived_opening_load=int(record[0]),
        )
    return taps
