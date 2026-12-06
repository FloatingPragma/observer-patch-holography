"""Recover an exterior mass length from two clocks and their reciprocal bearings."""

import json
from fractions import Fraction
from hashlib import sha256
from math import ceil, floor, sin, sqrt
from pathlib import Path

from mpmath import iv
from scipy.integrate import quad
from scipy.optimize import brentq

from ...row_26.four_routes import dust_light


def compactness(z, q):
    return (1 - z * z) / (2 * (1 - q * z * z))


def marks(reading):
    a, b = reading["emitted_bins"]
    c, d = reading["received_bins"]
    return (b - a) / (d - c)


def measure(sides, tick):
    a, b = sides["forward"], sides["reverse"]
    at_a, at_b = b["receiver_bearing_radians"], a["receiver_bearing_radians"]
    z = (marks(a) + 1 / marks(b)) / 2
    q = z * sin(at_b) / sin(at_a)
    u = compactness(z, q)
    impact = sin(at_a) / sqrt(1 - 2 * u)

    def cubic(r):
        return r**3 - impact**2 * (r - 2 * u)

    rho = brentq(cubic, impact / sqrt(3), 1, xtol=1e-15)

    def duration(end):
        def integrand(t):
            x = rho + t * t
            return (
                2
                * x**1.5
                / ((1 - 2 * u / x) * sqrt(x * x + rho * x + rho * rho - impact**2))
            )

        return quad(integrand, 0, sqrt(end - rho), epsabs=1e-12)[0]

    dt_a = b["received_bins"][0] - a["emitted_bins"][0]
    dt_b = a["received_bins"][0] - b["emitted_bins"][0]
    echo = tick * (dt_a + z * dt_b)
    radius = echo / (2 * sqrt(1 - 2 * u) * (duration(1) + duration(1 / q)))

    # Outward interval arithmetic also includes quantization of the individual
    # stamps and an explicit angular tolerance on the input ray integration.
    interval = iv.mpf
    fi = interval(list(map(str, a["frequency_ratio_interval"])))
    backward = 1 / interval(list(map(str, b["frequency_ratio_interval"])))
    zi = interval([max(fi.a, backward.a), min(fi.b, backward.b)])
    da = interval(["-0.00000001", "0.00000001"])
    sa = iv.sin(interval(str(at_a)) + da)
    qi = zi * iv.sin(interval(str(at_b)) + da) / sa
    ui = compactness(zi, qi)
    bi = sa / iv.sqrt(1 - 2 * ui)
    # Enclose the unique outer root for the entire input box. Each endpoint
    # sign is tested on that box, where the cubic is strictly increasing.
    width = 1e-7
    while width < 0.05:
        ri = interval([rho - width, rho + width])

        def test(r):
            return r**3 - bi**2 * (r - 2 * ui)

        if ri.a > bi.b / iv.sqrt(3) and test(ri.a).b < 0 and test(ri.b).a > 0:
            break
        width *= 2
    else:
        raise ValueError("Outer ray turn unresolved")

    def bounded_leg(end):
        acc = interval(0)
        n = 1024
        span = end - ri
        for j in range(n):
            t = interval([j, j + 1]) / n
            x = ri + span * t * t
            acc += (
                2
                * x
                * iv.sqrt(x)
                / ((1 - 2 * ui / x) * iv.sqrt(x * x + ri * x + ri * ri - bi * bi))
            )
        return iv.sqrt(span) * acc / n

    err = interval(
        ["-1.1", "1.1"]
    )  # two rounded bins plus flight integration tolerance
    echo_i = interval(tick) * (interval(dt_a) + err + zi * (interval(dt_b) + err))
    ri_a = echo_i / (
        2 * iv.sqrt(1 - 2 * ui) * (bounded_leg(interval(1)) + bounded_leg(1 / qi))
    )
    mass = ui * ri_a

    def bounds(x):
        scale = 10**8
        return [
            (floor(float(x.a) * scale) - 1) / scale,
            (ceil(float(x.b) * scale) + 1) / scale,
        ]

    assert float(mass.a) <= u * radius <= float(mass.b)
    return dict(
        rate=round(z, 10),
        inferred_radius_ratio=round(q, 8),
        compactness=round(u, 9),
        inferred_emitter_radius=round(radius, 6),
        mass_length=round(u * radius, 8),
        mass_interval=bounds(mass),
        compactness_interval=bounds(ui),
    ), mass


def acquire():
    source = (
        Path(__file__).resolve().parents[4]
        / "interval_echo/openwave/row_27_metric/dust_exterior/dust-clocks.json"
    )
    raw = source.read_bytes()
    data = json.loads(raw)
    # No mass, radius, surveyed angular separation or covector ratio enters the inverse.
    rows, masses = {}, {}
    for arm in ("blank", "ordinary", "held"):
        rows[arm], masses[arm] = measure(
            data["readings"][arm]["unequal"], data["clock_bin"]
        )
        same = data["readings"][arm]["equal"]
        assert all(
            r["frequency_ratio_interval"][0] <= 1 <= r["frequency_ratio_interval"][1]
            for r in same.values()
        )
    ratio = masses["held"] / masses["ordinary"]
    assert (
        0 in masses["blank"]
        and iv.mpf(1) / 12 in masses["ordinary"]
        and iv.mpf(19) / 132 in masses["held"]
    )
    assert iv.mpf(19) / 11 in ratio and ratio.a > iv.mpf(15) / 11
    counts_file = (
        Path(__file__).resolve().parents[4]
        / "interval_echo_published_records/spherical_dust/exterior_reader.json"
    )
    counts = json.loads(counts_file.read_bytes())["ordinary_and_collar_counts"]
    ordinary_count = sum(map(Fraction, counts["ordinary"]))
    held_count = sum(map(Fraction, counts["held"]))
    gain_ratio = held_count / ordinary_count
    assert gain_ratio == Fraction(19, 11)
    forecast = (
        masses["ordinary"] * int(gain_ratio.numerator) / int(gain_ratio.denominator)
    )
    control_mass = masses["ordinary"] * 15 / 11
    comparison_file = Path(dust_light.__file__).parent / "receipt.json"
    comparison = json.loads(comparison_file.read_bytes())[
        "ten_frame_dust_off_axis_control"
    ]
    drops = []
    for d in comparison["held_source_timed_free_releases"]:
        r = d["initial_radius"]
        reading = d["inferred_acceleration"]
        assert reading in -forecast / r**2 and reading not in -control_mass / r**2
        drops.append(
            dict(
                probe_mass=d["mass"],
                radius=r,
                measured=round(reading, 10),
                forecast=[
                    floor(float((-forecast / r**2).a) * 1e9) / 1e9,
                    ceil(float((-forecast / r**2).b) * 1e9) / 1e9,
                ],
            )
        )
    # A separate equal-radius ray at 120 degrees. Report the central forecast
    # as numerical; the interval certificates above cover masses and releases.
    central = rows["ordinary"]["mass_length"]
    optical = comparison["readouts"]["held"]["bend_radians"]
    bend = dust_light.ray(central * float(gain_ratio))["bend_radians"]
    half_bend = dust_light.ray(central * 15 / 11)["bend_radians"]
    assert abs(bend - optical) < 1e-5 and abs(half_bend - optical) > 0.01
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        readings=rows,
        held_free_releases=drops,
        motion_and_light_receipt_sha256=sha256(
            comparison_file.read_bytes()
        ).hexdigest(),
        source_count_receipt_sha256=sha256(counts_file.read_bytes()).hexdigest(),
        held_bending_radians=dict(
            ordinary_clock_and_counts=round(bend, 9),
            measured=round(optical, 9),
            half_overlap=round(half_bend, 9),
        ),
        held_to_ordinary=[
            floor(float(ratio.a) * 1e5) / 1e5,
            ceil(float(ratio.b) * 1e5) / 1e5,
        ],
        ordinary_plus_half_overlap_ratio_rejected="15/11",
        ordinary_plus_full_overlap_ratio="19/11",
    )
