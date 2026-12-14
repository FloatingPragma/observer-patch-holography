"""Can the very same area, price, and clock explain a count-five reply?"""

from hashlib import sha256
import json
from math import asin, atan, exp, pi, sin, sqrt
from pathlib import Path

from . import finite_surplus, prompt_balance, lapse_volume
from ..row_27 import return_time
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")


def ceilings(i, z):
    """Bounds on the spatial integral before rim subtraction, and null time."""
    t = z * i - 1
    if z < 1 or not 0 <= t <= 0.5:
        raise ValueError("outside the small excess regime")
    return dict(
        excess_max=t,
        elementary=(1 + i) * z / 2,
        sharp_step=1 + t / 6 + (z - 1) ** 2 / (2 * z),
        optical=z * z * i,
        reference=i ** (1 / 3),
    )


def delay(j, length, area, price, last_miss):
    """All times on the rim observer's clock. Use the limit y_R down to 0."""
    factor = 2 * area * length / pi
    maximum = factor * j / price
    slope = j - (last_miss - 1) * price / factor
    d = dict(
        light_round_trip_upper=maximum,
        necessary_extra_delay=last_miss - maximum,
        price_ceiling_zero_delay=factor * j / last_miss,
        price_ceiling_one_delay=factor * j / (last_miss - 1),
        rim_slope_upper_one_delay=slope,
    )
    for lag, key in [
        (1, "if_one_delay_and_vacuum"),
        (1.5, "if_delay_at_most_1_5_and_vacuum"),
        (2, "if_delay_at_most_two_and_vacuum"),
    ]:
        y = j - (last_miss - lag) * price / factor
        if 0 < y < 1 / sqrt(3):
            h = 1 - y**2
            d[key] = dict(
                compactness_min=h,
                outer_over_rim_min=sqrt((1 + y**-2) / 2),
                escape_sine_max=1.5 * sqrt(3) * h * y,
            )
    return d


def infer_price(i, area, z, flat_flight, outer_ratio):
    """Proper energy times a tick, given exact additional optical calibrations."""
    if i < z or area <= 0 or flat_flight <= 0 or outer_ratio < 1:
        raise ValueError("invalid survey for positive mass")
    y = 1 / sqrt(2 * outer_ratio**2 - 1)
    if y * i > z:
        raise ValueError("rim clock inconsistent with volume and radial ordering")
    unit = 2 * area * i ** (1 / 3) / (pi * flat_flight)
    floor = max(1.0, i / 12 + (2 + pi) / (4 * sqrt(2)))
    return [unit * (bound - y) for bound in (floor, ceilings(i, z)["sharp_step"])]


def escape_threshold(sine):
    """The smaller positive solution for y, allowing also the weak-field branch."""
    if not 0 < sine < 1:
        raise ValueError("need an oblique outward launch")
    return 2 * sin(asin(sine) / 3) / sqrt(3)


def delayed_control(i, area, price):
    """A regular static interior with the given volume and a matched vacuum rim."""
    width, power, rim = 0.001, 50000, 50
    k = 1000000
    c = (rim * rim - 1) / (2 * k)
    # U = 1 + a x²/(x²+w²) + b x^power. Enforce I and U(1)=rim.
    radial = 1 - width * atan(1 / width)
    volume = 1 - 3 * width**2 * radial
    shell = 3 / (power + 3)
    a = (i - 1 - shell * (rim - 1)) / (volume - shell / (1 + width**2))
    b = rim - 1 - a / (1 + width**2)
    z = exp(c)
    mean = 1 + a * radial + b / (power + 1)
    # Bound y above separately on [0,.01] and [.01,1]. Jensen bounds it below.
    upper = 0.01 + 0.99 / (1 + a / (1 + (width / 0.01) ** 2))
    radius = [
        area * ((mean + v) / 2 - 1 / rim) / (pi * price) for v in (1 / mean, upper)
    ]
    ratio = i ** (1 / 3)
    ref = [2 * r * ratio for r in radius]
    target = [2 * radius[0] * mean, 2 * radius[1] * mean * z]
    return dict(
        width=width,
        power=power,
        a=a,
        b=b,
        rim_U=rim,
        clock_power=k,
        log_z=c,
        z=z,
        mean_U=mean,
        radius_in_rim_ticks=radius,
        reference_flight=ref,
        target_flight=target,
        if_midpoint_samples_and_relays={
            label: [4 * rate - 3 * f / 4 for f in flights[::-1]]
            for label, rate, flights in [("reference", 1, ref), ("uniform", z, target)]
        },
        inverse_price_if_rim_slope_known=[
            infer_price(i, area, z, flight, sqrt((1 + rim**2) / 2))[k]
            for k, flight in enumerate(ref[::-1])
        ],
    )


def arrivals(trials, tol):
    out = {}
    for key in ("reference", "uniform"):
        rows = trials[key]
        require([r["wait"] for r in rows] == [0, 1, 2], "reply settings")
        for r in rows:
            diff = r["double_difference"]
            require(
                r["counts"] == list(range(2 + r["wait"], r["counts"][-1] + 1))
                and len(diff) == len(r["counts"])
                and max(abs(x) for x in diff[:-1]) < 1e-12
                and diff[-1] > 8 * tol,
                "first resolved return",
            )
        out[key] = [r["counts"][-1] for r in rows]
    require(out["uniform"] == out["reference"] == [5, 5, 7], "reply bins")
    return out


def run():
    files = [
        finite_surplus.OUT,
        prompt_balance.OUT,
        lapse_volume.OUT,
        return_time.OUT,
    ]
    src, beam, clocks, echo = (json.loads(p.read_bytes()) for p in files)
    require(
        all(r["source"] == src["source"] for r in (beam, clocks, echo)),
        "source mismatch",
    )
    tol = src["supplied_absolute_frequency_error"]
    bins = arrivals(echo["terminal_by_wait"], tol)
    miss = bins["uniform"][0] - 1
    z = clocks["conditional_rim_ratio_upper"]
    price = 2 * pi * (src["reference"]["repeat_16"] - src["uniform"]["repeat_16"])
    require(
        abs(2 * price - src["uniform"]["relative_action_per_sweep"]) < 1e-12,
        "two counts",
    )
    low = price - 4 * pi * tol
    gain = 2 * beam["per_contact_scale"]
    c, d = [
        sum(beam["trials"][key]["pooled_A_B"]) / 2 for key in ("reference", "uniform")
    ]
    eps = 3 * tol
    area = gain / (d - eps)
    i = ((d + eps) / (c - eps)) ** 1.5
    bounds = ceilings(i, z)
    require(low > 0 and z == 129 / 128, "calibration changed")
    amin = 2 * gain / (pi * sqrt((c + eps) * (d + eps)))
    amax = 2 * gain / (pi * sqrt((c - eps) * (d - eps)))
    y = escape_threshold(0.8)
    return dict(
        source=src["source"],
        held_bearing_test=dict(
            flat_flight_floor=2,
            minimum_launch_sine=0.8,
            direct_arrival_rim_slope_floor=y,
            coefficient_interval=[amin, amax],
            price_upper_if_direct_arrival=amax * (bounds["sharp_step"] - y) / 2,
        ),
        inputs={f.name: sha256(f.read_bytes()).hexdigest() for f in files},
        supplied_rate_error=tol,
        first_returns=bins,
        nominal_action_per_count=price,
        price_lower_if_proper_energy=low,
        target_eta_area_upper=area,
        volume_ratio_upper=i,
        clock_ratio_upper=z,
        ceilings=bounds,
        conditional={
            method: {
                key: delay(bounds[method], bounds[key], area, low, miss)
                for key in ("optical", "reference")
            }
            for method in ("elementary", "sharp_step")
        },
        delayed_example=delayed_control((d / c) ** 1.5, gain / d, price),
        observed_propagation_delay=None,
        measured_mass=None,
        measured_curvature=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
