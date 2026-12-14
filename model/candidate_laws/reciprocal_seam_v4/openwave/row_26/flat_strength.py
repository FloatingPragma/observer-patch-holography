"""Predict release acceleration from an independently calibrated flat reference."""

from hashlib import sha256
import json
from math import asin, pi, sqrt
from pathlib import Path

from . import finite_surplus, prompt_balance, patch_charge
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
FRACTION = 0.01


def controls(c, d, gain, e, slope):
    """Two synthetic interiors with one flat radius. Bracket a root analytically."""
    radius = 26 * slope / pi**2
    out = {}
    for label, offset in (("no_offset", 0), ("planck_tick", pi * radius**2 - gain / c)):
        area = gain / c + offset
        k = sqrt((gain / (c + FRACTION * (d - c)) + offset) / area)
        excess = k**-3 - 1
        low, high = 13 * excess / 3, 5 * excess
        j = pi * radius * e / (area * k)
        left, right = low / (1 + low) + low**2 / 42, high / (1 + high)
        require(0 < left < j < right and high < 0.012, "profile existence bracket")
        out[label] = dict(
            offset=offset,
            G_in_tick_units=pi * radius**2 / area,
            radius_ratio=k,
            J=j,
            bracket=[left, right],
            scaled_acceleration_upper=pi * e / area,
        )
    return dict(flat_radius_in_ticks=radius, profiles=out)


def run():
    paths = (finite_surplus.OUT, prompt_balance.OUT, patch_charge.OUT)
    src, beam, patch = [json.loads(p.read_bytes()) for p in paths]
    require(src["source"] == beam["source"] == patch["source"], "different path")
    eps = src["supplied_absolute_frequency_error"]
    gain = 2 * beam["per_contact_scale"]
    slope = patch["reference"]["pair_slope"]
    ref, alt = ("reference", "uniform")
    c, d = [sum(beam["trials"][key]["pooled_A_B"]) / 2 for key in (ref, alt)]
    a, b = (src[key]["repeat_16"] for key in (ref, alt))
    e = FRACTION * 2 * pi * (a - b)
    err = FRACTION * 4 * pi * eps
    require(e > err and d - c > 6 * eps, "unresolved source or area change")
    p, q = gain / (c + 3 * eps), gain / (c - 3 * eps)
    k = 1 / sqrt(1 + FRACTION * ((d + 3 * eps) / (c - 3 * eps) - 1))
    hi = pi * (e + err) / p
    j = 2.5 * hi / k
    y = (1 - j) * 128 / 129
    lo = y * pi * (e - err) / q
    u = [lo, 2.5 * hi]
    require(0 < u[0] < u[1] < 1 / 3, "weak exterior")
    rates = [sqrt((1 - x) / (1 - 2 * x)) for x in u]
    bend = (1 / sqrt(1 - 2 * lo) - 1) * (pi / 6 - asin(0.25)) + (rates[0] - 1) / 4
    return dict(
        source=src["source"],
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        fraction=FRACTION,
        repeat_at_16=a + FRACTION * (b - a),
        pooled_contrast=c + FRACTION * (d - c),
        assumed_rate_error=eps,
        relative_action_per_count=[e - err, e + err],
        conditional_no_offset=dict(
            flat_area_in_nats=[p, q],
            G_in_tick_units=[pi / q, pi * 2.5**2 / p],
            radius_ratio_lower=k,
            J_upper=j,
            active_over_proper_lower=y,
            scaled_acceleration=[lo, hi],
            exterior_clock_and_sine_ratio=rates,
            bend_lower_radians=bend,
        ),
        synthetic=controls(c, d, gain, e, slope),
        measured_pull=None,
        measured_G=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
