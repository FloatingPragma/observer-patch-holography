"""Conditional clock, pressure and mass tests from one calibrated ball."""

from hashlib import sha256
import json
from math import sqrt, exp, log
from pathlib import Path

from . import finite_surplus as s, prompt_balance as p
from ..row_27 import tag_intervals as tags
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")


def cost(i):
    """Minimum integrated lapse cost from the spatial term for 1/y>=1."""
    if i < 1:
        raise ValueError("nonnegative enclosed mass requires I >= 1")
    c = i + sqrt((i - 1) * (i + 1))
    return (c * c - 1) / 12 - log(c) / 6


def predictions(i, z):
    if z < 1 or i < 1:
        raise ValueError("invalid observer bounds")
    h = 1 - (z / i) ** 2
    return dict(
        volume_ratio_lower=i,
        rim_ratio_min_if_nonnegative_radial_contraction=exp(cost(i)),
        required_negative_radial_integral=max(0.0, cost(i) - log(z)),
        compactness_lower_if_null_convergence=h,
        twice_radius_release_min_times_R=h / 8 if h > 0 else None,
        direct_bend_min_radians=2 * (sqrt(15 / 16) - sqrt(3 / 4)) * h
        if h > 0
        else None,
        outer_over_rim_min_if_vacuum=sqrt((1 + (i / z) ** 2) / 2),
        outer_over_centre_min_if_vacuum=sqrt((1 + i * i) / 2),
    )


def controls(i, k=128):
    d = 5 * (i - 1) / 3
    h = 1 - (1 + d) ** -2
    c = ((1 + d) ** 2 - 1) / (2 * k)
    q = sqrt((1 - h / 2) / (1 - h))
    return dict(
        volume_ratio=i,
        radial_scale=d,
        clock_power=k,
        log_ratio=c,
        both_rim_ratios=exp(c),
        null_convergent_h=h,
        other_h=0.0,
        outer_over_rim=[q, 1.0],
    )


def run():
    files = [s.OUT, p.OUT, Path(tags.__file__).with_suffix(".json")]
    entropy, beam, train = (json.loads(path.read_bytes()) for path in files)
    require(entropy["source"] == train["source"] == beam["source"], "chart changed")
    d = 0.04450
    require(entropy["uniform"]["interval"][0] > d, "entropy margin")
    trials = train["trials"]["uniform"]
    initial = trials["first_match"]
    test = next(r for r in trials["second"] if r["send"] == 128)
    second = test["after_tag"]["second_match"]
    for rates in [initial, second]:
        require(
            all(abs(a - b) < 1e-12 for a, b in rates[:-1])
            and rates[-1][1] - rates[-1][0] > 0.15,
            "two resolved arrivals",
        )
    ticks = test["send"]
    arrival = test["read"] - (len(initial) - 1)
    require(ticks == arrival, "timing")
    limit = (arrival + 1) / ticks
    e = 3 * entropy["supplied_absolute_frequency_error"]
    ref, uni = [
        beam["trials"][key]["pooled_A_B"][0] for key in ["reference", "uniform"]
    ]
    # Long comparison only. No beam metric on short paths.
    i = ((uni - e) / (ref + e)) ** 1.5
    scale = beam["trials"]["reference"]["indicator"]
    return dict(
        source=entropy["source"],
        inputs={path.name: sha256(path.read_bytes()).hexdigest() for path in files},
        controls=controls((uni / ref) ** 1.5),
        send_interval=ticks,
        receive_interval=arrival,
        conditional_rim_ratio_upper=limit,
        if_long_contrast_gives_area=predictions(i, limit),
        if_only_ceiling_with_declared_reference_scale=dict(
            entropy_lower=d,
            assumed_eta_area=scale,
            assumed_additional_slack=0.0,
            **predictions((1 - d / scale) ** (-1.5), limit),
        ),
        area_calibration=None,
        identified_rim_clock=None,
        measured_compactness=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
