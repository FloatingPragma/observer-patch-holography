"""Rim clock and bearing predictions, with no assigned optical reading on v4."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import acos, atan, atan2, comb, cos, pi, sin, sqrt, tan
from pathlib import Path

from . import lens_ruler as lens

OUT = Path(__file__).with_suffix(".json")
BINS = 48
UNIT = 10**9


def verify_split():
    # w^(3/2) times the integrated binomial series, compared to one.
    for area, k, above in [(843, 735, True), (834, 770, False)]:
        w = F(area, 1000)
        z = w * F(k, 1000)
        s = sum(F(3 * comb(2 * i, i), (2 * i + 3) * 4**i) * z**i for i in range(24))
        if above:
            assert w**3 * s**2 > 1
        else:
            assert w**3 * (s + z**24 / (1 - z)) ** 2 < 1
    err = F(3, 4) * (F(22, 7) / (2 * BINS) + F(1, 1000))
    cut = F(1266, 1000)
    assert F(1154, 1000) ** 3 < (cut - err) ** 2
    assert (cut + err) ** 2 * F(843, 1000) ** 3 < 1
    return str(err)


def ray(theta, radius, b):
    """First rim-to-rim time (half the prompt echo) and angular sweep."""
    c = sqrt(1 - b * b)
    t = atan(c * tan(theta)) / sin(theta) if theta else c
    return 2 * radius * t, 2 * atan2(c, b * cos(theta))


def invert(time, angle, b):
    """Only for constant positive spatial curvature and constant lapse."""
    theta = acos(sqrt(1 - b * b) / (b * tan(angle / 2)))
    radius = time / ray(theta, 1, b)[0]
    volume = 1.5 * (theta - sin(theta) * cos(theta)) * (radius / sin(theta)) ** 3
    return theta, radius, volume


def summarize(reciprocal, a):
    theta = lens.predict(a, reciprocal)["angular_radius"]
    radius = 1 / sqrt(1 + a) if reciprocal else sin(theta) / sqrt(5 * a)
    angles = [
        round(UNIT * ray(theta, radius, (i / BINS) ** (1 / 3))[1])
        for i in range(1, BINS)
    ]
    estimator = 0.75 * (sum(angles) / UNIT + pi / 2) / BINS
    assert (estimator < 1.266) == reciprocal
    trial = [round(UNIT * x) for x in ray(theta, radius, 0.8)]
    t, r, v = invert(*(x / UNIT for x in trial), 0.8)
    assert abs(v - 1) < 1e-8
    return dict(
        increment=a,
        area=round(UNIT * radius**2),
        normalized_residence=round(UNIT / radius**2),
        normalized_sweep=round(UNIT / radius**3),
        interior_angles=angles,
        normalized_estimate=round(UNIT * estimator),
        trial_08=trial,
        inferred_volume=round(UNIT * v),
        held_06=[round(UNIT * x) for x in ray(t, r, 0.6)],
    )


def read():
    a, _ = lens.balls.inputs()
    prompt = lens.balls.live_prompt.OUT
    base = lens.balls.live_source.OUT
    shared = prompt.with_name("shared_relays.json")
    data = json.loads(prompt.read_bytes())
    chart = json.loads(shared.read_bytes())["charts"][1]
    assert data["inputs"][shared.name] == sha256(shared.read_bytes()).hexdigest()
    assert chart["level"] == 4 and chart["holders"] == [291, 290, 481, 483, 480]
    c = F(4, 5)
    b = F(3, 5)
    # Add a radial metric perturbation strictly inside the first turn.
    excess = 3 * c**3 * sum(F((-1) ** k * comb(3, k), 5 + 2 * k) for k in range(4))
    extra_angle = 2 * b / c**2 * (1 - (b / c) ** 2) ** 3 * F(16, 35)
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        holders=chart["holders"],
        inputs={
            f.name: sha256(f.read_bytes()).hexdigest() for f in (shared, prompt, base)
        },
        simulated_contrasts=data["comparisons"][0]["launch_before_contact"][:2],
        contrast_unit=data["unit"],
        observed_optical_records=None,
        synthetic_unit=UNIT,
        bins=BINS,
        strict_error_below=verify_split(),
        controls={
            name: [summarize(flag, x) for x in (0.147, round(a, 10), 0.154)]
            for name, flag in [("reciprocal", True), ("linear", False)]
        },
        altered_interior=dict(
            volume_excess_in_euclidean_rim_units=str(excess),
            held_angle_change=round(UNIT * float(extra_angle) * sqrt(c * c - b * b)),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
