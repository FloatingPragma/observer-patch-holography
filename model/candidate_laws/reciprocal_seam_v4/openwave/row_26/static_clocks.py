"""Single-clock timing and pressure predictions for two overlapping static balls."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
import json
from math import asin, atan, factorial, log, pi, sqrt
from pathlib import Path

from . import (
    continuing_relay as sequence,
    overlapping_balls as balls,
    volume_control as volume,
)

OUT = Path(__file__).with_suffix(".json")


def calibrate(r):
    """Repeat error .0001 plus receipt rounding, same per-colour action."""
    p = 3 - 4 * r
    lo, hi = p - F(".000401"), p + F(".000401")
    a, b = F(".547"), F(".553")

    def series(x):
        return sum(x**n / factorial(n) for n in range(10))

    assert series(a) + 2 * a**10 / factorial(10) < (1 - hi) / (2 * hi)
    assert series(b) > (1 - lo) / (2 * lo)
    left, right = F("3.141"), F("3.142")
    assert F(".554") < 10 * a / right**2 < 10 * b / left**2 < F(".561")
    assert (
        F(".61")
        < left**3 * (1 + 3 * lo) / (150 * b)
        < right**3 * (1 + 3 * hi) / (150 * a)
        < F(".64")
    )
    return log(float((1 - p) / (2 * p)))


def control(radius, margin):
    """Flat leg times, arbitrary additive epoch and stable station phases."""
    d = radius / 2
    assert 0 < margin <= d < 1 / 2
    edges = [(d - margin) * n / 3 for n in (-3, -1, 1, 3)]
    result = sequence.shared.schedule([d] * 4, list(pairwise(edges)))
    for t in result["triples"]:
        assert F(t["mean_wait"]) == 4 - 5 * radius / 3 + margin / 3
    return result


def trig(x):
    """sin and cos through degree 17 and 16, with alternating remainders."""
    assert 0 <= x <= 2

    def series(i):
        return sum(
            (-1) ** n * x ** (2 * n + i) / factorial(2 * n + i) for n in range(9)
        )

    s, c = series(1), series(0)
    return s - x**19 / factorial(19), s, c - x**18 / factorial(18), c


def optical_bounds():
    """Check the lower zero-offset and upper Planck endpoint in rationals."""
    # At theta, twice the fixed-volume expression is
    # 2 theta - sin(2 theta) = 4 K^(3/2) / 3.
    a, b = F(".905"), F(".728")
    lo, hi = F(".735"), F(".4928")
    assert (2 * a - trig(2 * a)[0]) ** 2 < 16 * lo**3 / 9
    assert (2 * b - trig(2 * b)[1]) ** 2 > 16 * hi**3 / 9

    def tan_lower(x):
        num, _, _, r = trig(x)
        return num / r

    def tan_upper(x):
        _, num, r, _ = trig(x)
        assert r > 0
        return num / r

    x, y = F(".785"), F(".795")
    assert F(".85733") ** 2 > lo and F(".7019") ** 2 < hi
    assert x * tan_lower(a) > tan_upper(F("1.014") * F(".85733") / (2 * F(".554")))
    assert y * tan_upper(b) < tan_lower(F(".986") * F(".7019") / (2 * F(".561")))
    assert x**2 > (tan_upper(F("2.233") / 2) * trig(a)[3]) ** 2 * (1 - x * x)
    assert y**2 < (tan_lower(F("2.108") / 2) * trig(b)[2]) ** 2 * (1 - y * y)
    return dict(
        inward_cosine=[0.785, 0.795],
        zero_echo_above=2.028,
        planck_echo_below=1.972,
        zero_angle_above=2.233,
        planck_angle_below=2.108,
    )


def chord(L, K, c):
    k = volume.radius(K / 5)
    theta = asin(sqrt(K) * k)
    return dict(
        K=K,
        central_angle=2 * atan(c / sqrt((1 - c * c) * (1 - K * k * k))),
        echo_ticks=4 * L * atan(c * sqrt(K * k * k / (1 - K * k * k))) / sqrt(K),
        radial_ticks=L * theta / sqrt(K),
    )


def read():
    files = [volume.OUT, sequence.OUT, balls.live_source.OUT, balls.live_prompt.OUT]
    v, path, src, _ = [json.loads(p.read_bytes()) for p in files]
    for f in files[2:]:
        assert v["inputs"][f.name] == sha256(f.read_bytes()).hexdigest()
    assert path["chart"]["holders"] == [291, 290, 481, 483, 480]
    assert all(
        row["end"] - row["launch"] == 5 for row in path["protocol"] if "reply" in row
    )
    r = F(src["trials"]["reference"]["repeats"][0][0], src["unit"])
    s = calibrate(r)
    L = 10 * s / pi**2
    a, e = balls.inputs()
    P = v["reference_indicator"] / v["unit"]
    assert abs(5 * P * a / (2 * pi * e) - L) < 2e-9
    beta = P / (pi * L * L)
    assert 4 - 5 * F(".561") / 3 == F("3.065")
    return dict(
        inputs={f.name: sha256(f.read_bytes()).hexdigest() for f in files},
        chart=path["chart"],
        release=path["release"],
        seed=path["seed"],
        nominal_radius_ticks=L,
        radius_bounds=[0.554, 0.561],
        max_mean_extra_above=3.065,
        timing_control=control(F(".55734"), F(".0003")),
        held_bounds=optical_bounds(),
        nominal=dict(zero=chord(L, 5 * a, 0.79), planck=chord(L, 5 * beta * a, 0.79)),
        measured_physical_delay=None,
        measured_bearing=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
