"""Can expansion supply the difference between the two calibrated ball readings?"""

from fractions import Fraction as F
import json
from math import asin, pi, sin, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

from ..row_26 import live_lapse, live_prompt, live_source, overlapping_balls as balls

OUT = Path(__file__).with_suffix(".json")


def certificates(limit, c0, c1, r0, r1, n):
    """Outward margins from two independent surveys at the stated errors."""
    dr = F(".000200001")
    dc = F(".000300001")
    dp = r0 - r1
    assert (dp - dr) / (dp + dr) > F(".98")
    d = 1 - (c0 + dc) / (c1 - dc)
    assert d > F(".128")
    assert d / (1 - (c0 - dc) / (c1 + dc)) > F(".96")
    assert F(".96") * F("1.021") ** 2 > 1
    assert 1 / limit - 1 > F(".38") ** 2
    assert F(".98") / limit - 1 > F(".34") ** 2
    # K >= 3D by endpoint volume, K k² >= 1-(1-D)^3.
    assert F(".34") ** 2 * 3 * d > F(".21") ** 2
    assert F(".34") ** 2 * (1 - (1 - d) ** 3) > F(".197") ** 2
    interval = F(9, n)
    beta_null = (interval / F(".197")) ** 2
    beta_clock = (F(".021") * F(5, 2) / (n * F(".21"))) ** 2
    assert beta_null < F("7.25e-15") and beta_clock < F("2.17e-19")
    return dict(
        initial_abs_H_over_root_curvature_above=0.38,
        continuing_H_times_flat_radius_per_root_beta_above=0.21,
        redshift_per_root_beta_above=0.197,
        reciprocal_geometric_mean_ratio_below=float(1 + interval),
        if_comoving_null_beta_below=7.25e-15,
        if_fixed_volume_resurvey_and_flat_echo_beta_below=2.17e-19,
    )


def control(a):
    """Synthetic oscillation. One trip at fixed comoving separation."""
    L = 1.35
    weak = balls.curvature(a / (100 + a))
    K = balls.curvature(a / (1 + a))
    h = sqrt(100 * weak - K)
    amplitude = h / (2 * pi * L)
    theta = asin(sqrt(K / (1 + a)))
    path = L * theta / sqrt(K)

    def optical(t):
        return quad(
            lambda q: 1 / (1 + amplitude * sin(2 * pi * q)), 0, t, epsabs=1e-13
        )[0]

    flight = brentq(lambda t: optical(t) - path, 1, 2)
    assert 0 < amplitude < 0.05 and (2 * pi * L) ** 2 * amplitude * (1 - amplitude) > K
    return dict(
        beta=1,
        flat_radius_ticks=L,
        spatial_curvature=K,
        weak_curvature=weak,
        initial_H_times_flat_radius=h,
        oscillation=amplitude,
        angle=theta,
        direct_ticks=flight,
        null_interval_ratio=1,
    )


def read():
    a, _ = balls.inputs()
    files = [balls.OUT, live_lapse.OUT, live_prompt.OUT, live_source.OUT]
    raw, time, prompt, source = [json.loads(f.read_bytes()) for f in files]
    path = [291, 290, 481, 483, 480]
    assert (
        path == time["paths"][1] == prompt["paths"][1] == source["paths"][1]["holders"]
    )
    for f in [live_source.OUT, live_prompt.OUT]:
        assert raw["inputs"][f.name] == balls.source.digest(f)
    _, n = time["sends"]
    assert n == 2**29
    pairs = []
    for trial in time["trials"]:
        i, j = trial["sender"], trial["receiver"]
        if {i, j} != {0, 2}:
            continue
        u, v = trial["receipts"]
        assert v - u == n
        first, h, m, _ = trial["trials"][1]["rates"]
        assert 3 * min(first, h + m) > time["unit"]
        pairs.append(
            dict(
                sender=path[i],
                receiver=path[j],
                receipts=[u, v],
                full_match=[first / time["unit"], (h + m) / time["unit"]],
            )
        )
    assert len(pairs) == 2
    c0, c1 = [
        F(q, prompt["unit"])
        for q in prompt["comparisons"][0]["launch_before_contact"][:2]
    ]
    r0, r1 = [
        F(source["trials"][key]["repeats"][0][0], source["unit"])
        for key in ("reference", "uniform")
    ]
    return dict(
        source=source["paths"][1],
        release=balls.source.RELEASE,
        seed=balls.source.SEED,
        inputs={p.name: balls.source.digest(p) for p in files},
        sends=[0, n],
        reciprocal_tags=pairs,
        bounds=certificates(F(raw["strict_upper"]), c0, c1, r0, r1, n),
        periodic_control=control(a),
        measured_expansion=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
