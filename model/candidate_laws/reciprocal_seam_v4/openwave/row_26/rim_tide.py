"""Curvature forced at a smooth static rim by an independent long tag comparison."""

from hashlib import sha256
from pathlib import Path
import json

from . import flat_strength as source
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")


def limits(d, cap, interval, drift=0.0):
    """d <= GM/R, cap >= GM/R. Drift in receiver ticks, s in units of R."""
    if not (0 < d <= cap < 0.5 and interval > 0 and drift >= 0):
        raise ValueError("invalid source, interval or delay")
    epsilon = (1 + drift) / (interval + 1 + drift)
    width = 2 * epsilon / d
    if width > 1:
        return None
    k = d * d / (2 * epsilon)
    return dict(
        send_interval=interval,
        allowed_delay_change=drift,
        proper_depth_over_R=width,
        required_radial_tide_times_R2=k,
        vacuum_tide_magnitude_at_rim_upper=2 * cap,
        required_tide_over_exterior=k / (2 * cap),
        required_density_over_radial_mean_if_dominant=k / (12 * cap),
    )


def control(ref):
    """Nominal positive mass that hides almost all lapse change close to the rim."""
    from math import exp
    from scipy.integrate import quad
    from scipy.optimize import brentq

    base = ref["synthetic"]
    L = base["flat_radius_in_ticks"]
    src = base["profiles"]["no_offset"]
    k = src["radius_ratio"]
    i = k**-3

    def U(x, t):
        return 1 + (i - 1) * ((1 - t) * (13 / 3) * x**10 + 5 * t * x**12)

    def energy(t):
        return quad(lambda x: (U(x, t) + 1 / U(x, t)) / 2, 0, 1)[0] - 1 / U(1, t)

    w = brentq(lambda t: energy(t) - src["J"], 0, 1)
    y = 1 / U(1, w)
    n = 2**18
    b = (y**-2 - 1) / 2
    z = exp(b / n)
    q = U(1, w)
    # Lower/upper enclosures for one-way flight, without resolving the thin layer.
    flight = [L * k, L * k * z * q]
    # R² N''(proper)/N evaluated just inside R by the radial chain rule.
    speed = (i - 1) * ((1 - w) * (130 / 3) + 60 * w)
    tide = y * y * (b * (n - 1) + b * b - y * speed * b)
    return dict(
        rim_y=y,
        mixture=w,
        power=n,
        z=z,
        one_way_bounds=flight,
        dimensionless_rim_tide=tide,
        GM_over_R=(1 - y * y) / 2,
        proper_energy_integral=energy(w),
        flat_one_way=L,
    )


def run():
    paths = [source.OUT, OUT.parents[1] / "row_27" / "long_tags.json"]
    ref, clock = [json.loads(p.read_bytes()) for p in paths]
    require(
        ref["source"] == clock["source"]
        and ref["fraction"] == clock["fraction"] == 0.01,
        "source",
    )
    pred = ref["conditional_no_offset"]
    lo, hi = pred["scaled_acceleration"]
    cap = 2.5 * hi / pred["radius_ratio_lower"]
    require(lo > 0.006508 and cap < 0.0171, "strength assumptions")
    dates = [row["send"] for row in clock["second"]]
    require(
        dates[-1] == 2**20
        and all(row["read"] == row["send"] + 3 for row in clock["second"]),
        "tag dates",
    )
    return dict(
        source=ref["source"],
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        fraction=ref["fraction"],
        conditional_GM_over_R=[lo, cap],
        profiles=[limits(lo, cap, n) for n in dates],
        one_extra_tick=limits(lo, cap, dates[-1], 1),
        synthetic=control(ref),
        measured_tide=None,
        measured_density=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
