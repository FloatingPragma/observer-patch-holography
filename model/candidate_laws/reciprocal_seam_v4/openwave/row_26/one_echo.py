"""A radial survey and one echo predict two releases, a clock ratio and a bearing."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from . import flat_strength

OUT = Path(__file__).with_suffix(".json")


def bounds(low, high, dl, dt):
    assert 0 < low <= high < F(1, 2) and dl >= 0 and dt >= 0
    mass = 8 * dl
    floor = F(98, 100)
    assert 1 - 2 * (high + mass) > floor**2
    a = 4 * (dt + 2 * dl / floor)
    assert a < 1
    drift = a / (1 - a)
    error = mass + drift
    assert F(1, 2) / (floor * (1 - a)) < F(511, 1000)
    # At x=3/2 the lower ratio squared increases with u.
    assert mass < F(1, 4)
    ratio = (1 - F(4, 3) * (low + mass)) / (1 - 2 * low)
    z = F(10022, 10000)
    assert ratio > z**2
    bump = low - mass / 3
    assert bump > 0
    bend = bump / 6 + (z - 1) / 3
    assert bend > F(182, 10**5)
    base = low / 6
    assert error < base
    q = (base + error) / (base - error)
    assert q < F(1038, 1000)
    return dict(
        max_mass_change=float(mass),
        max_log_drift=float(drift),
        max_release_integral_error=float(error),
        min_each_release_integral=float(base - error),
        max_larger_over_smaller=float(q),
        min_clock_ratio=float(z),
        min_bend_radians=float(bend),
    )


def run():
    data = flat_strength.OUT.read_bytes()
    d = json.loads(data, parse_float=F)
    ref = d["conditional_no_offset"]
    elo, ehi = d["relative_action_per_count"]
    plo, phi = ref["flat_area_in_nats"]
    # Enclose rounded calibration inputs outwards before taking ratios.
    w = F(1, 10**12)
    j0 = F(3141592653, 10**9) * (elo - w) / (phi + w)
    j1 = (
        F(3141592654, 10**9)
        * F(5, 2)
        * (ehi + w)
        / ((plo - w) * (ref["radius_ratio_lower"] - w))
    )
    low, high = F(657738, 10**8), F(1692114, 10**8)
    assert 0 < j0 < j1 < F(1, 2)
    assert low < j0 * (1 - j0) * 128 / 129 and j1 - j1**2 / 2 < high
    allowance = F(1, 10**6)
    return dict(
        source=json.loads(data)["source"],
        flat_strength_sha256=sha256(data).hexdigest(),
        conditional_u=[float(low), float(high)],
        assumed_length_and_echo_errors=float(allowance),
        if_both_pass=bounds(low, high, allowance, allowance),
        measured_radial_length=None,
        measured_radial_echo=None,
        measured_acceleration=None,
        measured_bend=None,
        measured_clock_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
