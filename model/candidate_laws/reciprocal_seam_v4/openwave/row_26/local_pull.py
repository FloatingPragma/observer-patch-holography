"""Pointwise release control from length and integrated curvature inequalities."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from . import one_echo

OUT = Path(__file__).with_suffix(".json")


def estimates(low, high, dl):
    last = F(3, 2)
    dm = 8 * dl
    assert 0 < low <= high and dl >= 0
    b = high + dm
    floor = 1 - 2 * b
    assert floor > 2 * dm
    sup = dm * (F(10, 3) + 2 * b / floor) / (1 - 2 * dm / floor)
    error = dm + last * sup
    assert error < F(737, 10**5) * low
    z = 1 + (low - error) / 3
    upper = 1 / (1 - (high + error) / (3 * floor))
    assert z > F(100217, 100000) and 1 < upper < F(1006, 1000)
    # I=2(sqrt(8/9) - sqrt(3/4)).
    assert F(94280, 100000) ** 2 < F(8, 9) and F(86603, 100000) ** 2 > F(3, 4)
    bend = (2 * low - error) * 2 * F(94280 - 86603, 100000)
    assert bend > F(201, 100000)
    return dict(
        max_abs_x2p=float(sup),
        max_scaled_error=float(error),
        max_relative_error=float(error / low),
        min_clock_ratio=float(z),
        max_clock_ratio=float(upper),
        min_bend_radians=float(bend),
    )


def run():
    data = one_echo.OUT.read_bytes()
    d = json.loads(data, parse_float=F)
    dl = d["assumed_length_and_echo_errors"]
    assert dl == F(1, 10**6)
    return dict(
        source=json.loads(data)["source"],
        one_echo_sha256=sha256(data).hexdigest(),
        conditional_u=list(map(float, d["conditional_u"])),
        assumed_length_error=float(dl),
        if_annular_bounds_hold=estimates(*d["conditional_u"], dl),
        measured_length=None,
        measured_exterior_curvature=None,
        measured_acceleration=None,
        measured_clock_ratio=None,
        measured_bend=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
