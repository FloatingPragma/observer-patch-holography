"""Sharp negative entropy-slope bound at a fixed number of recorded answers."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

from . import low_inner

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**9


def pi_bounds():
    # Machin's formula and alternating arctangent remainders.
    def angle(d, n):
        return sum(F((-1) ** j, (2 * j + 1) * d ** (2 * j + 1)) for j in range(n))

    return (
        16 * angle(5, 12) - 4 * angle(239, 13),
        16 * angle(5, 13) - 4 * angle(239, 12),
    )


def threshold(b):
    """Outward bounds for b exp(1+b) for positive b."""
    x = 1 + b
    assert 0 < x < 6 and b > 0
    y = sum(x**j / factorial(j) for j in range(32))
    return b * y, b * (y + x**32 / factorial(32) / (1 - x / 33))


def enclose(low, high):
    assert low <= high
    return [int(low * UNIT // 1), int(-(-high * UNIT // 1))]


def read():
    raw = low_inner.OUT.read_bytes()
    source = json.loads(raw)
    assert source["line"] == 2
    v = source["trials"]["low"]["odds"][0][1]
    radius = source["ideal_error_units"]
    lo, hi = [F(1, 3) - F(v + offset, source["unit"]) for offset in (radius, -radius)]
    # At z=L/τ=1, cost of the held direction at outer radius 3L.
    a, b = pi_bounds()
    need_lo, need_hi = [F(17, 12) * pi**2 * delta for pi, delta in ((a, lo), (b, hi))]
    assert need_lo > F("3.3189") and need_hi < F("3.319")
    lower, upper = F("3.29617501"), F("3.29617502")
    assert threshold(lower)[1] < 242 < threshold(upper)[0]
    assert 249 < threshold(need_lo)[0] and threshold(need_hi)[1] < 250
    assert upper / need_lo < F(".993152")
    return dict(
        chart=source["chart"],
        calibration_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        inner_drop=enclose(lo, hi),
        required_downward_slope=enclose(need_lo, need_hi),
        max_downward_slope_243=enclose(lower, upper),
        limiting_ratio=enclose(lower / need_hi, upper / need_lo),
        minimum_alphabet_at_unit_speed=251,
        proper_speed=None,
        proper_volume=None,
        gravitational_constant=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
