"""Conditional enclosed mass surplus for the two matched contact histories."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
INPUT = OUT.with_name("lag_reserve.json")
PIN = "5a3c1f83d8213e814a2c8d89ce1d0f15c251ca7687a572ae31cd6b8cc6742f24"
DIMS = (15, 24, 15, 24, 15, 15, 24, 15, 24, 21)


def log_bounds(x):
    # 1 <= x <= 2. Expand 2 atanh((x-1)/(x+1)) and bound by a geometric tail.
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    low = 2 * sum(z**n / n for n in range(1, 28, 2))
    return low, low + 2 * z**29 / (29 * (1 - z * z))


def entropy(weights):
    lo2, hi2 = log_bounds(Q(2))
    low = high = Q(0)
    for w, d in zip(weights, DIMS, strict=True):
        p = Q(w, sum(weights))
        assert p > 0
        v = d / p
        n = 0
        while v >= 2:
            v /= 2
            n += 1
        a, b = log_bounds(v)
        low += p * (a + n * lo2)
        high += p * (b + n * hi2)
    return low, high


def same_total():
    # Exact matched volume using inverse radial slopes polynomial in x=r/rim.
    a, b = Q(8, 1000), Q(800416, 10**8)

    def mass(h):
        return (1 - 1 / (1 + h) ** 2) / 2

    k = mass(b) / mass(a)
    c = Q(35, 6) * (k**3 * (1 + 3 * a / 5) - 1 - 3 * b / 5)
    assert k > 1 and 0 < c < 3 * b / 2
    assert max(1 + a, 1 + (b + c) ** 2 / (4 * c)) < Q(100, 99)
    assert Q(333, 106) * (k**2 - 1) > Q(3229, 10**6)
    r = Q(3, 4)
    gap = r * (mass(b * r * r + c * r * r * (1 - r * r)) - mass(a * (r / k) ** 2))
    assert gap > Q(164, 10**5)
    return dict(
        a=str(a),
        b=str(b),
        c=str(c),
        R_A=str(k),
        R="1",
        M_A=str(k * mass(a)),
        M_B=str(mass(b)),
    )


def read():
    raw = INPUT.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    data = json.loads(raw)
    rival = data["through_lag"][2]
    assert rival["rank"] == 8
    assert sum(rival["rival"]) == sum(data["reference"]) == data["scale"]
    la, ha = entropy(data["reference"])
    lb, hb = entropy(rival["rival"])
    low, high = Q(32129507, 10**10), Q(32129508, 10**10)
    assert low < lb - ha <= hb - la < high
    gain = Q(32129, 10**7)
    budget = Q(data["allowance"], data["scale"])
    b = Q(99, 100)
    bound = (gain - budget) * b**3 * Q(113, 355)
    assert low > gain and bound > Q(806, 10**6)
    return dict(
        lag_reserve_sha256=PIN,
        manifest_sha256=data["chart"]["manifest_sha256"],
        gain_interval_nats=[str(low), str(high)],
        gain_floor_nats=str(gain),
        assumed_slack_and_error_limit_nats=str(budget),
        radial_slope_floor=str(b),
        R_peak_mass_difference_lower=str(bound),
        matched_volume_control=same_total(),
        measured_mass_difference=None,
        measured_proper_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
