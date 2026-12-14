"""Volume cancellation for two readings of one boundary code, with common area zero."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import phase_capacity as pc
from . import live_source as src

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
ERR = Q(1, 10**6)
VOL = Q(1, 10**4)
B = Q(9, 10)


def inner_code(rho):
    # Launch on 290, pool 290/481/483 before any exchange with outsiders.
    sub = src.o.region(rho, 1, 3)
    tensor = sub.reshape(3, 9, 3, 9)
    mix = np.einsum("abij,ikjl->akbl", pc.channel().reshape((3,) * 4), tensor).reshape(
        27, 27
    )
    H = pc.entropy(sub)
    chi = pc.entropy(mix) - H
    pair = src.o.region(rho, 2, 2)
    assert abs(chi - (np.log(3) + pc.entropy(pair) - H)) < 1e-11
    return [round(H * UNIT), round(chi * UNIT)]


def bounds(outer, inner):
    a, c = outer
    i, j = inner
    lo, hi = c - i - 2 * ERR, c - i + 2 * ERR
    assert min(lo, c - ERR) > 0 and c - j > 2 * ERR
    t0, t1 = (a - c - 2 * ERR) / hi, (a - c + 2 * ERR) / lo
    du = (abs(j - i) + 2 * ERR) / lo
    assert Q(".02992") < t0 < t1 < Q(".02997")
    assert du < Q(".000019")
    kmax = Q("1.015")
    assert 1 + t1 < kmax**2
    reserve = VOL + du / (2 * B)
    dh0 = 4 * B**3 * (t0 / 2 - reserve)
    dh1 = 4 * (kmax * t1 / (2 * B) + reserve)
    assert Q(".0433") < dh0 < dh1 < Q(".0681")
    h = dh0 / kmax
    assert h > Q(".0426")
    # After multiplying the shell clock numerator by x_B, bound per unit L.
    # |x_B-x_A|/L is at most .006 by splitting x_A at 1/2.
    assert 2 * du < Q(".006") and du < Q(".006") ** 2 * Q(".75")
    lam = Q(".01")
    slope = (
        dh0 * (B**2 * (1 - du) / 2 - lam * (1 + t1))
        - (1 - B**2) * (t1 / 2 + Q(".006"))
        - lam * du
    )
    clock = Q(".0064")
    assert slope > 2 * clock + clock**2
    assert h / 2 > Q(".0213") and Q(".13545") * h > Q(".00576")
    assert h * (1 - 7 * lam * kmax**2) * B / 4 > Q(".0082")
    # Clock window with symmetric independent one-count errors at each end.
    constant = Q(4) * 1024**2 / 1023**2
    assert constant < Q("4.01")
    return dict(
        area_contrast=[str(t0), str(t1)],
        inner_drift=str(du),
        compactness=[str(dh0), str(dh1)],
        at_outer_lower=str(h),
        clock_lower_per_fraction=str(clock),
        numerator_floor=str(slope),
    )


def absolute(outer, inner):
    # Additional interpretation: no additive offset.
    a, c = outer
    x0, x1, k = Q(".5779"), Q(".5780"), Q("1.010")
    assert (min(inner) - ERR) / (c + ERR) > x0 * x0
    assert (max(inner) + ERR) / (c - ERR) < x1 * x1
    assert (a + ERR) / (c - ERR) < k * k
    assert (a - ERR) / (c + ERR) > Q("1.0099") ** 2
    dh = Q(".0433")
    excess = dh * (1 - x1) ** 2 / 2 - VOL - (x1 - x0) / B
    length = 1 + excess * B / (k - x0)
    assert length > Q("1.0075")
    # At the actual inner and outer rims, with lambda <= .01.
    lam = Q(".01")
    ha = x1 * (1 - B * B)
    clock = (
        dh * (B * B * (1 / x1 - 1) - lam * k * k)
        - ha * (k - 1)
        - (ha / x0**2 + 2 * lam) * (x1 - x0)
    )
    assert 1 + clock > Q("1.0119") ** 2
    return dict(
        proper_shell_length_ratio_lower=str(length),
        clock_ratio_squared_lower=str(1 + clock),
    )


def volume_loss(z):
    """Lower bounds on the fraction lost, allowing the two volumes to differ."""
    assert z >= 1
    t, du, lam = Q(".02992"), Q(".000019"), Q(".01")
    endpoints = t / 2 - du / (2 * B)
    low, high, k = Q(".5779"), Q(".578"), Q("1.01")
    a = high * (1 - B**2)
    dh0 = (z**2 - 1 + (k - 1) * a + (high - low) * (a / low**2 + 2 * lam)) / (
        B**2 * (1 / high - 1) - lam * k**2
    )
    va0 = (k**3 - low**3) / (3 * B * (1 - high**2))
    # Any offset with a lower bound on the shell/inner proper length ratio.
    ymax = 1 / (1 + B / 2)
    assert 1 - ymax**2 - du > Q(".524")
    dh1 = ((z**2 - 1) / Q(".524") + Q(".19") * Q(".021") + lam * du) / (
        B**2 * (1 - du) / 2 - Q(".0103")
    )
    va1 = Q("1.015") * Q("1.03") / (2 * B)
    # Exact identification of a shared transition with fixed gain.
    dh2 = (Q(".19") * Q(".021") + lam * du) / (B**2 * (1 - du) / 2 - Q(".0103"))
    return [
        (endpoints - dh / (4 * B**3)) / va
        for dh, va in [(dh0, va0), (dh1, va1), (dh2, va1)]
    ]


def read():
    raw = pc.OUT.read_bytes()
    data = json.loads(raw)
    meta, cases = pc.samples()
    assert meta["chart"] == data["chart"]
    measured = {tag: inner_code(cases[tag]) for tag in ("A", "B")}
    inner = [Q(table[1], UNIT) for table in measured.values()]
    outer = [
        Q(data["results"][tag]["full_information"], data["unit"]) for tag in ("A", "B")
    ]
    return dict(
        phase_capacity_sha256=sha256(raw).hexdigest(),
        inner_unit=UNIT,
        inner_entropy_information=measured,
        assumed_information_error=str(ERR),
        assumed_shell_tolerance=str(VOL),
        assumed_slope_floor=str(B),
        affine=bounds(outer, inner),
        zero_offset=absolute(outer, inner),
        clock_upper_if_gain_bound="1.0024",
        loss_lower_zero_half_exact=[str(q) for q in volume_loss(Q("1.0024"))],
        proper_volume_observed=None,
        proper_area_observed=None,
        mass_observed=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
