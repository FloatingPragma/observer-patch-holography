"""A conditional Level-202 bound from a stellar clock and a local rate."""

import json
from math import atanh, pi, sqrt, tanh
from pathlib import Path

from . import census

OUT = Path(__file__).with_suffix(".json")
MPC_KM = 3.0856775814913673e19
UNIT = MPC_KM / 3.15576e16  # inverse Gyr in km/s/Mpc
ELL_RADIUS = 0.000018e-35
# Published marginal summaries, with provenance in stellar_clock.md.
STARS = {"2603.04872": (13.61, 0.25, 0.23), "2503.19481": (13.39, 0.10, 0.23)}
LOCAL = {
    "2607.24443 Eq8": (73.264, 0.806),
    "2607.24443 complete": (73.139, 0.791),
    "2607.24443 DES covariance": (73.175, 0.854),
    "2607.24443 median": (72.991, 0.825),
    "2510.23823 Eq1": (73.50, 0.81),
}


def vacuum(ell=float(census.ELL)):
    radius = ell * sqrt(census.CELLS * float(census.PIXEL) / (4 * pi))
    return float(census.C) * MPC_KM / radius


def years_limit(rate, v):
    """Upper limit on time since any regular earlier epoch, in Gyr."""
    if not rate > v > 0:
        raise ValueError("requires positive residual density")
    return 2 * UNIT / (3 * v) * atanh(v / rate)


def compare(rate, age, v):
    years = years_limit(rate, v)
    ceiling = v / tanh(1.5 * age * v / UNIT)
    return dict(
        rate=rate,
        age=age,
        max_Gyr=years,
        max_rate=ceiling,
        excess_rate=rate - ceiling,
        mean_index_ceiling=years / age,
    )


def report():
    primary = census.shared()
    ell = float(census.ELL)
    v = vacuum()
    vmax = vacuum(ell - 2 * ELL_RADIUS)
    h, _ = LOCAL["2607.24443 Eq8"]
    age, stat, syst = STARS["2603.04872"]
    older, s_old, b_old = STARS["2503.19481"]
    panels = {
        paper: compare(rate - 2 * error, age - 2 * (stat + syst), vmax)
        for paper, (rate, error) in LOCAL.items()
    }
    # Worst corner for exclusion over all listed rate and age boxes.
    hmin = min(x["rate"] for x in panels.values())
    tmin = min(t - 2 * (s + b) for t, s, b in STARS.values())
    lo, hi = vmax, hmin
    for _ in range(48):
        mid = (lo + hi) / 2
        if years_limit(hmin, mid) < tmin:
            lo = mid
        else:
            hi = mid
    return dict(
        primary=primary,
        stellar_Gyr=STARS,
        local_km_s_Mpc=LOCAL,
        vacuum=v,
        centre=compare(h, age, v),
        twice_width=panels,
        older_analysis=compare(hmin, older - 2 * (s_old + b_old), vmax),
        at_lowest_rate=dict(
            min_required_vacuum=mid, max_horizon_area_ratio=(vmax / mid) ** 2
        ),
        level201_lower=2 * vacuum(ell + 2 * ELL_RADIUS),
        max_local_rate=max(r + 2 * e for r, e in LOCAL.values()),
        cmb_control=compare(67.4, age, v),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
