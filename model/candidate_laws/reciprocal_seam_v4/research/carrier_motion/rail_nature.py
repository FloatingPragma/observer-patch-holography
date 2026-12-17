"""Calibrate a physical target, then test the record and geometry transfers."""

import json
from math import asinh, log, pi, sqrt

import numpy as np

from .rail_motion import read
from .registration import HERE, digest

# SI and Planck 2018 base flat LCDM. Marginal sensitivity ranges, not a joint fit.
C = 299792458
LP = 1.616255e-35
DLP = 0.000018e-35
MPC = 1e6 * 648000 / pi * 149597870700
GYR = 31557600 * 10**9
CELLS = 20 * 4**202
AREA = 1.6309682414


def calibration(step):
    def rate(h, omega):
        return h * 1000 / MPC * sqrt(1 - omega)

    def required(H, l):
        return 4 * pi * (C / (H * l)) ** 2 / CELLS

    H = rate(67.4, 0.315)
    Hl, Hu = rate(66.9, 0.322), rate(67.9, 0.308)
    req = [required(Hu, LP + DLP), required(Hl, LP - DLP)]
    R = LP * sqrt(CELLS * AREA / (4 * pi))
    screen = C / R
    assert req[0] < AREA < req[1]
    a, b = step
    # k is the fitted exponent per modular unit. Matching k ds = H dt.
    echo = [4 * pi * a / Hu / GYR, 4 * pi * b / Hl / GYR]
    direct = [4 * pi * s / screen / GYR for s in step]
    age = 13.797 + 0.023
    assert echo[0] > age
    cap = age / (5 * echo[0])
    # A separate physical clock test, gradient magnitudes in fractional shift/mm.
    g = 9.8
    shift = g * 0.001 / C**2
    measured = [(9.8 - 2.3) * 1e-20, (9.8 + 2.3) * 1e-20]
    assert measured[0] < shift < measured[1]
    return {
        "references": [
            "https://physics.nist.gov/cuu/Constants/Table/allascii.txt",
            "https://arxiv.org/abs/1807.06209",
            "https://arxiv.org/pdf/1807.06209#page=15",
            "https://doi.org/10.1038/s41586-021-04349-7",
            "https://arxiv.org/abs/1505.04753",
        ],
        "vacuum_rate_target_s": H,
        "marginal_box_s": [Hl, Hu],
        "required_P": required(H, LP),
        "P_box": req,
        "supplied_P": AREA,
        "cell_count": CELLS,
        "horizon_m": R,
        "H202_s": screen,
        "horizon_entropy_bits": CELLS * AREA / (4 * log(2)),
        "present_acceleration_over_H0_squared": 1 - 1.5 * 0.315,
        "transition_redshift": (2 * (1 - 0.315) / 0.315) ** (1 / 3) - 1,
        "dust_vacuum_age_check_Gyr": 2
        * asinh(sqrt((1 - 0.315) / 0.315))
        / (3 * H * GYR),
        "age_sensitivity_high_Gyr": age,
        "direct_A_echo_Planck_box_Gyr": echo,
        "direct_A_echo_screen_Gyr": direct,
        "max_fraction_if_past_10": cap,
        "proper_seconds_per_modular_unit_per_A_echo_second": [1 / (2 * b), 1 / (2 * a)],
        "k_per_2pi_per_A_echo_second": [Hl / (4 * pi * b), Hu / (4 * pi * a)],
        "lab_gradient_target_abs_per_mm": shift,
        "lab_clock_interval_per_mm": measured,
        "area_per_entropy_nat_m2": 4 * LP**2,
    }


def budget(row):
    # G,A,B,J are the four vertices of the reference tetrahedron.
    # One distinguishable sharp placement at G through F, no extra payload.
    p = np.array(row["probabilities"])[2]
    indices = [0, 1, 2, 7]
    other = [k for k in range(11) if k not in indices]
    inside = p[indices]
    outside = sum(p[other])
    e = row["eps"]
    lo = np.r_[inside - e, outside - 4 * e]
    hi = np.r_[inside + e, outside + 4 * e]
    assert np.all(lo > 0)

    def h(x):
        return -x * log(x)

    cap = log(11)
    Q0 = 7 / 11 * log(7)
    S0 = cap - Q0
    low = sum(min(h(a), h(b)) for a, b in zip(lo, hi, strict=True))
    high = sum(h(min(max(1 / np.e, a), b)) for a, b in zip(lo, hi, strict=True))
    change = [low - S0, high - S0]
    loss = [Q0 - hi[-1] * log(7), Q0 - lo[-1] * log(7)]
    assert 0 < change[0] < change[1] < loss[0]
    return {
        "reference_S": S0,
        "reference_Q": Q0,
        "ceiling": cap,
        "report": list(inside) + [outside],
        "entropy_gain_nats": change,
        "exterior_loss_nats": loss,
        "minimum_slack_nats": loss[0] - change[1],
        "threshold_area_m2_if_no_other_loss": 4 * LP**2 * change[0],
        "unchanged_exterior_alphabet": 7,
    }


def trajectory(row, matched):
    # Both releases use the same calibrated receiver and matched stops.
    # Use counted coordinates with private permutations opened after reconstruction.
    z = matched["geometry"]
    X = np.array(z["sites"])[np.argsort(matched["reserved"]["home_key"])]
    Y = z["means"] - np.array(row["probabilities"]) @ X
    radius = (
        z["mean_radius"]
        + z["position_radius"]
        + row["eps"] * np.linalg.norm(X - X.mean(0), axis=1).sum()
    )
    dist = np.linalg.norm(Y, axis=1)
    drops = dist[:-1] - dist[1:]
    ratio = (drops[1] - 2 * radius) / (drops[0] + 2 * radius)
    # A constant symmetric tide in nonrotating axes requires symmetric two-date products.
    A = Y[1:-1]
    B = Y[:-2] + Y[2:]
    T = A @ B.T
    err = radius * (
        np.linalg.norm(B, axis=1) + 2 * np.linalg.norm(A, axis=1)[:, None] + 2 * radius
    )
    violation = abs(T - T.T) - err - err.T
    assert ratio > 1.61 and drops[0] > 2 * radius and violation[0, 2] > 0.896
    return {
        "relative_means": Y.tolist(),
        "range": dist.tolist(),
        "radius": float(radius),
        "convex_min_duration_ratio": float(ratio),
        "constant_tide_gap_1_3": float(violation[0, 2]),
    }


def make():
    m, t, c = map(read, ("rail_motion", "rail_match", "rail_proper"))
    assert m["guide"] == t["source"]["guide"] == c["source"]["guide"]
    target = calibration(c["modular_step"])
    return {
        "scope": "Physical inputs first. Separate measurements of alphabet slack and relative means. No proper area or freely falling trajectory presumed.",
        "source": t["source"],
        "inputs": {
            f + ".json": digest(HERE / (f + ".json"))
            for f in ("rail_motion", "rail_match", "rail_proper")
        },
        "nature": target,
        "capacity": {h: budget(m["panels"][h]) for h in "PQ"},
        "relative_tracks": {
            k: trajectory(m["panels"][k[0]], r) for k, r in t["panels"].items()
        },
        "joint_sampling_failure_upper": m["failure_upper"]
        + t["failure_upper"]
        + c["sampling_failure_upper"],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
