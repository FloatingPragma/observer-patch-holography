"""Test a same-link pulse reading against an external impedance scale.

No SI value enters the field update, channel counts or energy bound.
"""

import itertools
import json
from fractions import Fraction as F
from math import asin, atan2, hypot, lcm, log, pi, sqrt

import numpy as np

from . import dial_field as d
from .registration import HERE, digest

COUNTS = HERE / "dial_current.json"
STEP = F(1, 3)
KAPPA = 18
THIRDS = 3
FACTOR = STEP * THIRDS**2 / (2 * KAPPA)


def measure():
    """Recover hG/e² from one integrated phase response per channel."""
    data = json.loads(COUNTS.read_bytes())
    raw = data["transport"]
    low, high, n = raw["settings"]
    count = raw["copies"]
    banks = []
    for row in raw["banks"]:
        x, y, z, w = row["fringes"]
        width = atan2(w - y, x - z)
        eps = asin(2 * sqrt(2) * raw["prob_error"] * count / hypot(x - z, w - y))
        assert len(row["counts"]) == n + 1 and n % 2 == 0
        weights = np.array([1] + [4, 2] * (n // 2 - 1) + [4, 1])
        a = np.asarray(row["counts"])
        scores = (
            4
            * (high - low)
            / (3 * n * count)
            * (weights @ (a[:, [3, 5]] - a[:, 1, None]))
        )
        err = 8 * raw["prob_error"] * (high - low) + raw["quadrature_error"]
        banks.append(
            {
                "entry": row["entry"],
                "width": width,
                "width_error": eps,
                "integral": float(scores[0]),
                "error": err,
                "weakened_ratio": float(scores[1] / width),
            }
        )
    ref = banks[0]
    assert (
        abs(ref["width"] - banks[1]["width"])
        <= ref["width_error"] + banks[1]["width_error"]
    )
    width = ref["width"]
    eps = ref["width_error"]
    total = sum(b["integral"] for b in banks)
    spread = sum(b["error"] for b in banks)
    return {
        "manifest": data["manifest_sha256"],
        "inputs_sha256": digest(COUNTS),
        "channels": banks,
        "hG_over_e_squared": total / width,
        "interval": [
            (total - spread) / (width + eps),
            (total + spread) / (width - eps),
        ],
    }


def work():
    """Add one third, hold for n field steps, then withdraw it.
    W is the conserved quadratic reading divided by two. The echo
    determines the net change from two local observations alone.
    """
    src, C, A, m, _ = d.window()
    data = json.loads(d.MOUNT.read_bytes())
    peer = {x: r for x, *r in data["rows"]}
    names = data["sites"]
    ends = list(d.SLOTS) + [(7, 9)]
    indices = [i * 3 + peer[names[i]].index(names[j]) for i, j in ends]
    U = d.components(m[indices], C)
    schur = lcm(*A)
    f = 9 * schur
    weights = schur // np.array(A)
    K = (C.T @ C) * weights
    last = np.zeros_like(U.T, dtype=object)
    now = U.T.astype(object)
    x = np.ones(len(ends), dtype=object)
    costs = {d.NAMES[i] + d.NAMES[j]: [] for i, j in ends}
    for n in range(1, 13):
        # Measure the electric change on the same link at n-1 and n.
        old = x
        x = x * f - ((U * weights) * now.T).sum(1)
        for key, b, a in zip(costs, old, x, strict=True):
            val = 1 - F(int(b) * f + int(a), 2 * f**n)
            assert 0 <= val <= 1
            costs[key].append(str(val))
        last, now = now, 2 * f * now - K @ now - f * f * last
    return src, costs


def end_effect():
    """A deliberately retrospective check on a tempting ratio."""
    data = json.loads((HERE / "dial_field.json").read_bytes())
    x = [F(row[4]) for row in data["receivers"][6]["local_electric_shifts"]]
    dy = [a - b for a, b in itertools.pairwise(x)]
    power = sum(z * z for z in dy)
    ratio = lambda z: (
        2 * FACTOR * sum(a * b for a, b in zip(z, dy, strict=True)) / power
    )
    early = ratio(x[:-1])
    late = ratio(x[1:])
    centre = (early + late) / 2
    assert (
        early - centre == FACTOR and centre == FACTOR * (x[0] ** 2 - x[-1] ** 2) / power
    )
    return {
        "scope": "Retrospective timing control at X, slot 1, calibration at 5. All 12 samples. The change of electric reading here contains no transported charge.",
        "early": float(early),
        "centred": float(centre),
        "late": float(late),
    }


def travelling_ratio(left, right):
    """Each pair is the complex reflected and transmitted voltage.
    The two receivers can have unequal fixed complex gains."""
    if left[1] == 0 or right[1] == 0:
        raise ValueError("A transmitted amplitude is required on both legs")
    return left[0] / left[1] * right[0] / right[1]


def crossed(readings):
    """Use both independently switched channels at one linear junction.
    Each setting gives a left and a right illumination. Take the
    inclusion-exclusion difference of the four reciprocal products."""
    p00, p10, p01, p11 = (
        travelling_ratio(*readings[k]) for k in ("00", "10", "01", "11")
    )
    return (p11 - p10) - (p01 - p00)


def forecast(transport, alpha, err):
    """Keep the calibrated conductances separate. An open switch
    disconnects its bank. The weakened channels are a nominal control."""
    first, second = transport["channels"]
    width, eps = first["width"], first["width_error"]
    a, b = [r["integral"] for r in (first, second)]
    da, db = [r["error"] for r in (first, second)]
    assert min(a - da, b - db, width - eps) > 0
    current = [
        (a - da) * (b - db) / (width + eps) ** 2,
        (a + da) * (b + db) / (width - eps) ** 2,
    ]
    factors = [
        q["integral"] / width - q["weakened_ratio"] * q["width"] / width
        for q in (first, second)
    ]
    return {
        "scope": "Forecast with independently switched additive shunts, fixed lines and background admittance. Assume the line impedance product equals the square of the vacuum value after geometry calibration. No reflected or transmitted records used.",
        "full_beta": [a / width, b / width],
        "target_mixed_difference": 2 * alpha**2 * a * b / width**2,
        "interval_at_central_alpha": [2 * alpha**2 * z for z in current],
        "interval_if_alpha_varies_one_standard_uncertainty": [
            2 * (alpha - err) ** 2 * current[0],
            2 * (alpha + err) ** 2 * current[1],
        ],
        "weakened_switch_contrast_beta": factors,
        "weakened_to_full_nominal_only": 2 * alpha**2 * factors[0] * factors[1],
        "per_product_error_for_separation_from_zero": 2 * alpha**2 * current[0] / 8,
    }


def area_reference(h):
    """External coefficient only. This assumes the area entropy law,
    and an electron Compton ruler identified separately from gravity."""
    G = 6.67430e-11
    c = 299792458
    mass = 9.1093837139e-31
    ratio = G * mass**2 * 2 * pi / (h * c)
    return {
        "scope": "The electron gravitational coupling and the area per bit under the Bekenstein-Hawking coefficient. No identification of a measured exterior bit or an electron on this registration.",
        "G_m_e_squared_over_hbar_c": ratio,
        "area_per_nat_in_reduced_electron_compton_squares": 4 * ratio,
        "area_per_bit_in_reduced_electron_compton_squares": 4 * log(2) * ratio,
        "dominant_relative_standard_uncertainty": 0.00015 / 6.67430,
        "area_coefficient_source": "https://arxiv.org/pdf/1505.04753#page=4",
    }


def compare():
    transport = measure()
    src, costs = work()
    assert src["manifest_sha256"] == transport["manifest"]
    ceiling = float(FACTOR)
    # 2022 CODATA. Truncated decimal constants marked exact by CODATA
    # are computed from defining SI values, not copied as rounded inputs.
    h = 6.62607015e-34
    e = 1.602176634e-19
    alpha = 7.2973525643e-3
    err = 1.1e-12
    z = 376.730313412
    g0 = 2 * e * e / h
    c = 299792458
    bohr = 5.29177210544e-11
    reduced_compton = 3.8615926744e-13
    atomic_velocity = 2.18769126216e6
    ratios = {
        "electrical": z * g0 / 4,
        "length": reduced_compton / bohr,
        "velocity": atomic_velocity / c,
    }
    # These tabulated forms of the same constant are correlated.
    assert all(abs(x - alpha) < err for x in ratios.values())
    lo, hi = transport["interval"]
    return {
        "source": src,
        "scope": "Conditional work calibration and a foil. The finite single-seam pulse test does not measure a travelling-wave impedance. No impedance of the full construction has been identified.",
        "transport": transport,
        "field_work": costs,
        "largest_measured_ratio": max(
            float(F(x) * FACTOR) for v in costs.values() for x in v
        ),
        "bound_all_waits": ceiling,
        "timing_control": end_effect(),
        "external": {
            "source": "https://physics.nist.gov/cuu/Constants/Table/allascii.txt",
            "edition": "2022 CODATA",
            "alpha": alpha,
            "equivalent_ratios": ratios,
            "c_m_per_s": c,
            "bohr_radius_m": bohr,
            "electron_reduced_compton_m": reduced_compton,
            "atomic_unit_of_velocity_m_per_s": atomic_velocity,
            "gravity": area_reference(h),
            "standard_uncertainty": err,
            "impedance_ohm": z,
            "conductance_quantum_siemens": g0,
            "target_phase_per_e": 4 * pi * alpha,
            "matched_shunt_target_product": 4 * alpha**2,
            "four_switch_settings": forecast(transport, alpha, err),
            "matched_shunt_interval_given_channel_counts_only": [
                (alpha * lo) ** 2,
                (alpha * hi) ** 2,
            ],
            "required_phase_interval_if_using_count_bounds_and_central_alpha": [
                8 * pi * alpha / hi,
                8 * pi * alpha / lo,
            ],
            "one_link_upper_fraction": ceiling / (4 * pi * alpha),
            "two_channel_upper_alpha": hi * ceiling / (8 * pi),
            "regular_extension_contact_over_planck_length_if_one_planck_time_per_write": sqrt(
                3 / (1 + 1 / sqrt(5))
            ),
        },
    }


if __name__ == "__main__":
    print(json.dumps(compare(), indent=1, allow_nan=False))
