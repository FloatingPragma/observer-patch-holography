"""Independent check of the Row 9 all-label clock reconstruction."""

import argparse
from copy import deepcopy
from functools import lru_cache
import gzip
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import binom

from bath_only import basis, period


N = 2**32
TAIL = 0.01 / 800_000
GRID_LABELS = 2048
ARM_NAMES = ("excited_parent", "cold_parent", "cut_restored_at_detector", "injected_bath_on_cut")


@lru_cache(maxsize=None)
def binomial(k):
    """Invert binomial tails directly rather than the author beta inverse."""
    left_lo, left_hi, right_lo, right_hi = 0.0, 1.0, 0.0, 1.0
    for _ in range(53):
        center = (left_lo + left_hi)/2
        if binom.sf(k-1, N, center) > TAIL:
            left_hi = center
        else:
            left_lo = center
        center = (right_lo + right_hi)/2
        if binom.cdf(k, N, center) < TAIL:
            right_hi = center
        else:
            right_lo = center
    return left_lo, right_hi


def probability(k, pad):
    a, b = binomial(k)
    return max(0.0, a - pad - 2e-11), min(1.0, b + pad + 2e-11)


def band_calibration(n, panel, checked):
    phases, oscillator_vectors, _ = basis(period(n, .125, .125, cut=False))
    last = oscillator_vectors[-1]
    np.testing.assert_allclose(np.vdot(last, last).real, 1, atol=2e-13, rtol=0)
    np.testing.assert_allclose(
        phases, checked["positive_phase_centers"], atol=checked["phase_radius"], rtol=0,
    )
    inner, outer = (v/10 for v in panel["parent_clock"]["parent_phase_interval"])
    assert 0 < phases[0] < inner < outer < phases[1]
    labels = [j for j in range(1, GRID_LABELS//2) if 2*pi*j/GRID_LABELS < inner]
    assert labels == panel["full_positive_diagonal_bins"] == [p["bin"] for p in checked["bins"]]
    timer = np.arange(GRID_LABELS)[:, None]
    numerical = []
    for row in checked["bins"]:
        phase = 2*pi*row["bin"]/GRID_LABELS
        response = np.abs(np.exp(1j*timer*(phase-phases)).mean(axis=0))**4
        light, bright = float(response[0]), float(np.linalg.norm(last[1:]*response[1:]))
        assert row["light_response"][0] - 2e-13 <= light <= row["light_response"][1] + 2e-13
        assert bright <= row["bright_response_upper"] + 2e-13
        numerical.append({"bin": row["bin"], "light_gain_direct": light,
                          "bright_amplitude_direct": bright,
                          "published_bright_amplitude_bound": row["bright_response_upper"]})
    return numerical


def arm(bank, calibration, opening, allowance, read):
    counts = np.asarray(bank["count_banks"][read]["counts_from_algebraic_law"], dtype=np.int64)
    assert counts.shape == ((2 if read == "parent_only" else 1), 3, 9)
    assert counts.sum() == N
    pad = bank["count_banks"][read]["signed_roundoff_and_probability_difference_l1"]
    parent_upper = probability(int(counts[0].sum()), pad)[1]
    denominator = sqrt(parent_upper)
    low, high = 0.0, denominator
    for i, label in enumerate(calibration):
        gain_low, gain_high = label["light_response"]
        p_low, p_high = probability(int(counts[0, 1, 2*i]), pad)
        e = denominator*(opening+label["bright_response_upper"]) + allowance + 2e-12
        low = max(low, (sqrt(p_low)-e)/gain_high)
        if gain_low > 0:
            high = min(high, (sqrt(p_high)+e)/gain_low)
    if low > high + 1e-14:
        raise ArithmeticError("Observed all-label constraints have no common incident amplitude")
    return (max(0., low**2*sum(m["light_response"][0]**2 for m in calibration)-2e-13),
            min(1., high**2*sum(m["light_response"][1]**2 for m in calibration)+2e-13))


def arm_excess(group, calibration, opening, read):
    limits = {}
    for name in ARM_NAMES:
        original = group["common_tape_per_arm"][name]
        limits[name] = arm(original, calibration, opening, original["amplitude_allowance"], read)
    return limits[ARM_NAMES[0]][0] - max(limits[name][1] for name in ARM_NAMES[1:3])


def run(packet):
    source = json.loads(gzip.decompress((packet / "clock_resolution/results.json.gz").read_bytes()))
    checked = json.loads((packet / "full_band/results.json").read_bytes())
    meter = json.loads((packet / "parent_preparation/records.json").read_bytes())["native_parent_meter"]
    allowance = meter["per_exchange_and_later_event_probability_allowance"]
    assert [(v["rail"], v["exchange"], v["probability_from_lower_parent"])
            for v in meter["four_initial_records"]] == [(z, s, .25) for z in (1, -1) for s in (1, -1)]
    maxima, minima, calibration_cross_checks = [], [], {}
    for n, panel in source["panels"].items():
        check = checked["lengths"][n]
        calibration = check["calibration"]["bins"]
        calibration_cross_checks[n] = band_calibration(int(n), panel, check["calibration"])
        for case in check["cases"]:
            mouth = panel["apertures"][str(case["mouth_dimers"])]
            group = mouth["holds"][str(case["periods_per_dimer"])][case["bath"]]
            transfer = mouth["native_aperture"]["physical_transfer"]
            opening = transfer/(1+sqrt(1-transfer)) + 2e-12
            heard = arm_excess(group, calibration, opening, "parent_only")/2 - 2*allowance
            unheard = arm_excess(group, calibration, opening, "omitted_parent")
            minima.append(heard)
            maxima.append(unheard)
            assert abs(heard - case["readouts"]["parent_only"]["lower_per_original_rail_and_exchange_launch"]) < 2e-13
            assert abs(unheard - case["readouts"]["omitted_parent"]["hot_minus_largest_control_lower"]) < 2e-13
    panel = source["panels"]["23"]
    mouth = panel["apertures"]["2"]
    negative = deepcopy(mouth["holds"]["4"]["connected_bath_with_first_link_cut"])
    counts = negative["common_tape_per_arm"]["excited_parent"]["count_banks"]["parent_only"]["counts_from_algebraic_law"][0][1]
    for index in (0, 2, 4, 6):
        counts[index+1] += counts[index]
        counts[index] = 0
    transfer = mouth["native_aperture"]["physical_transfer"]
    opening = transfer/(1+sqrt(1-transfer)) + 2e-12
    mutant = arm_excess(negative, checked["lengths"]["23"]["calibration"]["bins"], opening, "parent_only")
    assert min(minima) > 0 and max(maxima) <= 0 and mutant <= 0
    return {"independent_calibration_rows": calibration_cross_checks,
            "smallest_heralded_excess_after_native_allowance": min(minima),
            "largest_omitted_parent_lower": max(maxima),
            "rejection_preserving_counts_mutant_excess_before_heralding": mutant,
            "exposed_positive_setups": len(minima)}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("packet", type=Path)
    print(json.dumps(run(cli.parse_args().packet.resolve()), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
