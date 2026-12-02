"""Test central echo phases and a three-mode radial ranging control."""

import argparse
from hashlib import sha256
import json
from math import acos, asin, log, pi, sqrt
from pathlib import Path

import numpy as np

from ...openwave.row_30.cross_level import RUNS, central_reads, require
from ..clocks.audit import SWING
from .tag_depth import measure as replay_tags


HERE = Path(__file__).resolve().parent


def echo_readout():
    replay = replay_tags()
    instrument = HERE.parents[1] / "openwave/row_28"
    survey = json.loads((instrument / "beacon_area/results.json").read_text())
    clocks = json.loads((instrument / "waist_test/results.json").read_text())["level202_certified_window"]
    folder = RUNS / "level202-r3000"
    release = json.loads((folder / "level202-central.json").read_text())
    require(survey["matched_echo_transcript_sha256"] == replay["tag_transcript_sha256"]
            and clocks["input_digest"] == release["journal_file_sha256"] == replay["journal_sha256"],
            "Central clock, tag or journal differs")
    reads = central_reads(folder / release["journal"], release, max_version=16)
    returns = {owner: shell["return_version"] for shell in survey["all_echo_shells"]
               for owner in shell["responder_offsets"]}
    # The input and held sets of timestamps are disjoint. Work directly on
    # wrapped phase so no intermediate held timestamp is used to infer winding.
    arrival_taps = (1, 3, 5, 7)
    held_taps = tuple(2 * v for v in arrival_taps)
    hand = clocks["added_local_clock_readout"]
    shots = hand["preparations_per_axis"]
    counts = np.asarray(hand["click_counts_by_version"])
    rates = counts / shots - 1 / 6
    phases = np.arctan2(rates[:, 1], rates[:, 0])
    n_bins = 2 * (1 + len(arrival_taps) + len(held_taps))
    prob_error = sqrt(log(2 * n_bins / .01) / (2 * shots))
    phase_error = asin(sqrt(2) * prob_error / SWING)
    panels = []
    for tap, held in zip(arrival_taps, held_taps, strict=True):
        sources = sorted(o for o, entry in reads.items() if entry == (tap, 0, 1))
        require(sources and all(returns.get(o) == held for o in sources), "Different same-ingress tag cohort")
        forecast = 2 * phases[tap] - phases[0]
        error = float(np.angle(np.exp(1j * (phases[held] - forecast))))
        require(abs(error) < 4 * phase_error, "Held tagged return has inconsistent hand phase")
        panels.append({"first_read_version": tap, "held_tag_return_version": held,
                       "origins": sources, "held_clock_clicks_cos_sin": counts[held].tolist(),
                       "phase_prediction_error_radians": round(error, 8)})
    return {
        "central_offset": replay["central_observer_offset"], "central_journal_sha256": replay["journal_sha256"],
        "tag_transcript_sha256": replay["tag_transcript_sha256"],
        "same_ingress_slot": 0, "same_sharp_load": 1, "distinct_held_clock_timestamps": len(panels),
        "clocked_tag_panels": panels, "matched_clock_preparations_per_axis": shots,
        "simultaneous_99_phase_residual_allowance_radians": round(4 * phase_error, 8),
        "scope": "The central sharp journal supplies one initial load per named origin. The added tag service returns on the same repair dependencies, and the added hand receives one local pulse per productive commit. The doubled first-arrival phase relative to launch predicts the held return phase. Sources at the same return version share one clock reading. This clock response identifies service delay; the frequencies of radiation from different sources remain unmeasured.",
    }


def peak_interval(first, second, error, gains):
    # Convert observed harmonics to coefficients before the calibrated detector response.
    u, v = first / gains[0], second / gains[1]
    ul, uh = (first - error) / gains[0], (first + error) / gains[0]
    vl, vh = (second - error) / gains[1], (second + error) / gains[1]
    require(ul > 0, "First harmonic does not resolve a positive source amplitude")
    ratios = [b / a for a in (ul, uh) for b in (vl, vh)]
    lower, upper = max(-2, min(ratios)), min(2, max(ratios))
    require(lower <= upper, "No point-source range satisfies the first two harmonic bounds")
    range_interval = [acos(upper / 2) / pi, acos(lower / 2) / pi]
    min_sq = 0 if vl <= 0 <= vh else min(vl**2, vh**2)
    third_interval = [gains[2] * (min_sq / uh - uh), gains[2] * (max(vl**2, vh**2) / ul - ul)]
    return acos(v / (2 * u)) / pi, range_interval, gains[2] * (v**2 / u - u), third_interval


def product_control():
    # The angular profile is the same constant mode for both preparations.
    # A localized, initially stationary displacement projected on three
    # Dirichlet radial modes has signed coefficients B sin(n pi r/L).
    gains = np.array([.55, .40, .35])
    modes = np.arange(1, 4)
    phases = np.arange(64) * (2 * pi / 64)
    basis = np.cos(phases[:, None] * modes)
    shots = 524_288
    rng = np.random.Generator(np.random.PCG64(2026120219))
    # Orthogonal projection gives weight 4 cos(n phase)/32 for each
    # estimated harmonic from a half-grid. Six simultaneous estimates
    # (two preparations x [two training, one held coefficient]).
    error = sqrt(4 * log(2 * 6 / .01) / (32 * shots))
    controls = []
    for position, brightness in ((.28, .15), (.63, .21)):
        amplitudes = brightness * gains * np.sin(pi * modes * position)
        probability = (1 + basis @ amplitudes) / 2
        require(np.all((0 < probability) & (probability < 1)), "Control detector is not a probability")
        clicks = rng.binomial(shots, probability)
        signed = 2 * clicks / shots - 1
        first_two = 2 * (basis[::2, :2].T @ signed[::2]) / len(signed[::2])
        held_third = float(2 * np.mean(basis[1::2, 2] * signed[1::2]))
        inferred, bounds, forecast, third_bounds = peak_interval(*first_two, error, gains)
        require(bounds[0] <= position <= bounds[1]
                and third_bounds[0] <= held_third + error and held_third - error <= third_bounds[1],
                "Radial ranging control failed its held harmonic prediction")
        controls.append({"supplied_radius_over_L": position, "supplied_brightness": brightness,
                         "signed_first_two_from_even_times": np.round(first_two, 8).tolist(),
                         "inferred_radius_over_L": round(inferred, 8),
                         "simultaneous_99_range_interval": np.round(bounds, 8).tolist(),
                         "predicted_signed_third": round(forecast, 8),
                         "predicted_99_third_interval": np.round(third_bounds, 8).tolist(),
                         "held_signed_third_from_odd_times": round(held_third, 8),
                         "detector_counts_sha256": sha256(clicks.astype("<u8").tobytes()).hexdigest()})
    require(controls[0]["simultaneous_99_range_interval"][1] < controls[1]["simultaneous_99_range_interval"][0],
            "The control has not resolved both source ranges")
    return {
        "model": "One constant angular channel of the OPH radial Dirichlet product. A three-mode bandpass and a calibrated signed field detector share a launch/phase reference. These gains can be realized by measuring the boundary normal derivative with a known band response (the derivative of mode n at zero is n*pi/L). One projected point excitation is launched per preparation; each can have an unknown positive brightness. Frequencies 1, 2, 3 in fundamental units occur at either source range. Amplitude ratios after gain correction determine fractional position relative to the supplied interval endpoint. Identifying that endpoint with a v3 observer requires a separate calibration.",
        "detector_mode_gains": gains.tolist(), "times_per_control": 64, "preparations_per_time": shots,
        "simultaneous_99_amplitude_error": round(error, 8), "controls": controls,
        "rule": "For x=pi*r/L the corrected ratio q=b2/b1=2*cos(x) fixes r/L. The held ratio b3/b1=q^2-1 then has no free source parameter. The interpretation needs known wave dynamics, detector gains, a coherent localized preparation and a common angular channel. Distinct radial frequencies by themselves do not locate a source.",
    }


def measure():
    local = json.loads((HERE / "elevation-field.json").read_text())
    tag = echo_readout()
    require(local["central_observer_offset"] == tag["central_offset"]
            and local["journal_file_sha256"] == tag["central_journal_sha256"]
            and local["central_terminal_detector_outcomes"] == 0,
            "The source-sensitive native central material menu has changed")
    return {"schema": "reciprocal-seam-v3.radial-spectrum.v1", "level202_clocked_tags": tag,
            "central_native_terminal_material_outcomes": local["central_terminal_detector_outcomes"],
            "calibrated_radial_field_control": product_control()}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = measure()
    if args.verify:
        require(result == json.loads((HERE / "radial-spectrum.json").read_text()), "Different spectral receipt")
    else:
        print(json.dumps(result, indent=2))
