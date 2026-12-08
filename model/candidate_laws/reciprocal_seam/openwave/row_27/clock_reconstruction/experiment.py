"""Replay the clock reconstruction and score forecasts against withheld queries."""

import argparse
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from .decoder import decimal_band, probability_band, reconstruct

HERE = Path(__file__).resolve().parent


def indexed(rows):
    by_id = {row["id"]: row for row in rows}
    if not rows or len(rows) != len(by_id):
        raise ValueError("Empty cohort or duplicate clock record")
    return by_id


def read_observations(data):
    error = data["probability_allowance"]
    return {key: reconstruct(row["initial"], row["final"], error)
            for key, row in indexed(data["cohorts"]).items()}


def forecast_singlet(coefficient, initial, terminal_flux, error):
    # No terminal singlet or quadrature enters this forecast.
    e0 = probability_band(initial["phase"], error)
    p0 = probability_band(initial["flux"], error)
    pt = probability_band(terminal_flux, error)
    drop = (p0[0]-pt[1], p0[1]-pt[0])
    changes = [Fraction(str(c))*d for c in coefficient for d in drop]
    return decimal_band(max(0, e0[0]+min(changes)), min(1, e0[1]+max(changes)))


def overlaps(left, right):
    return left[0] <= right[1] and right[0] <= left[1]


def score(observations, key):
    readings = read_observations(observations)
    rows = indexed(observations["cohorts"])
    settings = indexed(key["cohorts"])
    if rows.keys() != settings.keys():
        raise ValueError("Observation and setting IDs differ")
    error = Fraction(str(observations["probability_allowance"]))
    coefficients = sorted({setting["lambda"] for setting in settings.values()})
    resolved = 0
    widths = []
    phase_widths = []
    for name, result in readings.items():
        setting = settings[name]
        if rows[name]["owner"] != setting["owner"]:
            raise ValueError(f"{name}: endpoint mismatch")
        n, d = setting["exposure_over_pi"]
        if result["status"] != "resolved":
            if n != 0:
                raise ValueError(f"{name}: moving cohort unresolved")
            continue
        lam = setting["lambda"]
        band = result["coefficient"]
        if n == 0 or [c for c in coefficients if band[0] <= c <= band[1]] != [lam]:
            raise ValueError(f"{name}: failed to distinguish the enrolled generators")
        turns = (math.hypot(1, lam) * n / (2*d)) % 1
        arcs = result["phase_turns_mod_one"]
        if not any(lo <= angle <= hi for lo, hi in arcs for angle in (turns, turns+1)):
            raise ValueError(f"{name}: booked circuit phase outside the observed arcs")
        resolved += 1
        widths.append(band[1]-band[0])
        phase_widths.append(sum(hi-lo for lo, hi in arcs))

    calibration = {}
    for name, setting in settings.items():
        if setting["suite"] == "archive" and setting["exposure_over_pi"] == [1, 2]:
            group = setting["preparation"]
            if group in calibration:
                raise ValueError(f"{group}: ambiguous calibration cohort")
            calibration[group] = name
    forecasts = []
    short_drops = []
    for name, setting in sorted(settings.items()):
        if setting["suite"] != "crossed" or setting["exposure_over_pi"][0] == 0:
            continue
        training = calibration[setting["preparation"]]
        row = rows[name]
        band = forecast_singlet(readings[training]["coefficient"], row["initial"], row["final"]["flux"], error)
        reference = forecast_singlet([-.5, -.5], row["initial"], row["final"]["flux"], error)
        observed = row["final"]["phase"]
        measured_band = probability_band(observed, error)
        if not overlaps(band, measured_band):
            raise ValueError(f"{name}: withheld singlet query misses its forecast")
        reference_excluded = not overlaps(reference, measured_band)
        if reference_excluded != (setting["lambda"] != -.5):
            raise ValueError(f"{name}: incorrect reference-clock discrimination")
        if setting["exposure_over_pi"] == [1, 3]:
            initial_flux = probability_band(row["initial"]["flux"], error)
            final_flux = probability_band(row["final"]["flux"], error)
            drop_lower = initial_flux[0]-final_flux[1]
            if drop_lower <= Fraction(1, 9):
                raise ValueError(f"{name}: recorded short-exposure contrast misses its design margin")
            short_drops.append(drop_lower)
        gap = max(0, measured_band[0]-Fraction(str(reference[1])), Fraction(str(reference[0]))-measured_band[1])
        forecasts.append({"id": name, "training_id": training, "predicted": band,
                          "withheld_singlet": observed, "reference_excluded": reference_excluded,
                          "lower_gap_to_reference": decimal_band(gap, gap)[0],
                          "observed_center_in_forecast": band[0] <= observed <= band[1]})

    wraps = {}
    for owner in sorted({s["owner"] for s in settings.values()}):
        controls = {tuple(s["exposure_over_pi"]): name for name, s in settings.items()
                    if s["owner"] == owner and s["suite"] == "wrap"}
        first, mirror, extra = (controls[t] for t in ((1, 3), (5, 3), (7, 3)))
        for field in ("flux", "phase", "phase_y"):
            query = [probability_band(rows[name]["final"][field], error) for name in (first, mirror, extra)]
            if not overlaps(query[0], query[2]) or overlaps(query[0], query[1]) != (field != "phase_y"):
                raise ValueError(f"Owner {owner}: winding or handedness control failed for {field}")
        wraps[str(owner)] = {"first": first, "reflected": mirror, "extra_turn": extra}
    if (len(rows), resolved, len(forecasts), len(short_drops), len(wraps)) != (42, 38, 12, 6, 2):
        raise ValueError("Incomplete fixed observer panel")
    return {"readings": readings, "resolved": resolved, "unresolved": len(rows)-resolved,
            "largest_coefficient_interval_width": round(max(widths), 8),
            "largest_phase_set_width_in_turns": round(max(phase_widths), 8),
            "minimum_short_exposure_drop_lower_bound": decimal_band(min(short_drops), max(short_drops))[0],
            "held_out_singlet_forecasts": forecasts, "winding_controls": wraps}


def run():
    paths = [HERE/name for name in ("observations.json", "scoring.json")]
    blobs = [p.read_bytes() for p in paths]
    return {"schema": "oph.row27.clock-reconstruction.v1",
            "input_sha256": {p.name: hashlib.sha256(b).hexdigest() for p, b in zip(paths, blobs)},
            **score(*(json.loads(b) for b in blobs))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    # With no setting key, a reader can still reconstruct every observation.
    if not args.write and not args.verify:
        print(json.dumps(read_observations(json.loads((HERE/"observations.json").read_bytes())), indent=2))
    else:
        result = run()
        receipt = HERE/"reconstruction.json"
        if args.write:
            receipt.write_bytes((json.dumps(result, indent=2, allow_nan=False)+"\n").encode())
        elif not matches(receipt, result):
            raise SystemExit("Clock reconstruction differs from its stored receipt")
        print(f"{result['resolved']} resolved, {result['unresolved']} unresolved; "
              f"{len(result['held_out_singlet_forecasts'])} withheld singlet forecasts")
