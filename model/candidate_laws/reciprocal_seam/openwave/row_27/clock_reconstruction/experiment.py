"""Replay the clock reconstruction and score forecasts against withheld queries."""

import argparse
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from tools.strict_json import load, loads
from .decoder import decimal_band, generator_reading, probability_band, reconstruct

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


def marked_preparation(setting):
    owner, flux, coupling = (setting[k] for k in ("owner", "flux_thirds", "coupling"))
    if setting["preparation"] != f"owner:{owner}/flux:{flux}/coupling:{coupling}":
        raise ValueError(f"{setting['id']}: preparation label differs from its marked endpoint or controls")
    return owner, flux, coupling


def forecast_panels(rows, settings, error):
    """Forecast all crossed panels from the calibration visits and target flux alone."""
    calibration = {}
    seen = set()
    forecasts = {}
    for name, setting in settings.items():
        if setting["suite"] == "archive" and setting["exposure_over_pi"] == [1, 2]:
            group = marked_preparation(setting)
            if group in calibration:
                raise ValueError(f"{group}: ambiguous calibration cohort")
            calibration[group] = name
    for name, setting in sorted(settings.items()):
        if setting["suite"] != "crossed" or setting["exposure_over_pi"][0] == 0:
            continue
        group = marked_preparation(setting)
        visit = (*group, tuple(setting["exposure_over_pi"]))
        if visit in seen or group not in calibration:
            raise ValueError(f"{name}: repeated visit or missing matched calibration")
        seen.add(visit)
        training = calibration[group]
        source, target = rows[training], rows[name]
        if (source["owner"], target["owner"]) != (setting["owner"], setting["owner"]):
            raise ValueError(f"{name}: calibration and target must belong to the same endpoint")
        source_flux = probability_band(source["final"]["flux"], error)
        source_singlet = probability_band(source["final"]["phase"], error)
        coefficient, _ = generator_reading(source["initial"], source_flux, source_singlet, error)
        if coefficient is None:
            raise ValueError(f"{training}: unresolved calibration displacement")
        initial, flux = target["initial"], target["final"]["flux"]
        forecasts[name] = {"training_id": training,
                           "predicted": forecast_singlet(decimal_band(*coefficient), initial, flux, error),
                           "reference": forecast_singlet([-.5, -.5], initial, flux, error)}
    enrolled = {(owner, flux, 1, duration) for owner in (1, 66) for flux in (-3, 0, 3)
                for duration in ((1, 3), (5, 8))}
    if seen != enrolled:
        raise ValueError("Incomplete crossed forecast grid")
    return forecasts


def check_zero_controls(rows, settings, error):
    """At zero exposure all generators return exactly the commissioned w0 readings."""
    controls = set()
    for name, setting in settings.items():
        if setting["exposure_over_pi"][0] != 0:
            continue
        group = marked_preparation(setting)
        if group in controls or setting["suite"] != "crossed":
            raise ValueError(f"{name}: unexpected zero-exposure control")
        controls.add(group)
        for field, expected in (("flux", 1), ("phase", Fraction(1, 2)), ("phase_y", Fraction(1, 2))):
            lo, hi = probability_band(rows[name]["final"][field], error)
            if not lo <= expected <= hi:
                raise ValueError(f"{name}: zero-exposure {field} excludes the initial word")
    if controls != {(owner, flux, 1) for owner in (1, 66) for flux in (-3, 3)}:
        raise ValueError("Incomplete zero-exposure control grid")


def score(observations, key):
    rows = indexed(observations["cohorts"])
    settings = indexed(key["cohorts"])
    if rows.keys() != settings.keys():
        raise ValueError("Observation and setting IDs differ")
    error = Fraction(str(observations["probability_allowance"]))
    predictions = forecast_panels(rows, settings, error)
    check_zero_controls(rows, settings, error)
    readings = read_observations(observations)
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

    forecasts = []
    short_drops = []
    containment_margins = []
    for name, prediction in predictions.items():
        setting = settings[name]
        row = rows[name]
        band, reference = prediction["predicted"], prediction["reference"]
        observed = row["final"]["phase"]
        measured_band = probability_band(observed, error)
        if not overlaps(band, measured_band):
            raise ValueError(f"{name}: withheld singlet query misses its forecast")
        # A nonnegative margin means the forecast contains the entire held-out band.
        containment_margins.append(min(measured_band[0]-Fraction(str(band[0])),
                                       Fraction(str(band[1]))-measured_band[1]))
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
        forecasts.append({"id": name, "training_id": prediction["training_id"], "predicted": band,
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
            "minimum_withheld_band_containment_margin": math.floor(min(containment_margins)*10**8) / 10**8,
            "held_out_singlet_forecasts": forecasts, "winding_controls": wraps}


def run():
    paths = [HERE/name for name in ("observations.json", "scoring.json")]
    blobs = [p.read_bytes() for p in paths]
    return {"schema": "oph.row27.clock-reconstruction.v1",
            "input_sha256": {p.name: hashlib.sha256(b).hexdigest() for p, b in zip(paths, blobs)},
            **score(*(loads(b) for b in blobs))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--forecast", action="store_true",
                      help="Print conditional singlet forecasts before comparing with the withheld readings")
    args = parser.parse_args()
    # With no setting key, a reader can still reconstruct every observation.
    if args.forecast:
        data = load(HERE/"observations.json")
        visits = load(HERE/"scoring.json")
        print(json.dumps(forecast_panels(indexed(data["cohorts"]), indexed(visits["cohorts"]),
                                         Fraction(str(data["probability_allowance"]))), indent=2))
    elif not args.write and not args.verify:
        print(json.dumps(read_observations(load(HERE/"observations.json")), indent=2))
    else:
        result = run()
        receipt = HERE/"reconstruction.json"
        if args.write:
            receipt.write_bytes((json.dumps(result, indent=2, allow_nan=False)+"\n").encode())
        elif not matches(receipt, result):
            raise SystemExit("Clock reconstruction differs from its stored receipt")
        print(f"{result['resolved']} resolved, {result['unresolved']} unresolved; "
              f"{len(result['held_out_singlet_forecasts'])} withheld singlet forecasts")
