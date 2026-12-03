"""Weigh three trial masses using two finite-resolution elastic backscatter controls."""

import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from ..photon_recoil import infer, interval, scatter
from ..spectrum_test.work_spectrum import LEPTONS, REFERENCE

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "recoil-controls.json"
FIT, HOLDOUT = F(1), F(2)  # MeV of the incident null quantum.
ERROR = F(1, 10_000)  # Independent absolute bound on each energy reading (MeV).
ANGLE_MISS = F(1, 50)  # Maximum deviation from backscatter (radians).
ANGLE_LOWER = 2 - ANGLE_MISS**2 / 2  # 1+cos(d) >= 2-d²/2.


def enclosing_decimals(bounds, places=9):
    scale = 10**places
    lower, upper = bounds
    def decimal(integer):
        whole, part = divmod(integer, scale)
        return f"{whole}.{part:0{places}d}"
    return [decimal(lower*scale // 1), decimal(-(-upper*scale // 1))]


def true_outgoing_band(rest_band, x):
    # Outgoing energy increases with mass and x and decreases with 1-cos(theta).
    low, high = rest_band
    return (scatter(low, low, x-ERROR, F(2)),
            scatter(high, high, x+ERROR, ANGLE_LOWER))


def predicted_receipt(rest_band, x):
    low, high = true_outgoing_band(rest_band, x)
    return low-ERROR, high+ERROR


def calorimeter(energy):
    # Digitized calibration control with a 200 eV bin and nearest-bin rounding.
    step = 2*ERROR
    recorded = step * ((energy/step + F(1, 2)) // 1)
    if abs(recorded-energy) > ERROR:
        raise ValueError("Calorimeter rounding exceeds its stated error")
    return recorded


def build():
    target_windows, first, truth = {}, {}, {}
    for name, (central, uncertainty) in LEPTONS.items():
        m, err = F(central), F(uncertainty)
        target_windows[name] = (m-err, m+err)
        truth[name] = {x: scatter(m, m, x, F(2)) for x in (FIT, HOLDOUT)}
        first[name] = calorimeter(truth[name][FIT])

    # Withhold all outgoing 2 MeV readings until each 1 MeV inversion and its
    # prediction for the changed drive are fixed. Fits receive no mass labels.
    fits = {name: interval(FIT, y, ERROR, ANGLE_MISS) for name, y in first.items()}
    predictions = {name: predicted_receipt(band, HOLDOUT) for name, band in fits.items()}
    held = {name: calorimeter(events[HOLDOUT]) for name, events in truth.items()}
    matrix = {name: {label: lo <= value <= hi for label, value in held.items()}
              for name, (lo, hi) in predictions.items()}
    if any(match != (label == other) for label, row in matrix.items() for other, match in row.items()):
        raise ValueError("The reserved setting no longer separates the three controls")

    cases = {}
    for name, (central, _) in LEPTONS.items():
        mass_lo, mass_hi = target_windows[name]
        lo, hi = fits[name]
        if not lo <= mass_lo <= mass_hi <= hi:
            raise ValueError("Recovered mass window misses the reference")
        if any(infer(x, y, F(2)) != F(central) for x, y in truth[name].items()):
            raise ValueError("Exact inverse failed to recover the assigned mass")
        cases[name] = {
            "reference_rest_energy_interval_MeV": enclosing_decimals(target_windows[name], 12),
            "ideal_returned_photon_energies_MeV_at_fit_and_holdout":
                [float(truth[name][x]) for x in (FIT, HOLDOUT)],
            "measured_control_bins_MeV_at_fit_and_holdout": [float(first[name]), float(held[name])],
            "inferred_rest_energy_from_fit_bin_MeV": enclosing_decimals(fits[name]),
            "holdout_receipt_predicted_from_fit_only_MeV": enclosing_decimals(predictions[name]),
            "prospective_readout_windows_using_PDG_box_and_apparatus_bounds_MeV":
                [enclosing_decimals(predicted_receipt(target_windows[name], x)) for x in (FIT, HOLDOUT)],
        }
    resolution = []
    for x in (FIT, HOLDOUT):
        bands = {label: true_outgoing_band(window, x) for label, window in target_windows.items()}
        ordered = sorted(bands, key=lambda label: bands[label][0])
        gap, left, right = min((bands[b][0]-bands[a][1], a, b) for a, b in zip(ordered, ordered[1:]))
        # A source could produce the largest true y, which could round upward
        # by e. To invert even that reading, x-e_in must still exceed y+e+e.
        inverse_limit = (x - ERROR - max(hi for lo, hi in bands.values()))/2
        if min(gap/2, inverse_limit) <= ERROR:
            raise ValueError("Trial detector lacks required energy resolution")
        resolution.append({
            "incident_MeV": int(x), "closest_pair": [left, right],
            "true_output_gap_lower_bound_keV": enclosing_decimals((gap*1000, gap*1000))[0],
            "per_outgoing_key_error_strictly_below_keV_for_disjoint_windows":
                enclosing_decimals((gap*500, gap*500))[0],
            "per_outgoing_key_error_strictly_below_keV_sufficient_to_resolve_positive_loss_for_every_allowed_readout":
                enclosing_decimals((inverse_limit*1000, inverse_limit*1000))[0],
        })
    return {
        "construction": "Exact elastic-scattering calibration controls with assigned charged-lepton masses and a rounded photon-energy detector. No native collision or scattering count is used.",
        "premises": "Initially free target at rest, same rest shell after recoil, single incident and single returned null quantum, energy and momentum conservation, independent energy and angle calibration, and coincident identification of the tagged target.",
        "reference": REFERENCE,
        "fit_incident_MeV": int(FIT), "held_out_incident_MeV": int(HOLDOUT),
        "instrument": {"assumed_absolute_error_per_energy_key_keV": float(ERROR*1000),
                       "digital_bin_width_keV": float(2*ERROR*1000),
                       "maximum_backscatter_miss_rad": float(ANGLE_MISS),
                       "scope": "Prospective detector requirements; intervals use worst corners regardless of correlation."},
        "cases": cases, "fit_predictions_vs_heldout_control_bins": matrix, "resolution": resolution,
        "native_candidate_mass_from_these_controls": None,
        "native_scope": "No calibrated incident/scattered photon coincidence at a tagged catalogue stock is present. Without that observation the controls alone cannot exclude any strictly positive candidate rest energy.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    data = json.dumps(build(), indent=2) + "\n"
    if parser.parse_args().verify:
        if data != OUTPUT.read_text():
            raise SystemExit("Charged-lepton backscatter controls differ")
        print("Verified three inversions, all nine held-out tests and both instrument resolution bounds.")
    else:
        OUTPUT.write_text(data)


if __name__ == "__main__":
    main()
