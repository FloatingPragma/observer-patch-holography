"""Identify eligible tagged footprints and calibrate a two-duration rest-phase assay."""
import argparse
from collections import Counter
import cmath
from hashlib import sha256
import json
from math import asin, log, pi, sqrt
from pathlib import Path
from urllib.request import urlopen

import numpy as np

from ....particles.charge_shape_panel import PUBLIC, SHA


RESULT = Path(__file__).with_name("phase-weighing.json")
SHORT, HOLDOUT = pi / 8, 3 * pi / 8
SHOTS = 32768
DWELL_ERROR = 0.005
NUISANCE_PHASE = 0.02
MAX_ENERGY = 3.0  # apparatus gaps, a declared alias branch for the calibration
LAYOUT = (0.0, SHORT, -SHORT, HOLDOUT, -HOLDOUT)


def selected_bookings(raw):
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Source meter differs from its public receipt")
    bookings = json.loads(raw)["measurements"]["charge_panel"]["bookings"]
    found = []
    for b in bookings:
        for tag, target in (("lower", -1), ("upper", 0)):
            lo, hi = b["meter"][tag]["simultaneous_95"]
            if not lo <= target <= hi or hi-lo >= 1:
                raise ValueError("Herald charge unresolved at the stated coverage")
        if len({b[k] for k in ("source", "partner", "receiver")}) != 3:
            raise ValueError("No third-party release in the selected booking")
        found.append({k: b[k] for k in ("board", "component_id", "shape", "source", "partner", "receiver")})
    if len({(b["board"], b["component_id"]) for b in found}) != len(found):
        raise ValueError("Repeated native footprint")
    return found


def read_control(energy, rng):
    # One calibrated synthetic source, two destructive quadrature readouts on
    # fresh copies. Both arm orderings retain the same static instrument phase.
    visibility, static_phase = 0.8, 0.31
    records = {}
    for dwell in LAYOUT:
        phase = visibility * cmath.exp(1j*(static_phase-energy*dwell))
        clicks = [int(rng.binomial(SHOTS, (1+v)/2)) for v in (phase.real, phase.imag)]
        records[dwell] = clicks
    return records


def relative_phase(records, dwell, complex_error):
    """Bound arg(z_minus conj(z_plus)); a common static phase cancels."""
    phase, error = 0.0, 0.0
    for x, sign in ((-dwell, 1), (dwell, -1)):
        a, b = records[x]
        z = complex(2*a/SHOTS-1, 2*b/SHOTS-1)
        if abs(z) <= complex_error:
            raise ValueError("Fringe too small to bound phase")
        phase += sign*cmath.phase(z)
        # The estimated complex visibility is the center of the error disk.
        error += asin(complex_error/abs(z)) + NUISANCE_PHASE
    return cmath.phase(cmath.exp(1j*phase)), error


def evaluate(records, epsilon):
    cx_error = 2*sqrt(2)*epsilon
    angle, angle_error = relative_phase(records, SHORT, cx_error)
    if 2*(SHORT+DWELL_ERROR)*MAX_ENERGY + angle_error >= pi:
        raise ValueError("Registered energy band crosses the training phase wrap")
    lo = max(0, (angle-angle_error)/(2*(SHORT+DWELL_ERROR)))
    hi = min(MAX_ENERGY, (angle+angle_error)/(2*(SHORT-DWELL_ERROR)))
    if lo > hi:
        raise ValueError("Training readings exclude the registered band")
    held, held_error = relative_phase(records, HOLDOUT, cx_error)
    # Compare intervals on the circle; some phases may cross the phase wrap.
    prediction = [2*(HOLDOUT-DWELL_ERROR)*lo, 2*(HOLDOUT+DWELL_ERROR)*hi]
    fits = any(prediction[0]-held_error <= held+2*pi*k <= prediction[1]+held_error
               for k in range(-1, 3))
    return {"training_interval_in_gaps": [lo, hi], "heldout_phase_radians": held,
            "heldout_phase_error_radians": held_error,
            "heldout_unwrapped_predicted_interval_radians": prediction, "heldout_pass": fits}


def run(raw):
    bookings = selected_bookings(raw)
    rng = np.random.default_rng(20261202167)
    # One simultaneous 99% Hoeffding box for every real/sine reading in both controls.
    n_readings = 2 * len(LAYOUT) * 2
    eps = sqrt(log(2*n_readings/0.01)/(2*SHOTS))
    controls = {}
    for energy in (1, 2):
        records = read_control(energy, rng)
        assay = evaluate(records, eps)
        lo, hi = assay["training_interval_in_gaps"]
        if not (lo <= energy <= hi and not lo <= 3-energy <= hi and assay["heldout_pass"]):
            raise ValueError("Assay failed to discriminate the known references")
        # A held-out arm carrying the other candidate's frequency must be rejected.
        wrong = read_control(3-energy, np.random.default_rng(20261202167 + energy))
        broken = {t: (wrong[t] if abs(t) == HOLDOUT else records[t]) for t in LAYOUT}
        rejection = not evaluate(broken, eps)["heldout_pass"]
        if not rejection:
            raise ValueError("Swapped held-out drive accepted")
        controls[str(energy)] = {**assay, "XY_plus_counts_in_dwell_order": [records[t] for t in LAYOUT],
                                 "deliberately_swapped_holdout_rejected": rejection}
    return {"source_meter_sha256": SHA, "named_candidates": bookings,
            "named_candidates_per_board": dict(Counter(b["board"] for b in bookings)),
            "phase_controls": controls, "shots_per_quadrature": SHOTS,
            "simultaneous_99_probability_halfwidth_on_two_reference_controls": eps,
            "dwell_order_in_gap_times_proper_time_over_hbar": LAYOUT, "declared_energy_band": [0, MAX_ENERGY],
            "assumed_absolute_error_per_dwell": DWELL_ERROR,
            "assumed_bounded_uncalibrated_phase_per_arm_radians": NUISANCE_PHASE,
            "native_rest_energy_reading": None,
            "scope": "The named source, original partner, release receiver and the two added charge tags are "
                     "from the public catalogue. The clocks, coherent routes, free propagation, phase nuisances "
                     "and counting intervals in the calibration are instrument design inputs. A phase linear "
                     "in proper time from an uncontrolled potential is indistinguishable from a rest energy "
                     "on this readout. Bound it independently on the candidate arms."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurement", type=Path)
    parser.add_argument("--verify", action="store_true")
    options = parser.parse_args()
    if options.measurement:
        raw = options.measurement.read_bytes()
    else:
        with urlopen(PUBLIC, timeout=45) as response:
            raw = response.read()
    serial = json.dumps(run(raw), indent=2, allow_nan=False) + "\n"
    if options.verify:
        if serial != RESULT.read_text():
            raise SystemExit("Phase and tag receipt differs from replay")
        print("Verified both source boards, phase intervals, holdouts and rejection controls.")
    else:
        RESULT.write_text(serial)
