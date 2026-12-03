"""Weigh a free timelike branch from energy differences and speeds, without reading momentum."""
import argparse
import json
import math
from pathlib import Path
import subprocess

from ..recoil_identifiability.audit import REGISTERED_CASES, measure

HERE = Path(__file__).resolve().parent
CONTROL_SIGNAL_SPEED = .8  # Set in the independent Dirac reference instrument.


def outward(bounds):
    return [math.floor((bounds[0]-1e-12)*1e6)/1e6, math.ceil((bounds[1]+1e-12)*1e6)/1e6]


def difference(a, b):
    return a[0] - b[1], a[1] - b[0]


def speed_bounds(row):
    # Spend 0.5% on this pointer across the entire archived register.
    # Each exchange edge contributes an independent ternary reading in {-1,0,+1}.
    n, hits = row["currentShots"], row["currentHits"]
    logterm = math.log(2*REGISTERED_CASES/.005)
    if row["instrument"] == "exchange":
        value = sum(f-b for f, b in hits)/(2*n)
        half = math.sqrt(len(hits)*logterm/(2*n))
    else:
        (forward, back), = hits
        value = CONTROL_SIGNAL_SPEED * (forward-back)/n
        half = 2*CONTROL_SIGNAL_SPEED*math.sqrt(logterm/(2*n))
    if value <= half:
        raise ValueError("Drift direction unresolved")
    return value-half, value+half


def gamma(v):
    if not 0 <= v < CONTROL_SIGNAL_SPEED:
        raise ValueError("Reference velocity outside calibrated timelike range")
    return 1/math.sqrt(1-(v/CONTROL_SIGNAL_SPEED)**2)


def extract(rows):
    clocks = {r["mode"]: tuple(map(float, measure(r, alpha=.005))) for r in rows}
    speeds = {r["mode"]: speed_bounds(r) for r in rows}
    result = {"readings": [{"mode": r["mode"], "receipt_sha256": r["digest"],
                           "energy_interval": outward(clocks[r["mode"]]),
                           "speed_pointer_interval": outward(speeds[r["mode"]])} for r in rows]}
    if rows[0]["instrument"] == "exchange":
        delta_energy = difference(clocks[8], clocks[4])
        delta_speed = difference(speeds[8], speeds[4])
        if not delta_energy[0] > 0 > delta_speed[1]:
            raise ValueError("The sign reversal is unresolved")
        return {**result, "delta_energy_8_minus_4": outward(delta_energy),
                "delta_speed_8_minus_4": outward(delta_speed),
                "interpretation": "Strict energy rise with strict speed fall excludes a free positive-shell identification of these clocks and drift pointers for any common speed calibration, momentum map and energy zero. A free null branch with constant speed is also excluded."}
    gammas = {i: tuple(map(gamma, v)) for i, v in speeds.items()}
    train_energy = difference(clocks[4], clocks[2])
    train_gamma = difference(gammas[4], gammas[2])
    if min(train_energy[0], train_gamma[0]) <= 0:
        raise ValueError("Training releases did not resolve two different speeds and energies")
    rest = train_energy[0]/train_gamma[1], train_energy[1]/train_gamma[0]
    test_gamma = difference(gammas[8], gammas[4])
    if test_gamma[0] <= 0:
        raise ValueError("Test release did not resolve the speed increase")
    pred = rest[0]*test_gamma[0], rest[1]*test_gamma[1]
    observed = difference(clocks[8], clocks[4])
    overlaps = max(pred[0], observed[0]) <= min(pred[1], observed[1])
    if not overlaps:
        raise ValueError("Held-out clock missed the inferred energy increment")
    return {**result, "control_speed_units": CONTROL_SIGNAL_SPEED, "rest_energy_fit_modes_2_and_4": outward(rest),
            "predicted_increment_8_minus_4_from_reserved_speed": outward(pred),
            "reserved_measured_increment_8_minus_4": outward(observed),
            "heldout_intersects": overlaps}


def run(collider):
    replay = HERE.parent / "recoil_identifiability/replay.mjs"
    rows = json.loads(subprocess.check_output(["node", str(replay), str(collider), "--speed-test"], text=True))
    results = {i: extract([r for r in rows if r["instrument"] == i]) for i in ("exchange", "dirac-heavy")}
    lo, hi = results["dirac-heavy"]["rest_energy_fit_modes_2_and_4"]
    results["dirac-heavy"]["assigned_value_checked_after_fit"] = 1.3
    if not lo <= 1.3 <= hi:
        raise ValueError("Blind reference inversion missed assigned value")
    return {"source": "Level 202 footprint 4293383343, one 18-port instrument, six authenticated archival replays",
            "observable": "Independently acquired frequency differences and oriented current pointers. Clock unit is inverse exposure. The original tag requires a pair of independently timed flights or an established map from this current to physical velocity.",
            "mass_inputs_to_inversion": [], "coverage": "At least 99% simultaneous under the registered sampling model, split 0.5% each for the clock/translation and speed families.",
            "inference": "Delta E = E0 * (gamma2 - gamma1), constant branch and background, energy and speed calibrations common to both releases.",
            "results": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, required=True, help="Original archived collider source or data directory for this comparison")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(run(args.collider), indent=2) + "\n"
    result = HERE/"speed-clock.json"
    if args.verify:
        if result.read_text() != output:
            raise SystemExit("Speed and clock data differ from deposit")
        print("Verified blind reference inversion, held-out clock and same-ring ordering exclusion.")
    else:
        result.write_text(output)
