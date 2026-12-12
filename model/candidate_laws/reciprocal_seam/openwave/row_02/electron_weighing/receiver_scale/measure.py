"""Read signed impulse response from the two deposited Level 1 contact banks."""

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parents[2]
AREA = OPENWAVE / "row_26/charged_area_survey/readings.json"
CURRENT = OPENWAVE / "row_27/charged_wave_ranging/live-current.json"
BOOKING = OPENWAVE.parent / "runs/level1-seed2026120113.npz"
AREA_SHA = "b80d97bfa0ebc5a20017c9c612df20a7f25641317950a75f0d5cf2260ed33644"
CURRENT_SHA = "009deaaeeea27eeae3a0a922b6ba4783eb075f40c00d4989700ca91852a9aeaa"
RESULT = HERE / "response.json"
# Each orientation contributes one short bank, three full banks and two check banks.
BANKS = 12


def receipt(path, expected):
    source = path.read_text(encoding="utf-8")
    if hashlib.sha256(source.encode()).hexdigest() != expected:
        raise ValueError(f"Different source receipt at {path}")
    return json.loads(source)


def cut_count(arm, slot, copies, divisions):
    """Resolve the integer transfer count from the three reports at owner 10."""
    signs = arm["outward_orientation_at_10"]
    edges = arm["three_incident_edges_at_10"]
    before = arm["initial_source_counter_thirds"]
    totals = arm["incident_counter_totals_blank_faces_reverse_double"][slot]
    excess = sum(s * (raw - copies * divisions * before[edge])
                 for s, raw, edge in zip(signs, totals, edges, strict=True))
    jump = 3 if arm["source_owner"] == 10 else -3
    ratio = Fraction(excess, divisions * jump)
    tolerance = Fraction(len(edges) * copies, 2 * abs(jump) * divisions)
    low, high = math.ceil(ratio - tolerance), math.floor(ratio + tolerance)
    if low != high or not 0 <= low <= copies:
        raise ValueError("Source cut does not resolve a single admissible count")
    return low


def remote_count(placement, arm, copies):
    """Use the first unmarked booking and its two sharp port calibrations."""
    totals = placement["banks"][arm]["port_totals"][0]
    calibrations = placement["reference_port_divisions"][0]
    candidates = []
    for total, (parked, transferred, _) in zip(totals, calibrations, strict=True):
        excess = total - copies * parked
        step = transferred - parked
        if step:
            candidates.append(Fraction(excess, step))
        elif excess:
            raise ValueError("Nonzero signal at a calibrated silent port")
    if not candidates or len(set(candidates)) != 1:
        raise ValueError("Remote reports disagree")
    count = candidates[0]
    if count.denominator != 1 or not 0 <= count <= copies:
        raise ValueError("Remote reports exclude the two calibrated branches")
    return int(count)


def band(count, copies):
    if not 0 <= count <= copies or copies <= 0:
        raise ValueError("Invalid transfer counts")
    halfwidth = math.sqrt(math.log(2 * BANKS / 0.01) / (2 * copies))
    probability = count / copies
    return max(0, probability - halfwidth), min(1, probability + halfwidth)


def display(interval):
    """Round interval endpoints outwards to six decimal places."""
    low, high = interval
    return [math.floor(low * 10**6) / 10**6, math.ceil(high * 10**6) / 10**6]


def response(count, copies, detuning, action):
    probability = band(count, copies)
    coefficient = sorted(float(detuning) * p for p in probability)
    if coefficient[0] * coefficient[1] <= 0:
        raise ValueError("Unresolved impulse sign or mass interval")
    # Separate the declared unit-gain contact's consequence from the test tape.
    gap = math.hypot(1, detuning)
    transfer = (math.sin(action * gap / 2) / gap)**2
    curvature = float(detuning) * transfer
    return {
        "crossed": count, "copies": copies, "detuning": str(detuning),
        "calculated_transfer": round(transfer, 10),
        "calculated_coefficient": round(curvature, 10),
        "calculated_mass": round(1 / curvature, 10),
        "transfer_interval": display(probability),
        "signed_impulse_coefficient": display(coefficient),
        "signed_impulse_mass": display(sorted(1 / k for k in coefficient)),
    }


def charge_detuning(arm, launch):
    field = arm["field_thirds_at_source_seam"] + launch
    jump = 3 if arm["source_owner"] == 10 else -3
    return Fraction((field + jump)**2 - field**2, 18)


def run():
    area = receipt(AREA, AREA_SHA)
    current = receipt(CURRENT, CURRENT_SHA)
    source = current["source"]
    for key in ("release", "archive_sha256"):
        assert area[key] == source[key]
    assert area["level_manifest_sha256"] == source["manifest_sha256"]
    assert area["owners_and_birth"] == source["birth"]
    assert hashlib.sha256(BOOKING.read_bytes()).hexdigest() == source["archive_sha256"]
    assert (area["level"], source["birth"]["owners"], source["receiver"]) == (1, [10, 11], 13)
    assert current["signed_launch_eighths"][0] == 0
    assert (area["source_seam"], area["held_receiver_seam_and_endpoints"]) == (18, [50, 33, 74])
    assert (current["receiver_owners"][0], current["seam_indices"][0]) == (74, 50)
    area_arms = {r["source_owner"]: r for r in area["records"] if not r["area_gain_control"]}
    placements = {r["source"]: r for r in current["placements"]}
    copies = area["shots_per_bank"]
    short_copies = current["copies_per_bank"]
    divisions = current["divisions_per_third"]
    settings = [("blank", 0, 0), ("reverse", -2, -1), ("double", -1, 2)]
    readings = {}
    controls = {}
    for owner in (10, 13):
        arm, placement = area_arms[owner], placements[owner]
        short = remote_count(placement, "short_material_dwell", short_copies)
        bank = {"short_blank": response(short, short_copies, charge_detuning(arm, 0), math.pi/2)}
        for label, slot, launch in settings:
            n = cut_count(arm, slot, copies, divisions)
            bank[label] = response(n, copies, charge_detuning(arm, launch), math.pi)
        readings[str(owner)] = bank
        try:
            remote_count(placement, "uniform_changed_field", short_copies)
        except ValueError as exc:
            controls[str(owner)] = str(exc)
        else:
            raise AssertionError("Changed optical response passed the frozen calibration")

    checks = []
    for label, index in (("reverse", 0), ("double", 1)):
        trained = readings["10"][label]
        lo, hi = band(trained["crossed"], copies)
        for owner in (10, 13):
            held = area_arms[owner]["two_remote_forecasts"][index]
            assert held["loop_multiplier"] == (-1 if label == "reverse" else 2)
            n = held["stock_outcomes_in_independent_bank"]
            low, high = band(n, copies)
            if low > hi or high < lo:
                raise ValueError("Held stock bank resolves a different transfer probability")
            checks.append({"owner": owner, "setting": label, "held_stock_count": n,
                           "transfer_interval": display((low, high))})
    for label in readings["10"]:
        a = readings["10"][label]
        b = readings["13"][label]
        lo, hi = band(a["crossed"], a["copies"])
        low, high = band(b["crossed"], b["copies"])
        assert max(lo, low) <= min(hi, high)
        assert Fraction(a["detuning"]) == -Fraction(b["detuning"])

    return {"release": source["release"], "level": area["level"],
            "manifest_sha256": source["manifest_sha256"], "archive_sha256": source["archive_sha256"],
            "area_receipt_sha256": AREA_SHA, "current_receipt_sha256": CURRENT_SHA,
            "birth": source["birth"], "charge_receivers": [10, 13], "remote_port_owner": 74,
            "readings": readings, "held_stock_checks": checks, "changed_optical_control": controls}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true")
    group.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(), indent=2) + "\n"
    if args.write:
        RESULT.write_text(result, encoding="utf-8")
    elif result != RESULT.read_text(encoding="utf-8"):
        raise SystemExit("Signed response receipt differs")
