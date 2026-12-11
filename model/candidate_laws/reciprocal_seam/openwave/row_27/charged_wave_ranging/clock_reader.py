"""Transfer two local material-clock scales and predict a withheld reciprocal echo."""

import argparse
from hashlib import sha256
import json
from math import asin, atan2, ceil, floor, hypot, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ....electric import CHARGE_THIRDS, swap_term


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
SHOTS = 2**22
SEED = 271310
TAIL = 0.01
# Commissioned maximum phase advance between successive comparisons on one hand.
APERTURE = 2.5
CHECKPOINTS = 9
CLOCK_PANELS = (
    ("source_10", 10, 1), ("source_13", 13, 1), ("source_13_fast_B", 13, 1.25)
)
ECHO_ROLES = {
    ("forward", 0): "forward_short", ("forward", 3): "forward_long",
    ("forward", 1): "forward_held", ("reverse", 0): "reverse_prompt",
    ("reverse", 2): "reverse_wait",
}
CLOCK_ROLES = set(ECHO_ROLES.values()) | {"reverse_prompt_delayed", "reverse_wait_delayed"}


def subtract(left, right):
    return left[0] - right[1], left[1] - right[0]


def divide_positive(left, right):
    if right[0] <= 0 or left[0] < 0:
        raise ValueError("The clock records must resolve a positive scale")
    return left[0] / right[1], left[1] / right[0]


def read_hand(banks, bank_total):
    """Unwrap complete binary queries using only the ordered outcomes and aperture."""
    prob_radius = sqrt(log(2 * bank_total / TAIL) / (2 * SHOTS)) + 1e-12
    vector_radius = 2 * sqrt(2) * prob_radius
    radius = asin(vector_radius)
    if APERTURE + 2 * radius >= pi:
        raise ValueError("The comparison cadence does not resolve full turns")
    readings = []
    for ordinary, shifted in banks:
        if any(type(n) is not int or not 0 <= n <= SHOTS for n in (ordinary, shifted)):
            raise ValueError("Invalid binary counts")
        x, y = 1 - 2 * ordinary / SHOTS, 2 * shifted / SHOTS - 1
        if abs(hypot(x, y) - 1) > vector_radius:
            raise ValueError("The two queries exclude the commissioned sharp hand")
        current = atan2(y, x)
        if readings:
            delta = (current - readings[-1] + pi) % (2 * pi) - pi
            if not -2 * radius <= delta <= APERTURE + 2 * radius:
                raise ValueError("The comparison lies outside the calibrated cadence")
            current = readings[-1] + delta
        readings.append(current)
    if not readings:
        raise ValueError("Missing material-clock outcomes")
    return readings, radius


def elapsed(logbook, bank_total):
    banks = logbook["moved_and_quarter_turned"]
    if len(banks) != CHECKPOINTS:
        raise ValueError("Both endpoints and every intermediate clock check are required")
    readings, radius = read_hand(banks, bank_total)
    delta = readings[-1] - readings[0]
    return max(0.0, delta - 2 * radius), delta + 2 * radius


def forecast(short, long, held_turn):
    """Fit two forward echoes, then predict the unheard B round trip in B units."""
    x0, y0 = short
    x1, y1 = long
    scale = divide_positive(subtract(x1, x0), subtract(y1, y0))
    if scale[0] <= 0:
        raise ValueError("Two distinguishable reflector waits are required")
    transit = subtract(x0, (scale[0] * y0[0], scale[1] * y0[1]))
    if transit[0] <= 0:
        raise ValueError("The records do not resolve positive transit")
    predicted = divide_positive(
        (transit[0] + held_turn[0], transit[1] + held_turn[1]), scale
    )
    return scale, transit, predicted


def outward(interval):
    return [floor(interval[0] * 1e8) / 1e8, ceil(interval[1] * 1e8) / 1e8]


def compare(panel, bank_total):
    def echoes(row):
        return tuple(elapsed(row[event], bank_total) for event in ("round_trip", "turn"))

    short, long = (echoes(panel[name]) for name in ("forward_short", "forward_long"))
    held_forward, measured_turn = echoes(panel["forward_held"])
    scale, transit, _ = forecast(short, long, measured_turn)
    predicted_forward = (
        transit[0] + scale[0] * measured_turn[0], transit[1] + scale[1] * measured_turn[1]
    )
    results = {}
    for role, logbook in panel.items():
        if not role.startswith("reverse"):
            continue
        # Forecast uses only A's records at its two turnaround events. B's
        # withheld departure and return readings enter only the subsequent score.
        held_turn = elapsed(logbook["turn"], bank_total)
        _, _, predicted = forecast(short, long, held_turn)
        held = elapsed(logbook["round_trip"], bank_total)
        results[role] = {
            "forecast_B_phase": outward(predicted), "held_B_phase": outward(held),
            "held_minus_forecast_B_phase": outward(subtract(held, predicted)),
        }
    return {
        "A_phase_per_B_phase": outward(scale),
        "prompt_detected_round_trip_A_phase": outward(transit),
        "forecast_forward_A_phase": outward(predicted_forward), "held_forward_A_phase": outward(held_forward),
        "reverse_trials": results,
    }


def hand_counts(start, end, rate, origin, checkpoints, rng):
    """Acquire each sharp-stock reading on a fresh copy at the named event booking."""
    if end < start:
        raise ValueError("A stop precedes its start")
    banks = []
    # Each endpoint here is a booked field appointment, used only in acquisition.
    # Two equal-charge orientations acquire a common electric phase. In their
    # ordered basis the remainder is -X/2 and the moved-load Born law is sin²(t/2).
    # Every arm has the same number of visits. Their ordinals do not reveal its
    # duration. Intermediate stock reads belong to separate copies as well.
    if rate * (end - start) / (checkpoints - 1) > APERTURE:
        raise ValueError("This hand needs a finer comparison cadence")
    for appointment in np.linspace(start, end, checkpoints):
        theta = origin + rate * appointment
        queries = (theta, theta + pi / 2)
        probabilities = [round(sin(t / 2) ** 2, 13) for t in queries]
        banks.append([int(rng.binomial(SHOTS, p)) for p in probabilities])
    return {"moved_and_quarter_turned": banks}


def source_and_mounts():
    area = json.loads((HERE.parents[1] / "row_26/charged_area_survey/readings.json").read_text())
    archive = LAW / "runs/level1-seed2026120113.npz"
    digest = sha256(archive.read_bytes()).hexdigest()
    if digest != area["archive_sha256"]:
        raise ValueError("The charged-source and material-clock archives differ")
    hardware = {}
    with np.load(archive, allow_pickle=False) as data:
        peers, reverse = data["neighbors"], data["reverse"]
        rows, electric = data["primary_rows"], data["electric"]
        # These two mounts are the collectors' own enrolled outward ports.
        for owner, mate in ((0, 3), (33, 74)):
            slot = peers[owner].tolist().index(mate)
            back = int(reverse[owner, slot])
            if peers[mate, back] != owner or reverse[mate, back] != slot:
                raise ValueError("A clock contact has no reciprocal enrollment")
            if rows[owner, 4 + slot] >> 4 == 3 or rows[mate, 4 + back] >> 4 == 3:
                raise ValueError("A clock contact is closed")
            if electric[owner, slot] != -int(electric[mate, back]):
                raise ValueError("The clock endpoints disagree on the initial flux")
            native = [[int(rows[u, 1]), int(electric[u, 6])] for u in (owner, mate)]
            if native != [[0, 0], [1, 0]]:
                raise ValueError("The archived ports do not hold the specified neutral hand")
            hardware[str(owner)] = {
                "owners": [owner, mate], "slots": [slot, back],
                "archived_load_and_charge": native,
                "prepared_stock_labels": [0, 4],
            }
    if CHARGE_THIRDS[0] != CHARGE_THIRDS[4]:
        raise ValueError("A clock orientation changes its measured source")
    # The affine expression in F in the native swap_term has exactly zero jump
    # in either direction. A symbolic input checks the whole flux domain.
    import sympy as sp
    from scipy.linalg import expm

    field = sp.Symbol("F", real=True)
    for labels in ((0, 4), (4, 0)):
        term = swap_term(*labels, field)
        if (term.left, term.right, term.flux, term.amplitude) != (*reversed(labels), field, 1):
            raise ValueError("The archived clock contact writes a field current")
    exchange = sp.Matrix([[0, 1], [1, 0]])
    # Both orientations have one occupied neutral stock and one vacancy.
    energy = sp.eye(2) * (1 + field**2 / 18) + (sp.eye(2) - exchange) / 2
    assert energy - sp.eye(2) * sp.trace(energy) / 2 == -exchange / 2
    for flux in (-3, 0, 3):
        numerical = np.asarray(energy.subs(field, flux)).astype(float)
        for action in (0.32, 1.21, 8.48):
            for quarter in (0, pi / 2):
                p = abs(expm(-1j * numerical * (action + quarter))[1, 0]) ** 2
                assert abs(p - sin((action + quarter) / 2) ** 2) < 1e-13
    return {
        "release": area["release"], "level": area["level"],
        "level_manifest_sha256": area["level_manifest_sha256"], "archive_sha256": digest,
        "registered_birth": area["owners_and_birth"], "clock_contacts": hardware,
    }


def controls():
    # Equal terminal phases permit a hidden full turn if the cadence assumption
    # is removed. An independent half-way material bank resolves the ambiguity.
    alias = []
    for theta, extra in ((0.32, 0), (1.21, 2 * pi), ((0.32 + 1.21) / 2, pi)):
        native = [sin((theta + q) / 2) ** 2 for q in (0, pi / 2)]
        changed = [sin((theta + q + extra) / 2) ** 2 for q in (0, pi / 2)]
        alias.append(max(abs(a - b) for a, b in zip(native, changed)))
    assert max(alias[:2]) < 1e-14 and alias[2] > 0.5
    # Compare complete four-stamp laws under a change of remote clock origin
    # and opposite directional delays. Both propagation directions remain causal.
    # In integer units, independent of any stock-count simulation.
    def stamps(forward, backward, offset, emitter, wait, launch):
        if emitter == "A":
            arrival = launch + forward
            return (launch, arrival + offset, arrival + wait + offset, arrival + wait + backward)
        arrival = launch - offset + backward
        return (launch, arrival, arrival + wait, arrival + wait + forward + offset)

    for emitter in ("A", "B"):
        for wait in (0, 2, 5):
            assert stamps(4, 5, 3, emitter, wait, 19) == stamps(2, 7, 5, emitter, wait, 19)
    return {
        "one_hidden_turn_max_endpoint_probability_difference_upper": 1e-14,
        "halfway_max_probability_difference_lower": floor(alias[2] * 1e6) / 1e6,
        "indistinguishable_forward_backward_and_B_origin_in_comparison_units": [
            [4, 5, 3], [2, 7, 5]
        ],
    }


def acquire_panel(bookings, gain_B, rng):
    logbook = {}
    for role, appointments in bookings.items():
        emit, receive, reply, back = appointments
        if not emit < receive <= reply < back:
            raise ValueError("An optical event is missing or out of order")
        # Two arbitrary initial phases; A has no access to B's origin.
        hands = [(0.8, 2.92), (0.8 * gain_B, 5.78)]
        if role.startswith("reverse"):
            hands.reverse()
        logbook[role] = {
            "round_trip": hand_counts(emit, back, *hands[0], CHECKPOINTS, rng),
            "turn": hand_counts(receive, reply, *hands[1], CHECKPOINTS, rng),
        }
    return logbook


def read_all(panels):
    if set(panels) != {name for name, _, _ in CLOCK_PANELS}:
        raise ValueError("Both source placements and the faster clock control are required")
    for panel in panels.values():
        if set(panel) != CLOCK_ROLES:
            raise ValueError("Each clock panel requires all training, held and delayed echoes")
        for trial in panel.values():
            if set(trial) != {"round_trip", "turn"}:
                raise ValueError("Each echo requires a round-trip clock and a turnaround clock")
    # Two local intervals, each with two quadratures at every checkpoint.
    # elapsed() validates the checkpoint count and both binary observations.
    bank_total = len(CLOCK_PANELS) * len(CLOCK_ROLES) * 2 * CHECKPOINTS * 2
    readings = {name: compare(panel, bank_total) for name, panel in panels.items()}
    return bank_total, readings


def assess(panels):
    bank_total, readings = read_all(panels)
    for panel in readings.values():
        fwd = subtract(panel["held_forward_A_phase"], panel["forecast_forward_A_phase"])
        assert fwd[0] <= 0 <= fwd[1]
        for name, trial in panel["reverse_trials"].items():
            residual = trial["held_minus_forecast_B_phase"]
            if name.endswith("_delayed"):
                assert residual[0] > 0
            else:
                assert residual[0] <= 0 <= residual[1]
    reference = readings["source_10"]
    moved = readings["source_13"]
    fast = readings["source_13_fast_B"]
    gain = divide_positive(moved["A_phase_per_B_phase"], fast["A_phase_per_B_phase"])
    assert gain[0] < 1.25 < gain[1] and gain[0] > 1
    results = {}
    for quantity in ("A_phase_per_B_phase", "prompt_detected_round_trip_A_phase"):
        ratio = divide_positive(moved[quantity], reference[quantity])
        assert ratio[0] < 1 < ratio[1]
        results[quantity + "_ratio_13_over_10"] = outward(ratio)
    return {
        "total_binary_banks": bank_total, "simultaneous_coverage_at_least": 1 - TAIL,
        "panels": readings, "source_switch": results,
        "recovered_B_clock_gain_factor": outward(gain),
    }


def optical_bookings(wave, source):
    """Join on local detector tags and require the complete projected source bank."""
    branches = {}
    for row in wave["trials"]:
        if (row["source"], row["law"], row["reply_enabled"], row["polarity"], row["source_tag"]) != (
            source, "native", True, 1, 1
        ):
            continue
        key = (row["orientation"], row["wait"])
        if key not in ECHO_ROLES or (row["delayed"] and key[0] != "reverse"):
            continue
        name = ECHO_ROLES[key] + ("_delayed" if row["delayed"] else "")
        cohort = branches.setdefault(name, {})
        if row["crossed"] in cohort:
            raise ValueError(f"Duplicate optical witness in {name}")
        if len(row["events"]) != 4 or any(type(t) is not int for t in row["events"]):
            raise ValueError(f"No complete optical time comparison in {name}")
        cohort[row["crossed"]] = row["events"]
    if set(branches) != CLOCK_ROLES:
        raise ValueError("Missing optical training, holdout or delay trials")
    bookings = {}
    for role, cohort in branches.items():
        if set(cohort) != {False, True} or cohort[False] != cohort[True]:
            raise ValueError("The material-clock booking differs across source outcomes")
        bookings[role] = cohort[False]
    return bookings


def run():
    from .acquire import verify

    wave = json.loads((HERE / "wave-records.json").read_text(encoding="utf-8"))
    verify(wave)  # Reread marks and silences from paired detector counters.
    inputs = source_and_mounts()
    for key in ("release", "level", "archive_sha256", "level_manifest_sha256"):
        if wave[key] != inputs[key]:
            raise ValueError("Optical and material records use different releases")
    if wave["birth"] != inputs["registered_birth"]:
        raise ValueError("The charged-source preparation differs")
    if [m["owner"] for m in wave["hosts"]] != [0, 33]:
        raise ValueError("Different emitters or return readers")
    for mount in wave["hosts"]:
        a, b = mount["owner"], mount["outward_peer"]
        if inputs["clock_contacts"][str(a)]["owners"] != [a, b]:
            raise ValueError("The clock and optical detector have different owners")
    # A canonical digest survives text-mode checkouts and JSON key reordering.
    encoded = json.dumps(wave, separators=(",", ":"), sort_keys=True).encode()
    inputs["optical_records_canonical_json_sha256"] = sha256(encoded).hexdigest()
    bookings = {source: optical_bookings(wave, source) for source in (10, 13)}
    panels = {}
    for i, (name, source, gain) in enumerate(CLOCK_PANELS):
        # Stable local ordering; no selection on clock counts.
        ordered = dict(sorted(bookings[source].items()))
        panels[name] = acquire_panel(ordered, gain, np.random.default_rng(SEED + i))
    return {
        "inputs": inputs, "shots_per_binary_query": SHOTS, "seed_plus_panel_number": SEED,
        "commissioned_max_phase_between_checks": APERTURE,
        "unanswered_optical_trials": {
            "withheld_reply": sum(
                not row["reply_enabled"] and row["events"][-1] is None for row in wave["trials"]
            ),
            "changed_field_without_a_recognized_call": sum(
                row["law"] == "unit_area" and row["events"][1] is None for row in wave["trials"]
            ),
        },
        "clock_controls": controls(), "comparison": assess(panels),
        "clock_records": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = HERE / "clocks.json"
    result = run()
    if args.write:
        receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    elif json.loads(receipt.read_text(encoding="utf-8")) != result:
        raise SystemExit("Material-clock replay differs from the committed records")


if __name__ == "__main__":
    main()
