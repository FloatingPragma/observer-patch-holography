"""Independent, standard-library reduction of two observer receipts for the Level 202 beacon."""

from bisect import bisect_right
from fractions import Fraction
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unwrap_clicks(clicks, copies):
    """Read phases from centered cosine/sine click rates; choose the shortest signed increment."""
    angles = []
    for cosine, sine in clicks:
        require(0 <= cosine <= copies and 0 <= sine <= copies, "Invalid detector count")
        angle = math.atan2(sine / copies - 1 / 6, cosine / copies - 1 / 6)
        if angles:
            angle = angles[-1] + math.remainder(angle - angles[-1], math.tau)
            require(0 < angle - angles[-1] < math.pi, "Hand cannot be followed monotonically")
        angles.append(angle)
    return angles


def ratio(source, receiver, marks, phase_error):
    _, start, received_start = marks[0]
    _, stop, received_stop = marks[-1]
    emission = source[stop] - source[start]
    reception = receiver[received_stop] - receiver[received_start]
    error = 2 * phase_error
    require(min(emission, reception) > error, "Elapsed phase is unresolved")
    return emission / reception, [(emission - error) / (reception + error),
                                  (emission + error) / (reception - error)]


def static_horizon_bounds(shell_bounds, lapse_bounds):
    """Propagate simultaneous positive shell-area and static proper-clock bounds."""
    area_low, area_high = shell_bounds
    low, high = lapse_bounds
    require(0 < area_low <= area_high and 0 <= low <= high and low < 1,
            "No positive-area static-shell inference in this interval")
    upper = area_high / (1 - high**2) if high < 1 else None
    return area_low / (1 - low**2), upper


def read():
    time = json.loads((HERE / "beacon_observation/results.json").read_text())
    area = json.loads((HERE / "beacon_area/results.json").read_text())
    home = time["receiver_key_offset"]
    require(home == area["receiver_offset"] and time["receiver_address"] == area["receiver_native_address"],
            "The two surveys have different central observers")
    require(time["archive"]["journal_sha256"] == area["journal_sha256"], "The central journals differ")
    for name, digest in area["material_sha256"].items():
        require(time["archive"]["material_sha256"][name] == digest, "The material inputs differ")

    instrument = time["passive_instrument"]
    copies = instrument["independent_copies_per_quadrature"]
    panels = {(p["key_offset"], p["pulses_per_commit"]): unwrap_clicks(p["clicks"], copies)
              for p in instrument["clock_panels"]}
    # Union-bound all recorded Bernoulli frequencies before choosing any crest pair.
    frequencies = 2 * sum(len(x) for x in panels.values())
    frequency_error = math.sqrt(math.log(2 * frequencies / 0.01) / (2 * copies))
    swing = 1 / (4 * math.sqrt(3))
    phase_error = math.asin(math.sqrt(2) * frequency_error / swing)
    slot = instrument["preselected_primary_slot"]
    selected, = [s for s in time["direct_seams"] if s["central_native_slot"] == slot]
    beacon = selected["source_key_offset"]
    require(beacon == area["preselected_beacon"]["source_offset"], "Different shell beacon")
    source = panels[beacon, 1]
    stages = [math.floor((value - source[0]) / math.tau) for value in source]
    emitted = [i for i in range(1, len(stages)) if stages[i] > stages[i-1]]
    reads = selected["productive_contact_versions_at_center"]
    marks = []
    for ordinal, event in enumerate(emitted, start=1):
        index = bisect_right(reads, event)
        if index < len(reads):
            marks.append([ordinal, event, reads[index]])
    recorded = selected["identities"]
    require(marks == [[r["turn_number"], r["emission_version"], r["receiving_version"]] for r in recorded],
            "Crest times differ from the recorded tag comparison")
    emitter_id = str(int(time["receiver_address"]) + beacon - home)
    for r in recorded:
        require(r["source_native_address"] == emitter_id and r["receiving_native_address"] == time["receiver_address"]
                and r["crest_id"] == f"{emitter_id}/{r['turn_number']}",
                "The same labelled crest must occur at both named stations")
        require(r["cited_source_snapshot_version"] == r["receiving_version"] - 1, "Different supplying event")

    same, limits = ratio(source, panels[home, 1], marks, phase_error)
    changed, changed_limits = ratio(source, panels[home, 2], marks, phase_error)
    for value, bounds, entry in (
        (same, limits, selected["central_hand_one_pulse_per_productive_commit"]),
        (changed, changed_limits, selected["same_matched_marks_two_pulses_per_central_commit"]),
    ):
        require(abs(value - entry["ratio_from_measured_quadratures"]) < 6e-9
                and max(abs(a-b) for a, b in zip(bounds, entry["simultaneous_99_percent_bounds"])) < 6e-9,
                "Independent phase reduction disagrees")

    # Perfect proper clocks and identical angular directions still allow a common
    # rescaling of both shell radius and horizon radius. Check both exact examples.
    controls = area["static_shell_area_control"]
    lapse = math.sqrt(Fraction(controls["common_beacon_squared_lapse"]))
    for geometry in controls["assigned_static_shells"]:
        known_shell = Fraction(geometry["shell_area_over_pi"])
        expected = Fraction(geometry["horizon_area_over_pi"])
        lower, upper = static_horizon_bounds([known_shell]*2, [lapse]*2)
        require(math.isclose(lower, expected) and math.isclose(upper, expected),
                "Independent control fails to recover its known horizon")
    shell_area = area["typed_observations"]["independent_proper_shell_area"]
    # Even granting proper timing, the dimensionless size bound has no finite upper
    # endpoint in this experiment. A measured proper area is needed for an area value.
    relative_lower, relative_upper = static_horizon_bounds([1, 1], limits)
    return {
        "central_offset": home, "beacon_offset": beacon, "matched_crests": marks,
        "reference_hand_ratio": round(same, 8), "simultaneous_99_percent": [round(x, 8) for x in limits],
        "changed_central_hand_ratio": round(changed, 8),
        "changed_ratio_after_correcting_known_double_exposure": round(2 * changed, 8),
        "corrected_control_interval": [round(2*x, 8) for x in changed_limits],
        "data_resolve_positive_static_lapse_deficit": limits[1] < 1,
        "independently_measured_proper_shell_area": shell_area["value"],
        "horizon_to_shell_area_bounds_if_hands_are_proper": [round(relative_lower, 4), relative_upper],
        "clock_scope": "The exposure setting advances each local hand at productive appointments.",
    }


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
