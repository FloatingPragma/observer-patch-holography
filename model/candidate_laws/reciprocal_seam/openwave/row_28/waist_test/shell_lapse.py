"""Compare three prompt optical tours with the crest clock of a named reflector."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import acosh, asinh, atanh, ceil, cosh, floor, sinh, sqrt, tanh
from pathlib import Path

from ..read_beacon_evidence import read as read_beacon, require
from .heldout_geometry import phase_intervals


HERE = Path(__file__).resolve().parent
RESULT = HERE / "shell-lapse.json"


def largest_minimum_chord(lapse):
    """Maximum possible shortest chord / radial return, for three equal-radius rays."""
    k = sqrt(3) / 2
    if lapse == 1:
        return k
    if lapse == 0:
        return 1.0  # limit at an infinite optical distance in curvature units
    x = acosh(1 / lapse)
    return asinh(k * sinh(x)) / x


def lapse_upper_bound(chord_lower):
    """Largest lapse compatible with a lower bound on all three chord ratios."""
    if chord_lower <= largest_minimum_chord(1):
        return 1.0
    if chord_lower >= 1:
        return 0.0
    lo, hi = 0.0, 1.0
    for _ in range(50):
        mid = (lo + hi) / 2
        if largest_minimum_chord(mid) >= chord_lower:
            lo = mid
        else:
            hi = mid
    return hi


def fixed_delay_readback(observation):
    """Reduce every matched mark pair using the two registered exposure duties."""
    last = observation["passive_instrument"]["last_tested_version"]
    home = observation["receiver_key_offset"]
    panels = {(p["key_offset"], p["pulses_per_commit"])
              for p in observation["passive_instrument"]["clock_panels"]}
    rows = []
    for seam in observation["direct_seams"]:
        source = seam["source_key_offset"]
        require((source, 1) in panels and {(home, 1), (home, 2)} <= panels,
                "Expected the same hand at both ends and the doubled central duty")
        require(seam["productive_contact_versions_at_center"] == list(range(1, last + 1)),
                "The receiving link has a gap in its productive service")
        marks = seam["identities"]
        for mark in marks:
            require(mark["source_native_address"] ==
                    str(int(observation["receiver_address"]) + source - home)
                    and mark["receiving_native_address"] == observation["receiver_address"]
                    and mark["cited_source_snapshot_version"] == mark["emission_version"]
                    and mark["receiving_version"] == mark["emission_version"] + 1,
                    "Crest identity or one-appointment delivery differs")
        pairs = list(combinations(marks, 2))
        expected = {}
        for duty in (1, 2):
            ratios = {Fraction(b["emission_version"] - a["emission_version"],
                               duty * (b["receiving_version"] - a["receiving_version"]))
                      for a, b in pairs}
            require(ratios == {Fraction(1, duty)}, "Different true phase ratio")
            expected[str(duty)] = str(ratios.pop())
        rows.append({"source_offset": source, "crests": len(marks), "pairs": len(pairs),
                     "true_phase_ratio_by_central_duty": expected})
    return rows


def relative_waists(shell, control, phases):
    """Fit only the first two relative areas, then read the withheld shells."""
    def radius(duration, first, doubled):
        require(0 < first < doubled < 4 * first, "Outside the finite positive static branch")
        return duration / (2 * atanh(sqrt(2 * sqrt(first / doubled) - 1)))

    cohorts = {s["return_version"]: len(set(s["responder_offsets"])) for s in shell["all_echo_shells"]}
    durations = [2, 4, 8, 16]
    counts = [cohorts[t] for t in durations]
    inferred = radius(durations[0], *counts[:2])
    # The first count fixes the unknown normalization of the proposed reader.
    normalization = counts[0] / tanh(durations[0] / (2 * inferred))**2
    predicted = [normalization * tanh(t / (2 * inferred))**2 for t in durations[2:]]
    # The ratio (late-zero)/(early-zero) increases with the shared zero phase.
    zero_hi, early_lo, late_hi = phases[0][2], phases[8][0], phases[16][2]
    require(zero_hi < early_lo < late_hi, "The two elapsed hand readings overlap zero")
    time_ratio_hi = (late_hi - zero_hi) / (early_lo - zero_hi)
    known_areas = control["proper_waist_areas_on_control"]
    # This scale factor stands for an unknown common detector gain.
    from_control = radius(control["direct_return_times"][0], 7 * known_areas[0], 7 * known_areas[1])
    require(abs(from_control - control["supplied_radius"]) < 1e-7,
            "Changed area units shifted the known static radius")
    return {
        "durations_in_registered_central_pulses": durations, "responders": counts,
        "radius_in_c_times_pulse_units_from_first_two_counts": round(inferred, 9),
        "predicted_withheld_counts": [round(x, 9) for x in predicted],
        "last_doubling_count_ratio": counts[3] / counts[2],
        "last_duration_ratio_joint_99_upper": ceil(time_ratio_hi * 1e9) / 1e9,
        "last_area_ratio_upper_on_static_branch": ceil(time_ratio_hi**2 * 1e9) / 1e9,
        "supplied_static_control_radius": control["supplied_radius"],
        "recovered_control_radius_with_area_gain_seven": round(from_control, 7),
    }


def audit():
    waist_path = HERE / "results.json"
    shell_path = HERE.parent / "beacon_area/results.json"
    beacon_path = HERE.parent / "beacon_observation/results.json"
    waist = json.loads(waist_path.read_text())
    run = waist["level202_certified_window"]
    shell = json.loads(shell_path.read_text())
    observations = json.loads(beacon_path.read_text())
    require(run["center"] == shell["receiver_native_address"] == observations["receiver_address"]
            and run["input_digest"] == shell["journal_sha256"] == observations["archive"]["journal_sha256"],
            "Different Level 202 preparations")
    geometry = shell["all_central_neighbours"]
    nearest = {s["source_offset"] for s in geometry}
    require(len(nearest) == 3 and all(s["central_return_version"] == 2 for s in geometry),
            "The reflectors did not share a radial return appointment")
    pairs = shell["nearest_shell_three_leg_returns"]
    require(sorted(tuple(sorted(p["reflectors"])) for p in pairs) == list(combinations(sorted(nearest), 2))
            and all(p["forward"] == p["reverse"] == 4 for p in pairs), "Different transverse tours")
    beacon = read_beacon()
    require(beacon["beacon_offset"] in nearest, "Lapse beacon is outside the surveyed shell")

    # Each leg is expressed on the same central hand. In (p4-p2)/(p2-p0)
    # the lower endpoint uses the same upper p2 in numerator and denominator.
    phases = phase_intervals(run["added_local_clock_readout"])
    p0, p2, p4 = phases[0], phases[2], phases[4]
    require(p0[2] < p2[0] and p2[2] < p4[0], "An elapsed reading is unresolved")
    chord_lower = (p4[0] - p2[2]) / (p2[2] - p0[0])
    chord_estimate = (p4[1] - p2[1]) / (p2[1] - p0[1])
    upper = lapse_upper_bound(chord_lower)
    # The independent reader reports eight decimal places. Expand the bound.
    beacon_lower = beacon["simultaneous_99_percent"][0] - 5.1e-9
    controls = []
    tetrahedron = waist["transverse_positive_control"]
    for radial, tour in zip(tetrahedron["direct_return_times"], tetrahedron["three_leg_return_times"],
                            strict=True):
        known = 1 / cosh(radial / (2 * tetrahedron["supplied_radius"]))
        # Widen the eight-decimal stored tour before applying the inequality.
        cap = lapse_upper_bound((tour - 5.1e-9 - radial) / radial)
        require(known <= cap, "The three-direction bound excluded a known static control")
        controls.append({"radial_return": radial, "known_lapse": round(known, 9),
                         "allowed_lapse_upper": ceil(cap * 1e9) / 1e9})
    return {
        "receiver": run["center"], "journal_sha256": run["input_digest"],
        "input_sha256": {str(p.relative_to(HERE.parent)): sha256(p.read_bytes()).hexdigest()
                         for p in (waist_path, shell_path, beacon_path)},
        "reflector_offsets": sorted(nearest), "radial_returns": len(geometry),
        "ordered_transverse_returns": 2 * len(pairs),
        "chord_over_diameter_estimate": round(chord_estimate, 9),
        "chord_over_diameter_joint_99_lower": floor(chord_lower * 1e9) / 1e9,
        "static_lapse_upper_from_three_tours": ceil(upper * 1e9) / 1e9,
        "independent_preselected_beacon_lapse_joint_99_lower": floor(beacon_lower * 1e9) / 1e9,
        "largest_possible_shortest_chord_ratio_at_beacon_lower":
            ceil(largest_minimum_chord(beacon_lower) * 1e9) / 1e9,
        "lapse_intervals_disjoint": upper < beacon_lower,
        "sampling_scope": "At least 98% joint coverage by a union bound on the two registered "
                          "99% count panels, under their detector models and unwrap branches.",
        "known_static_tetrahedron_controls": controls, "fixed_delay": fixed_delay_readback(observations),
        "equal_area_per_responder_test": relative_waists(shell, tetrahedron, phases),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = audit()
    if args.verify:
        require(result == json.loads(RESULT.read_text()), "Shell lapse receipt differs")
    else:
        print(json.dumps(result, indent=2))
