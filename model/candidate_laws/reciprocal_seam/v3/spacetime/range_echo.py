"""Test the two exact order placements against observer 0's named clocked tags."""

import argparse
from itertools import combinations
import json
from math import dist, isclose
from pathlib import Path

from ...openwave.row_28.waist_test.heldout_geometry import clock_intervals
from ..observer_tests.causality.order_geometry import analyze
from .tag_depth import measure as replay_tags


HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(path.read_text())


def rounded(values):
    return [round(value, 7) for value in values]


def measure():
    causal = HERE.parent / "observer_tests/causality"
    order = analyze(load(causal / "observer-past.json"))
    if order != load(causal / "order-geometry.json"):
        raise ValueError("Different event placements")
    tags = replay_tags()
    surveys = HERE.parents[1] / "openwave/row_28"
    survey = load(surveys / "beacon_area/results.json")
    clock = load(surveys / "waist_test/results.json")["level202_certified_window"]
    if (tags["tag_transcript_sha256"] != survey["matched_echo_transcript_sha256"]
            or tags["causal_order_uncompressed_sha256"] != order["source_order_uncompressed_sha256"]
            or tags["journal_sha256"] != clock["input_digest"]
            or str(survey["receiver_native_address"]) != clock["center"]):
        raise ValueError("Tag, clock and order must refer to the same central observer and archive")
    home = survey["receiver_offset"]
    moved = order["nonplanar_order_witness"]["owner_given_nonzero_z"]
    height = order["nonplanar_order_witness"]["chosen_z_chart_units"]
    receipts = survey["all_central_neighbours"]
    anchors = sorted(r["source_offset"] for r in receipts if r["source_offset"] != moved)
    matched, = (r for r in receipts if r["source_offset"] == moved)
    booking = matched["terminal_booking_by_source"]
    if booking is None or booking["source"] != moved or booking["receiver"] == home:
        raise ValueError("Reassess the landmark's material clock and its receiver")
    points = {owner: (*coord[1:], 0) for (owner, version), coord in
              zip(order["events_in_coordinate_order"], order["flat_two_space_one_time_coordinates_t_x_y"],
                  strict=True) if version == 1}
    if set(points) != {home, moved, *anchors} or len(anchors) != 2:
        raise ValueError("Missing version-one landmark or fixed anchor")
    direct_versions = {r["central_return_version"] for r in receipts}
    tours = survey["nearest_shell_three_leg_returns"]
    if {tuple(r["reflectors"]) for r in tours} != set(combinations(sorted([moved, *anchors]), 2)):
        raise ValueError("Missing named tour")
    tour_versions = {r[k] for r in tours for k in ("forward", "reverse")}
    if len(direct_versions) != 1 or len(tour_versions) != 1:
        raise ValueError("Re-evaluate the timestamp pairing")
    direct_version, = direct_versions
    tour_version, = tour_versions
    times = clock_intervals(clock["added_local_clock_readout"])
    direct, tour = times[direct_version], times[tour_version]
    reference = dist(points[home], points[anchors[0]])
    if reference != dist(points[home], points[anchors[1]]):
        raise ValueError("Unequal fixed-anchor radii")
    anchor_ratio = 1 + dist(*(points[a] for a in anchors)) / (2 * reference)
    max_ratio_with_wait = max(anchor_ratio, 1.5)
    if max_ratio_with_wait * direct[2] >= tour[0]:
        raise ValueError("The common nonnegative wait model is no longer excluded")
    arms = []
    for z in (0, height):
        placement = dict(points)
        placement[moved] = (*placement[moved][:2], z)
        radius = dist(placement[home], placement[moved])
        predicted = [time * radius / reference for time in direct]
        # Explicit common scale, chosen to give both placements nonnegative
        # excess transit on each named leg. These waits are inferred nuisance
        # parameters, not instrument readings. A relay leg may include several hops.
        scale = 0.01
        delays = {}
        for i, j in combinations(sorted(placement), 2):
            elapsed = direct[1] / 2 if home in (i, j) else tour[1] - direct[1]
            excess = elapsed - scale * dist(placement[i], placement[j])
            if excess < 0:
                raise ValueError("Negative excess for the proposed example")
            delays[i, j] = excess

        def elapsed(i, j):
            return scale * dist(placement[i], placement[j]) + delays[tuple(sorted((i, j)))]

        for i in (moved, *anchors):
            if not isclose(2 * elapsed(home, i), direct[1]):
                raise ValueError("Different direct-time witness")
        for row in tours:
            i, j = row["reflectors"]
            if not isclose(elapsed(home, i) + elapsed(i, j) + elapsed(j, home), tour[1]):
                raise ValueError("Different tour-time witness")
        # The pulse hand applied one declared exposure per central commit.
        # Its ideal durations 2 and 4 are also within the measurement bands.
        # These values respect t=100*version at the same 0.01 chart scale.
        exact_direct, exact_tour = direct_version, tour_version
        if not (direct[0] <= exact_direct <= direct[2] and tour[0] <= exact_tour <= tour[2]):
            raise ValueError("Hand readings exclude the ideal exposures")
        ideal_delays = {}
        for i, j in delays:
            elapsed_ideal = exact_direct/2 if home in (i, j) else exact_tour - exact_direct
            ideal_delays[i, j] = elapsed_ideal - scale * dist(placement[i], placement[j])
        if min(ideal_delays.values()) < 0:
            raise ValueError("Negative delay under the declared central pulse convention")
        arms.append({
            "target_z": z, "target_chart_range": radius,
            "target_to_anchor_range_ratio": round(radius / reference, 7),
            "predicted_target_direct_pulses_lower_estimate_upper": rounded(predicted),
            "intervals_overlap_for_target_direct_return":
                predicted[0] <= direct[2] and direct[0] <= predicted[2],
            "reciprocal_excess_time_witness": {
                "pulses_per_chart_unit": scale,
                "leg_delays_pulses": [[i, j, round(v, 7)] for (i, j), v in delays.items()],
                "central_direct_and_three_leg_routes_reproduced": len(receipts) + 2 * len(tours),
                "alternative_at_declared_hand_exposures_2_and_4":
                    [[i, j, round(v, 7)] for (i, j), v in ideal_delays.items()],
            },
        })
    return {
        "schema": "reciprocal-seam-v3.range-echo.v1",
        "observer_offset": home, "moved_landmark_offset": moved,
        "central_slot": matched["central_slot"], "native_first_arrival_version": matched["first_archived_version"],
        "native_shared_load": matched["shared_load"], "fixed_anchor_offsets": anchors,
        "moved_landmark_terminal_material_booking": booking,
        "reference_chart_radius": reference, "journal_sha256": tags["journal_sha256"],
        "tag_transcript_sha256": tags["tag_transcript_sha256"],
        "order_sha256": tags["causal_order_uncompressed_sha256"],
        "direct_return_version": direct_version, "three_leg_return_version": tour_version,
        "clock_pulses_lower_estimate_upper_99_joint":
            {"three_direct_tags_one_timestamp": rounded(direct), "six_tours_one_timestamp": rounded(tour)},
        "target_placements": arms,
        "fixed_anchor_tour_control": {
            "conditional_formula": "T_tour/T_direct = 1 + distance(anchor_1,anchor_2)/(2*anchor_radius) for prompt Euclidean legs and one positive conversion.",
            "ratio": round(anchor_ratio, 7),
            "predicted_prompt_tour_pulses": rounded([t * anchor_ratio for t in direct]),
            "adding_one_common_nonnegative_wait_per_leg":
                "The new ratio is a weighted mean of the prompt ratio and 3/2 (three versus two legs).",
            "maximum_wait_model_tour_pulses": round(max_ratio_with_wait * direct[2], 7),
            "gap_below_measured_lower_bound_pulses": round(tour[0] - max_ratio_with_wait * direct[2], 7),
        },
        "scope": "Three native first receipts identify the landmarks. Echo tags and the per-commit pulse hand are additional instruments on matched preparations. Tags returning on the same version share a single clock estimate. The direct folds cannot be interpreted as independent clock draws. The fixed-anchor tour at a different version rejects the common prompt optical calibration in both placements at the registered joint coverage, conditional on the hand model. Allowing leg-specific reciprocal excess times fits the reported central duration estimates in both charts. No measured proper length, optical signal or measured excess time is inferred.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        if result != load(HERE / "range-echo.json"):
            raise ValueError("Different clocked-landmark receipt")
    else:
        print(json.dumps(result, indent=2))
