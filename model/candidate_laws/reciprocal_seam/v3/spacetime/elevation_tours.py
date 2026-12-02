"""Infer a bearing Gram from the central observer's closed clocked tours."""

import argparse
from itertools import combinations, product
import json
from math import asin, atan2, degrees, remainder, sqrt, tau
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from ...openwave.row_28.waist_test.heldout_geometry import clock_intervals
from ..clocks.audit import GAP, UNIT
from .tag_depth import measure as replay_tags


HERE = Path(__file__).resolve().parent


def launch_phase_width(panel):
    """Width of the single version-zero phase interval, in hand pulse units."""
    counts = panel["click_counts_by_version"]
    copies = panel["preparations_per_axis"]
    coverage = 1 - 0.01 / (2 * len(counts))
    rectangle = []
    for hits in counts[0]:
        band = binomtest(hits, copies).proportion_ci(coverage, method="exact")
        rectangle.append([band.low - 1/6, band.high - 1/6])
    cosine, sine = counts[0]
    phase = atan2(sine/copies - 1/6, cosine/copies - 1/6)
    corners = [phase + remainder(atan2(y,x) - phase, tau) for x,y in product(*rectangle)]
    return (max(corners) - min(corners)) / (GAP * UNIT)


def control(points):
    """Generate prompt optical durations, then recover unsigned elevation from durations alone."""
    rays = np.asarray(points, dtype=float)
    direct = 2 * np.linalg.norm(rays, axis=1)
    radii = direct / 2
    gram = np.eye(3)
    tours = []
    for i, j in combinations(range(3), 2):
        duration = radii[i] + np.linalg.norm(rays[i] - rays[j]) + radii[j]
        tours.append(float(duration))
        distance = duration - (direct[i] + direct[j]) / 2
        gram[i, j] = gram[j, i] = (radii[i]**2 + radii[j]**2 - distance**2) / (2*radii[i]*radii[j])
    # Volume of three unit rays, divided by the area of the two fixed rays.
    sine_squared = float(np.linalg.det(gram)) / (1 - gram[1, 2]**2)
    if not -1e-12 <= sine_squared <= 1+1e-12:
        raise ValueError("Known control has no real elevation")
    sine = sqrt(max(0.0, min(1.0, sine_squared)))
    return {
        "direct_durations_in_control_units": np.round(direct, 8).tolist(),
        "target_fixed1_target_fixed2_fixed1_fixed2_tour_durations": np.round(tours, 8).tolist(),
        "recovered_absolute_sine_of_elevation": round(sine, 8),
        "recovered_elevation_degrees": round(degrees(asin(sine)), 8),
    }


def measure():
    tagged = replay_tags()
    instruments = HERE.parents[1] / "openwave/row_28"
    survey = json.loads((instruments / "beacon_area/results.json").read_text())
    clock = json.loads((instruments / "waist_test/results.json").read_text())["level202_certified_window"]
    if (tagged["tag_transcript_sha256"] != survey["matched_echo_transcript_sha256"]
            or tagged["journal_sha256"] != clock["input_digest"]
            or str(survey["receiver_native_address"]) != clock["center"]):
        raise ValueError("The clock and tag preparations refer to different receivers")
    receipts = survey["all_central_neighbours"]
    stations = sorted(r["source_offset"] for r in receipts)
    tours = survey["nearest_shell_three_leg_returns"]
    if len(stations) != 3 or sorted(tuple(r["reflectors"]) for r in tours) != list(combinations(stations, 2)):
        raise ValueError("The three named beacons lack a transverse tour")
    direct_versions = {r["central_return_version"] for r in receipts}
    tour_versions = {r[key] for r in tours for key in ("forward", "reverse")}
    if len(direct_versions) != 1 or len(tour_versions) != 1 or direct_versions == tour_versions:
        raise ValueError("The responses do not form two distinct timestamp groups")
    hand = clock["added_local_clock_readout"]
    times = clock_intervals(hand)
    direct = times[next(iter(direct_versions))]
    tour = times[next(iter(tour_versions))]

    # For equal direct durations T and equal transverse durations L, a prompt
    # Euclidean optical model has common cosine q=1-2(L/T-1)^2. Positivity
    # of ||u1+u2+u3||²=3+6q requires q>=-1/2 in every spatial dimension.
    # The separate duration bounds L_low and T_high use opposite ends
    # of the same launch phase. The ratio (a4-a0)/(a2-a0) increases with
    # a0 when a4>a2; its actual minimum uses the single lower launch phase.
    # This adds the launch-box width back to L_low when using T_high.
    if tour[0] <= direct[2] or direct[0] <= 0:
        raise ValueError("The phase windows no longer order launch, direct and tour")
    launch_width = launch_phase_width(hand)
    ratio_lower = (tour[0] + launch_width) / direct[2]
    geometric_limit = 1 + sqrt(3)/2
    q_upper = 1 - 2*(ratio_lower - 1)**2
    gap = tour[0] + launch_width - geometric_limit * direct[2]
    if ratio_lower <= geometric_limit:
        raise ValueError("A prompt bearing Gram is now possible in the joint clock bands")

    fit = json.loads((HERE.parent / "observer_tests/causality/order-geometry.json").read_text())
    target = fit["nonplanar_order_witness"]["owner_given_nonzero_z"]
    home = survey["receiver_offset"]
    anchors = sorted(set(stations) - {target})
    if len(anchors) != 2:
        raise ValueError("Control placements use a different target")
    xy = {owner: (x,y) for (owner, v), (_,x,y) in
          zip(fit["events_in_coordinate_order"], fit["flat_two_space_one_time_coordinates_t_x_y"], strict=True)
          if v == 1}
    controls = []
    for h in (0, fit["nonplanar_order_witness"]["chosen_z_chart_units"]):
        points = [(xy[s][0]-xy[home][0], xy[s][1]-xy[home][1], h if s == target else 0)
                  for s in [target, *anchors]]
        found = control(points)
        radius = float(np.linalg.norm(points[0]))
        if abs(found["recovered_absolute_sine_of_elevation"] - abs(h)/radius) > 1e-7:
            raise ValueError("The optical controls fail to recover their known elevation")
        controls.append({"target_control_range": radius, **found})
    return {
        "schema": "reciprocal-seam-v3.elevation-from-tours.v1",
        "observer_offset": home, "landmarks": stations, "target_offset": target,
        "journal_sha256": tagged["journal_sha256"], "tag_transcript_sha256": tagged["tag_transcript_sha256"],
        "shared_direct_duration_joint_99_lower_estimate_upper": np.round(direct, 9).tolist(),
        "shared_tour_duration_joint_99_lower_estimate_upper": np.round(tour, 9).tolist(),
        "launch_phase_box_width_in_pulses": round(launch_width, 9),
        "ratio_lower_using_separate_duration_intervals": round(tour[0] / direct[2], 9),
        "ratio_lower_retaining_shared_launch_phase": round(ratio_lower, 9),
        "maximum_equiangular_prompt_ratio_any_euclidean_dimension": round(geometric_limit, 9),
        "maximum_common_direction_cosine_in_clock_bands": round(q_upper, 9),
        "upper_bound_on_gram_eigenvalue_for_sum_direction": round(1 + 2*q_upper, 9),
        "gap_in_pulses_at_closest_joint_phase_rectangle_corner": round(gap, 9),
        "per_duration_additional_systematic_error_allowing_rectangle_to_touch_limit": round(gap/(1+geometric_limit), 9),
        "synthetic_prompt_optical_controls": controls,
        "scope": "Common direct and transverse clock readings give two timestamps. Their joint bands are conditional on independent calibrated hand preparations and the declared per-commit clock convention. No coordinate or port-direction data enter the observed Gram test. It excludes stationary, prompt, reciprocal Euclidean optical ranges for this instrument in any spatial dimension. A common nonnegative wait per leg also fails because it mixes the prompt ratio with 3/2. Route-specific waits, time binning, optical curvature or further clock errors require different models. The two simulated optical controls test the estimator on supplied geometry.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        if result != json.loads((HERE / "elevation-tours.json").read_text()):
            raise ValueError("Elevation tour check differs from the audit receipt")
    else:
        print(json.dumps(result, indent=2))
