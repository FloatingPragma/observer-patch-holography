"""Recheck the finite order, bound a future angle readout, and label two trial clocks."""

from argparse import ArgumentParser
from decimal import Decimal, localcontext
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import isqrt, sqrt, atan2, degrees
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAW = HERE.parent
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
RELEASE = "20261203-electric-seams-v1"


def require(condition, why):
    if not condition:
        raise ValueError(why)


def read(path):
    raw = path.read_bytes()
    raw = gzip.decompress(raw) if path.suffix == ".gz" else raw
    return json.loads(raw), sha256(raw).hexdigest()


def diamond(past, home):
    nodes = [tuple(e) for e in past["events_owner_offset_and_journal_version"]]
    to_id = {event: i for i, event in enumerate(nodes)}
    begin, end = (to_id[(home, n)] for n in (0, 4))
    up, down = {}, {}
    for a, b in past["covering_edges_earlier_later_ids"]:
        if nodes[b][1] <= 4:
            up.setdefault(a, set()).add(b)
            down.setdefault(b, set()).add(a)

    def reach(start, edges):
        seen, frontier = set(), {start}
        while frontier:
            seen.update(frontier)
            frontier = set().union(*(edges.get(v, set()) for v in frontier)) - seen
        return seen

    ids = reach(begin, up) & reach(end, down)
    ahead = {v: reach(v, up) - {v} for v in ids}
    return {nodes[i] for i in ids}, {(nodes[i], nodes[j]) for i in ids for j in ids if j in ahead[i]}


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def cosine_box(u, v):
    """An exact rational enclosure of dot(u,v)/sqrt(dot(u,u)*dot(v,v))."""
    scale = 10**12
    lo_int = isqrt(dot(u, u) * dot(v, v) * scale**2)
    lo, hi = Q(lo_int, scale), Q(lo_int + 1, scale)
    return sorted([dot(u, v) / lo, dot(u, v) / hi])


def determinant(a, b, c):
    return 1 + 2*a*b*c - a*a - b*b - c*c


def measure():
    past, past_sha = read(HERE / "causal-order.json.gz")
    require((past["release"], past["run_manifest_sha256"]) == (RELEASE, MANIFEST), "Wrong slice")
    fit, fit_sha = read(LAW / "observer_tests/causality/order-geometry.json")
    bearing, bearing_sha = read(LAW / "spacetime/range-bearing.json")
    held, held_sha = read(LAW / "spacetime/range-order.json")
    tours, tours_sha = read(LAW / "spacetime/elevation-tours.json")
    resolution, resolution_sha = read(LAW / "spacetime/elevation-resolution.json")
    home = bearing["observer_offset"]
    nodes, relations = diamond(past, home)
    coords = dict(zip((tuple(n) for n in fit["events_in_coordinate_order"]),
                      fit["flat_two_space_one_time_coordinates_t_x_y"], strict=True))
    require(nodes == coords.keys() and len(nodes) == 19 and len(relations) == 81,
            "The witness no longer matches the current electric-release causal order")
    require(len(list(combinations(nodes, 2))) - len(relations) == 90, "Unexpected pair counts")
    target, left, right = bearing["landmarks_by_native_slot"]
    require(target == fit["nonplanar_order_witness"]["owner_given_nonzero_z"], "Target changed")
    depth = fit["nonplanar_order_witness"]["chosen_z_chart_units"]
    for h in (0, depth):
        chart = set()
        for a, b in product(nodes, repeat=2):
            dt, dx, dy = (y-x for x, y in zip(coords[a], coords[b], strict=True))
            dz = h * ((a[0] == target) - (b[0] == target))
            if dt > 0 and dt*dt > dx*dx+dy*dy+dz*dz:
                chart.add((a, b))
        require(chart == relations, f"Order mismatch for depth {h}")

    rays = [(*coords[(owner, 1)][1:], depth if owner == target else 0) for owner in (target, left, right)]
    require(coords[(home, 1)][1:] == [0, 0] and rays[1][1] * rays[2][1] < 0, "Different plane")
    projections = [cosine_box(u, v) for u, v in combinations(rays, 2)]
    # If each true angle is within 2 degrees of its predicted centre, |delta cos|
    # <= 2*pi/180 < 7/200. Enlargement covers all such angles independently.
    eps = Q(7, 200)
    box = [(lo - eps, hi + eps) for lo, hi in projections]
    # D is separately concave, so its minimum over a box occurs at a corner.
    lower = min(determinant(*corner) for corner in product(*box))
    require(lower > 0, "Requested angular precision does not discriminate all planes")
    cross_z = rays[1][0]*rays[2][1]-rays[1][1]*rays[2][0]
    nominal = Q((depth*cross_z)**2, dot(rays[0], rays[0])*dot(rays[1], rays[1])*dot(rays[2], rays[2]))
    angle = degrees(atan2(depth, sqrt(dot((*rays[0][:2], 0), (*rays[0][:2], 0)))))
    require(abs(angle - bearing["chart_predictions"][1]["elevation_above_two_fixed_bearings_degrees"]) < 1e-7,
            "Elevation differs from original witness")

    with localcontext() as ctx:
        ctx.prec = 40
        tp = Decimal("5.391247e-44")
        cell_ratio = Decimal("1.6309682414").sqrt()
        clock = [{"frames": n, "planck_per_update_seconds": str(n * tp),
                  "cell_crossing_per_update_seconds": f"{n * tp * cell_ratio:.11E}"}
                 for n in (1, 4, 48, 52, 3000, 7904, 49151)]
        conditional_hdelta = Decimal("55.26745") * 1000 / Decimal("3.0856775814913673e22") * 7904 * tp

    return {
        "release": RELEASE, "run_manifest_sha256": MANIFEST,
        "source_digests_sha256": {"order_uncompressed": past_sha, "short_witness": fit_sha,
                                  "bearing": bearing_sha, "fifth_landmark": held_sha,
                                  "clocked_tours": tours_sha, "arrival_resolution": resolution_sha},
        "home": home, "target_and_two_references": [target, left, right],
        "matched_closed_interval": {"first_version": 0, "last_version": 4, "events": 19,
                                    "comparable_pairs": len(relations), "incomparable_pairs": 90},
        "supplied_placements_not_measurements": {
            "planar_rays_xyz": [[x, y, 0] for x, y, _ in rays],
            "nonplanar_rays_xyz": [list(ray) for ray in rays],
            "target_elevation_degrees": [0, round(angle, 8)],
            "target_ranges_chart_units": [w["target_chart_range"] for w in bearing["chart_predictions"]],
            "nonplanar_unit_bearing_gram_det_exact": str(nominal),
        },
        "held_geometric_calibration_controls": {
            "fifth_landmark_resolving_comparisons_same_threshold": held["sensitive_pairs_all_incomparable"],
            "fifth_landmark_planar_shifted_can_match": held["planar_75_with_fifth_shifted_to_x_minus_74"],
            "largest_held_arrival_disagreement_in_versions": resolution["largest_difference_between_held_predictions_versions"],
            "clocked_tours_ratio_joint99_lower": tours["ratio_lower_retaining_shared_launch_phase"],
            "prompt_euclidean_limit_for_this_instrument": tours["maximum_equiangular_prompt_ratio_any_euclidean_dimension"],
        },
        "future_angle_requirement": {
            "scope": "New calibrated look directions at the same receiver and frame. Not a measurement from these journals or from port labels.",
            "degree_band_around_each_nonplanar_prediction": 2,
            "nominal_pair_angles_degrees": bearing["chart_predictions"][1]["angle_degrees_target_fixed1_target_fixed2_fixed1_fixed2"],
            "maximum_cosine_error_used": str(eps),
            "gram_determinant_lower_bound_conservative": int(lower * 100000) / 100000,
            "criterion": "If simultaneous angle bands lie inside these windows, every planar Gram is excluded in the declared common spatial frame.",
        },
        "seconds_if_assigned": {
            "planck_time_seconds_nominal": str(tp), "area_in_planck_length_squared": "1.6309682414",
            "scope": "Rows label elapsed time only under one duration per journal update. The row of 52 may separately be read as actual booked pulses in the beacon instrument. No common cosmic origin or phase hand per archived update is measured.",
            "clock_scaling_table": clock,
            "vacuum_H_times_7904_planck_times_if_horizon_and_clock_assigned": f"{conditional_hdelta:.10E}",
        }
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "readout-geometry.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = measure()
    if args.verify:
        require(data == json.loads(args.output.read_text()), "Held readouts differ")
    else:
        args.output.write_text(json.dumps(data, indent=2) + "\n")
