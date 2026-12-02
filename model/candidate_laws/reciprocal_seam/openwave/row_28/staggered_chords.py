"""Test staggered circumference and angular chord readings at the two Level 202 reflectors."""

import argparse
import ast
from hashlib import sha256
from itertools import combinations, product
import json
from math import acos, acosh, asin, cos, degrees, isclose, pi, sin, sinh, sqrt
from pathlib import Path

if __package__:
    from .read_beacon_evidence import read as read_beacon
else:
    from read_beacon_evidence import read as read_beacon


HERE = Path(__file__).resolve().parent
RANK = HERE / "../../v3/spacetime/rank-attachment.json"
CARRIER = HERE / "../../../../executable_model/carrier.py"
RESULT = HERE / "staggered-chords.json"


def topology(edges, nodes):
    remaining = set(nodes)
    components = 0
    edge_count = sum(len(edges[i] & nodes) for i in nodes) // 2
    while remaining:
        components += 1
        pending = [remaining.pop()]
        while pending:
            newly_seen = edges[pending.pop()] & remaining
            pending.extend(newly_seen)
            remaining.difference_update(newly_seen)
    return {
        "stations": len(nodes),
        "edges": edge_count,
        "components": components,
        "cycle_rank": edge_count - len(nodes) + components,
    }


def read_slow_gram(carrier, port_ids):
    # Read the actual one-cell incidence without executing the rest of the simulator.
    syntax = ast.parse(carrier.read_text())
    (value,) = [
        stmt.value
        for stmt in syntax.body
        if isinstance(stmt, ast.Assign)
        and any(isinstance(v, ast.Name) and v.id == "CELL_SEAMS" for v in stmt.targets)
    ]
    edges = ast.literal_eval(value)
    adjacency = [[0] * 12 for _ in range(12)]
    for i, j in edges:
        adjacency[i][j] = adjacency[j][i] = 1
    if len(edges) != 30 or any(sum(row) != 5 for row in adjacency):
        raise ValueError("Different single-cell port geometry")

    def shifted(s):
        return [[adjacency[i][j] - (s if i == j else 0) for j in range(12)] for i in range(12)]

    def multiply(left, right):
        return [[sum(x * y for x, y in zip(row, col)) for col in zip(*right)] for row in left]

    root = sqrt(5)
    # Spectral projector at +sqrt(5) of the icosahedral adjacency, independently checked below.
    numerator = multiply(multiply(shifted(5), shifted(-1)), shifted(-root))
    denom = (root - 5) * (root + 1) * 2 * root
    proj = [[v / denom for v in row] for row in numerator]
    twice, acted = multiply(proj, proj), multiply(adjacency, proj)
    if any(
        abs(twice[i][j] - proj[i][j]) > 1e-12 or abs(acted[i][j] - root * proj[i][j]) > 1e-12
        for i in range(12)
        for j in range(12)
    ) or not isclose(sum(proj[i][i] for i in range(12)), 3):
        raise ValueError("Native slow spectral projector failed its rank or eigenvalue check")
    i, j = port_ids
    return proj[i][j] / sqrt(proj[i][i] * proj[j][j])


def finite_symmetry_control():
    """Keep all point measurements at the twelve vertices while varying a smooth interpolated surface."""
    phi = (1 + sqrt(5)) / 2
    normalize = lambda v: tuple(t / sqrt(sum(x * x for x in v)) for t in v)
    dot = lambda u, v: sum(a * b for a, b in zip(u, v))
    vertices = [
        normalize(v)
        for a, b in product((-1, 1), repeat=2)
        for v in ((0, a, b * phi), (a, b * phi, 0), (b * phi, 0, a))
    ]
    faces = [
        t
        for t in combinations(vertices, 3)
        if all(isclose(dot(a, b), 1 / sqrt(5)) for a, b in combinations(t, 2))
    ]
    centers = [normalize(tuple(sum(x) for x in zip(*face))) for face in faces]
    gap = acos(max(dot(a, b) for a, b in combinations(centers, 2)))
    clearance = acos(max(dot(c, v) for c in centers for v in vertices))
    inner, outer = 0.1, 0.2
    if len(faces) != 20 or gap <= 2 * outer or clearance <= outer:
        raise ValueError("The symmetric surface perturbation touches a sampled vertex or another cap")
    # On each inner cap the local area element is four times the original sphere's.
    # Where the smooth taper has radial factor >=1 the area element is at least its original value.
    increase = 3 * len(faces) * (1 - cos(inner)) / 2
    return {
        "full_point_bearings_and_radii_kept": len(vertices),
        "all_straight_bulk_chords_kept": 66,
        "face_centred_caps": len(faces),
        "cap_inner_and_outer_angles_radians": [inner, outer],
        "nearest_cap_centres_radians": gap,
        "nearest_sampled_port_to_cap_centre_radians": clearance,
        "interpolated_area_increase_fraction_lower_bound": increase,
        "scope": "Finite samples and exact icosahedral symmetry admit distinct smooth surface interpolations in a fixed Euclidean ambient metric. The bulged surface is not a geodesic sphere of fixed radius.",
    }


def audit(carrier, rank_path):
    ball_path, guide_path = HERE / "level202-v16-enrolled-ball.json", HERE / "transverse-guide.json"
    ball, guide, rank, area, observations = [
        json.loads(p.read_text())
        for p in (
            ball_path,
            guide_path,
            rank_path,
            HERE / "beacon_area/results.json",
            HERE / "beacon_observation/results.json",
        )
    ]
    if (
        sha256(ball_path.read_bytes()).hexdigest() != guide["compact_ball_sha256"]
        or rank["journal_sha256"] != ball["journal_file_sha256"]
        or rank["material_sha256"] != ball["inputs_sha256"]
    ):
        raise ValueError("Different observer or native inputs")
    depth = {i: v for i, v, _, _ in ball["central_first_receipts"]}
    edges = {i: {p for _, p in peers} for i, _, peers in ball["enrolled_owners"]}
    annuli = []
    for echo in area["all_echo_shells"]:
        k = echo["return_version"] // 2
        reflectors = set(echo["responder_offsets"])
        if any(depth[n] != k for n in reflectors):
            raise ValueError("Mismatched echo and depth shells")
        row = {
            "central_depth": k,
            "echo_reflectors": len(reflectors),
            "all_native_stations_at_depth": sum(v == k for v in depth.values()),
        }
        for name, low, high in (
            ("inner_relays", k - 1, k),
            ("outer_relays", k, k + 1),
            ("inner_and_outer_relays", k - 1, k + 1),
            ("two_layer_control", k - 2, k + 2),
        ):
            row[name] = topology(edges, {n for n, v in depth.items() if low <= v <= high})
        annuli.append(row)
    central = ball["central_key_offset"]
    nearest = area["all_echo_shells"][0]["responder_offsets"]
    relays = [
        {"reflectors": [a, b], "possible_intermediates": sorted(edges[a] & edges[b])}
        for a, b in combinations(nearest, 2)
    ]
    m = guide["guide_measurements"]
    stations = rank["nearest_landmark_test"]["landmarks_by_native_slot"]
    pair = [m["short_detour"]["source"], m["short_detour"]["receiver"]]
    ids = [rank["central_ingress_mouth_ids"][stations.index(n)] for n in pair]
    cosine = read_slow_gram(carrier, ids)
    if not isclose(cosine, -1 / sqrt(5)):
        raise ValueError("Named port correlation changed")
    a, b = [m[n]["range_joint_99"][1] for n in ("center_to_beacon", "center_to_second")]
    d = m["short_detour"]["range_joint_99"][0]
    if not (max(a, b) < d <= a + b):
        raise ValueError("The angle lower bound requires the recorded long side regime")
    # The flat cosine increases with each radial length and decreases with the opposite chord in this regime.
    min_angle = degrees(acos((a * a + b * b - d * d) / (2 * a * b)))

    def chord_bound(g):
        return sqrt(a * a + b * b - 2 * a * b * g)

    q_low, q_high = read_beacon()["simultaneous_99_percent"]
    if not 0 < q_low < 1 <= q_high:
        raise ValueError("Different static beacon ratio branch")
    # read_beacon reports rounded limits to eight decimals. Expand the lower limit before inference.
    x_max = acosh(1 / (q_low - 5e-9))
    inflation = sinh(x_max) / x_max
    # On the centered static optical branch, both reflectors would have the common radial
    # range a0. q=sech(a0/R); d=2R asinh(sinh(a0/R) sin(theta/2)).
    # asinh(z)<=z and sinh(x)/x increases, so the following upper bound holds for all R.
    static_upper = 2 * min(a, b) * inflation * sqrt((1 - cosine) / 2)
    static_min_angle = degrees(2 * asin(d / (2 * min(a, b) * inflation)))
    (center_meter,) = [
        s for s in observations["archive"]["four_stations_native_bookings"] if s["key_offset"] == central
    ]
    return {
        "central_offset": central,
        "selected_reflector_offsets": pair,
        "native_ingress_mouth_ids": ids,
        "compact_ball_sha256": guide["compact_ball_sha256"],
        "guide_receipt_sha256": sha256(guide_path.read_bytes()).hexdigest(),
        "registered_mouth_file_sha256": rank["native_mouth_table_sha256"],
        "source_signed_word_at_centre": rank["source_primary_write_survey"][
            "home_signed_primary_write_by_mouth"
        ],
        "central_native_material_booking": center_meter,
        "nearest_shell_two_step_paths": relays,
        "annuli": annuli,
        "full_ball_graph": topology(edges, set(edges)),
        "inference_on_relays": "Each one-layer annulus includes every native station at depths k-1 through k+1. Zero cycle rank excludes any non-retracing staggered circumference in the tested annulus. A cycle of pair labels obtained by contracting the same central relay is not a closed non-retracing trail of native links.",
        "flat_optical_chord_test": {
            "native_slow_cosine": cosine,
            "native_hardware_angle_degrees": degrees(acos(cosine)),
            "radial_upper_bounds": [a, b],
            "short_detour_lower_bound": d,
            "straight_chord_upper_if_hardware_angle_is_sky_angle": chord_bound(cosine),
            "straight_chord_upper_if_regular_planar_120_degrees": chord_bound(-0.5),
            "minimum_possible_flat_sky_angle_degrees_if_all_three_ranges_are_direct": min_angle,
            "conditional_simultaneous_coverage_of_ranges": 0.99,
        },
        "static_optical_chord_test": {
            "preselected_crest_ratio_bounds": [q_low, q_high],
            "maximum_common_optical_radius_over_horizon_radius": x_max,
            "chord_upper_on_hardware_angle_hypothesis": static_upper,
            "minimum_sky_angle_degrees_if_ranges_are_direct": static_min_angle,
            "joint_sampling_coverage_lower_bound_by_union": 0.98,
            "premises": "Both guides read prompt direct optical geodesic lengths on one centered static de Sitter shell. The identifiable crests carry proper source to central periods. The conditional hardware prediction also identifies the two mouth vectors with the sky directions.",
        },
        "finite_symmetry_control": finite_symmetry_control(),
        "proper_area": None,
        "verdict": "The measured detour cannot be that direct chord under the tested angle and metric identifications. The hardware response and ingress identify ports; the central native record supplies no independently calibrated sky-angle measurement. Wider annuli can have genuine circuits. Converting one of their path lengths into the circumference or area of a single effective shell requires a further observational attachment.",
    }


def agrees(expected, measured):
    if isinstance(expected, dict):
        return isinstance(measured, dict) and expected.keys() == measured.keys() and all(
            agrees(value, measured[key]) for key, value in expected.items()
        )
    if isinstance(expected, list):
        return isinstance(measured, list) and len(expected) == len(measured) and all(
            agrees(a, b) for a, b in zip(expected, measured)
        )
    if isinstance(expected, float):
        return isinstance(measured, float) and isclose(expected, measured, rel_tol=1e-12, abs_tol=1e-12)
    return expected == measured


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--carrier", type=Path, default=CARRIER)
    cli.add_argument("--rank", type=Path, default=RANK)
    cli.add_argument("--verify", action="store_true")
    opts = cli.parse_args()
    data = audit(opts.carrier, opts.rank)
    if opts.verify:
        if not agrees(json.loads(RESULT.read_text()), data):
            raise ValueError("Chord or circumference replay differs")
        print("Verified the eight annuli, both angular bounds and the symmetry control.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
