"""Try a shared three-view sightline on the registered Level 202 six-cycle."""

import argparse
from collections import defaultdict
import json
from math import asin, degrees, log, radians, sin, sqrt
from pathlib import Path

import numpy as np

from ..level202_observer import file_hash
from ..observer_tests.photon.native_flight_timing import FOOTPRINT, PARTNER, SOURCE, require
from .rank_attachment import PORT_SHA
from .stationary_tag import SHOTS, acquire
from .stationary_tag_repeat import angle, fit


HERE = Path(__file__).resolve().parent
V3 = HERE.parent
RECEIPT = HERE / "three_view_range.json"
RING_RECEIPT = V3 / "observer_tests/photon/flight-baseline-test.json"
SEED = 202612030924
# Four placements (two with their mirror), three observers, 19 binary means each.
EPS = sqrt(2 * log(2 * 4 * 3 * 19 / 0.01) / SHOTS)


def native(material, ports, rings, target, viewers):
    run = json.loads((V3 / "runs/level202-r3000/level202-central.json").read_text())
    n = run["buffered_owners"]
    pins = {name: run["inputs_sha256"][name] for name in
            ("keys.u64", "neighbors.u32", "reverse.u8", "rows.u8", "core-mask.u8")}
    for name, digest in pins.items():
        require(file_hash(material / name) == digest, f"Changed native input {name}")
    require(file_hash(ports) == PORT_SHA, "Changed Level 202 mouth survey")
    keys = np.memmap(material / "keys.u64", dtype="<u8", shape=(n,), mode="r")
    peers = np.memmap(material / "neighbors.u32", dtype="<u4", shape=(n, 3), mode="r")
    back = np.memmap(material / "reverse.u8", dtype="u1", shape=(n, 3), mode="r")
    rows = np.memmap(material / "rows.u8", dtype="u1", shape=(n, 48), mode="r")
    mouths = np.memmap(ports, dtype="u1", shape=(n, 3), mode="r")
    core = np.memmap(material / "core-mask.u8", dtype="u1", shape=(n,), mode="r")

    def index(key):
        i = int(keys.searchsorted(key))
        require(i < n and int(keys[i]) == key and core[i] == rows[i, 47] == 1,
                f"Unknown or uncertified owner {key}")
        return i

    def link(i, s):
        j, t = int(peers[i, s]), int(back[i, s])
        require(j < n and t < 3 and peers[j, t] == i and back[j, t] == s and core[j] == rows[j, 47] == 1,
                "Missing certified reciprocal mouth")
        return j, t

    def enrolled(i):
        first_depth, first_load = 65536, int(rows[i, 0])
        links = []
        for s in range(3):
            j, t = link(i, s)
            a, b = int(rows[i, 4 + s]), int(rows[j, 4 + t])
            depth = int.from_bytes(rows[i, 8 + 2*s:10 + 2*s], "little")
            reciprocal = int.from_bytes(rows[j, 8 + 2*t:10 + 2*t], "little")
            mutual = ((int(rows[i, 7]) >> s) & 1) & ((int(rows[j, 7]) >> t) & 1)
            require(depth == reciprocal and mutual == (depth > 0) == (a >> 4 != 3)
                    and a >> 4 == b >> 4, "Disputed sharp seam grant")
            if mutual:
                require(a & 3 == (b >> 2) & 3 and b & 3 == (a >> 2) & 3, "Disputed sharp overlap")
                if depth < first_depth:
                    first_load, first_depth = a & 3, depth
                links.append((s, j, t))
        require(first_load == int(rows[i, 0]), "First shared load differs from the sealed origin")
        return links

    i = index(target)
    require(rows[i, 2] == 2 and peers[i, rows[i, 3]] == index(PARTNER), "Wrong formed preparation")
    for h, k, s, m1, t, m2 in rings:
        j, l = index(h), index(k)
        require((s, l, t) in enrolled(j) and mouths[j, s] == m1 and mouths[l, t] == m2,
                "Six-cycle mouth receipt differs from the registered fixture")

    def forward(reverse_dispatch):
        # The native one-origin rule accepts the first nonempty version and the
        # lowest receiving slot within that version. Replay only its causal cone.
        first, front = {i: (0, 3, ())}, [i]
        for version in range(1, 4):
            arrivals = defaultdict(list)
            for sender in sorted(front, reverse=reverse_dispatch):
                for _, j, t in enrolled(sender):
                    if j not in first:
                        arrivals[j].append(t)
            for j, slots in arrivals.items():
                first[j] = (version, min(slots), tuple(sorted(slots)))
            front = sorted(arrivals)
        return first

    first = forward(False)
    require(first == forward(True), "A dispatch-order change altered the shared fact")
    records = []
    for who in viewers:
        j = index(who)
        version, slot, alternatives = first[j]
        raw = rows[j]
        links_to_source = [s for s, k, _ in enrolled(j) if k == i]
        require(not links_to_source, "An observer was chosen inside the source's terminal reach")
        records.append({"viewer": who, "sealed_tag": [target, int(rows[i, 0])], "report_version": version,
                        "first_supplier_slot": slot, "first_supplier_mouth": int(mouths[j, slot]),
                        "equally_early_slots": alternatives, "terminal_receive_bytes": list(map(int, raw[37:40])),
                        "local_terminal_clock_present": bool(raw[33] != 255),
                        "direct_native_target_bearing": None})

    parents = sorted({int(k) >> 2 for k in [target, *viewers]})
    chart_edges = []
    for parent in parents:
        acquired = []
        for k in range(parent * 4, parent * 4 + 4):
            j = index(k)
            raw = rows[j]
            if raw[22] != 1:
                continue
            s = int(raw[23])
            l, t = link(j, s)
            end = int(keys[l])
            other = rows[l]
            src_result = raw[31:33] if raw[2] == 1 else raw[35:37] & 1
            copy = int(src_result[0])*2 + int(src_result[1]) + 8*int(raw[2])
            require((s, l, t) in enrolled(j) and end >> 2 == parent and 3 in (k % 4, end % 4)
                    and (int(raw[25]), int(raw[26])) == (int(mouths[j, s]), int(mouths[l, t]))
                    and int(other[37+t]) == copy, "Invalid terminal chart assignment")
            acquired.append([k, end, int(raw[24])])
        require(len(acquired) <= 1, "A parent supports more than one terminal chart edge")
        chart_edges.extend(acquired)

    return {"material_sha256": {**pins, "ports.u8": PORT_SHA}, "closed_origin_relay_sequences_match": True,
            "bounded_relay_first_receipt_count": len(first), "view_receipts": records,
            "terminal_chart_parent_counts": {"parents": len(parents), "rows": 4 * len(parents),
                                              "granted_edges": len(chart_edges)},
            "incident_parent_terminal_chart_edges_source_receiver_chart": chart_edges,
            "structural_terminal_chart_max_connected_component": 2,
            "independent_physical_baseline": None, "native_range": None}


def align(coords, views):
    """Define the control's pose using the observer triangle without a target."""
    local = np.asarray(coords) - np.asarray(coords[views[0]])
    e1, e2 = local[views[1]], local[views[2]]
    x = e1 / np.linalg.norm(e1)
    y = e2 - (e2 @ x)*x
    y /= np.linalg.norm(y)
    return local @ np.stack((x, y, np.cross(x, y))).T


def triangulate(origins, fits):
    directions = [np.asarray(f["bearing"]) for f in fits]
    projectors = [np.eye(3) - np.outer(u, u) for u in directions]
    matrix = np.vstack(projectors)
    rhs = np.hstack([p @ o for p, o in zip(projectors, origins, strict=True)])
    point = np.linalg.lstsq(matrix, rhs, rcond=None)[0]
    # Independent reconstruction from the midpoint of the closest pair on the two rays.
    u, v = directions
    c = float(u @ v)
    diff = origins[1] - origins[0]
    a, b = np.linalg.solve(np.array([[1, -c], [c, -1]]), [diff @ u, diff @ v])
    require(min(a, b) > 0, "An oriented ray points away from the triangulated target")
    np.testing.assert_allclose(point, (origins[0]+a*u+origins[1]+b*v)/2, atol=1e-12, rtol=0)
    residuals = [f["range_interval"][1] * sin(radians(f["cone_degrees"])) for f in fits]
    # A true point is at most each residual away from its corresponding line.
    # Applying the left inverse gives a simultaneous position ball.
    bound = np.linalg.norm(residuals) / np.linalg.svd(matrix, compute_uv=False)[-1]
    return point, bound


def local_axes(coords, j):
    """Axes set using the two enrolled seam directions, without the target."""
    first = coords[(j-1) % len(coords)] - coords[j]
    second = coords[(j+1) % len(coords)] - coords[j]
    u = first / np.linalg.norm(first)
    v = second - (second @ u)*u
    v /= np.linalg.norm(v)
    return np.stack((u, v, np.cross(u, v)))


def normal_elevation_interval(record):
    """Decode the held normal head relative to the first radial mode."""
    b1 = 2 * record["radial_brights"][0] / SHOTS - 1
    normal = 2 * record["angular_brights"][2] / SHOTS - 1
    require(b1 > EPS, "Unknown position tag at the third view")
    extremes = [(normal+a*EPS)/(b1+b*EPS) for a in (-1, 1) for b in (-1, 1)]
    low, high = min(extremes), max(extremes)
    absolute = sorted((abs(low), abs(high)))
    if low <= 0 <= high:
        absolute[0] = 0
    return [degrees(asin(min(x, 1))) for x in absolute]


def supplied_control(survey, views, target):
    angles = {}
    line_lengths = {}
    placed = {}
    for arm in ("chair", "boat"):
        coords = align(survey[arm]["station_coordinates"], views)
        # The two anonymous triangle baselines and handed axes are supplied.
        placed[arm] = coords
        d = coords[target] - coords[views]
        line_lengths[arm] = np.linalg.norm(d, axis=1)
        angles[arm] = d / line_lengths[arm][:, None]
    origins = placed["chair"][views]
    np.testing.assert_allclose(origins, placed["boat"][views], atol=2e-12, rtol=0)
    np.testing.assert_allclose(line_lengths["chair"][1:], line_lengths["boat"][1:], atol=2e-12, rtol=0)
    mirror = np.array([1, 1, -1])
    delta = [[angle(u, v) for u, v in zip(angles["chair"], angles["boat"] * sign, strict=True)]
             for sign in (np.ones(3), mirror)]
    c_elevations = {k: degrees(asin(abs(local_axes(placed[k], views[2])[2] @ angles[k][2])))
                    for k in ("chair", "boat")}
    np.testing.assert_allclose([c_elevations["chair"], c_elevations["boat"]], [18, 0], atol=1e-9, rtol=0)
    rng = np.random.default_rng(SEED)
    cases = {}
    for arm in ("chair", "boat"):
        other = "chair" if arm == "boat" else "boat"
        for flipped in (False, True):
            configuration = placed[arm] * (mirror if flipped else np.ones(3))
            goal = configuration[target]
            fake = [goal - origin for origin in origins]

            def read(number):
                r = np.linalg.norm(fake[number])
                frame = local_axes(configuration, views[2]) if number == 2 else np.eye(3)
                return acquire(r, fake[number] / r, (.68, .58, .62)[number], frame, rng)

            training = [read(j) for j in (0, 1)]
            fits = [fit(r, EPS) for r in training]
            point, bound = triangulate(origins[:2], fits)
            v3 = point - origins[2]
            n3 = v3 / np.linalg.norm(v3)
            theta = degrees(asin(bound / np.linalg.norm(v3)))
            # Open the third raw record only after computing its prediction.
            held_record = read(2)
            held = fit(held_record, EPS)
            gamma = angle(n3, np.asarray(held["bearing"]))
            gap = min(angle(np.asarray(held["bearing"]), angles[other][2] * sign)
                      for sign in (np.ones(3), mirror))
            require(gamma <= theta + held["cone_degrees"] and gap > held["cone_degrees"],
                    "The held bearing fails its prediction or does not distinguish the two placements")
            r_C = held["range_interval"]
            r_pred = [np.linalg.norm(v3)-bound, np.linalg.norm(v3)+bound]
            require(r_C[0] <= r_pred[1] and r_pred[0] <= r_C[1], "Held range conflicts with blind fit")
            elevation = normal_elevation_interval(held_record)
            require(elevation[0]-1e-9 <= c_elevations[arm] <= elevation[1]+1e-9
                    and not elevation[0] <= c_elevations[other] <= elevation[1],
                    "The local unsigned elevation does not distinguish the two placements")
            np.testing.assert_allclose(
                [line_lengths[x][2] for x in ("boat", "chair")], sqrt(2+2/sqrt(5)), atol=2e-12, rtol=0)
            cases[f"{arm}{'_mirror' if flipped else ''}"] = {
                "raw_training_A_B": training, "raw_held_C": held_record,
                "prediction_bearing_gap_deg": gamma, "prediction_plus_held_cone_deg": theta+held["cone_degrees"],
                "alternative_nearest_mirror_gap_deg": gap, "held_bearing_cone_deg": held["cone_degrees"],
                "predicted_C_range_interval": r_pred, "held_C_range_interval": r_C,
                "held_C_elevation_above_its_local_seam_plane_interval_deg": elevation,
                "two_view_fit_point": point.tolist(), "two_view_fit_position_error_radius": float(bound),
            }
    return {"scope": "Simulated supplied stationary-tag instrument. Physical baselines, orientation and targets "
                    "are stipulated controls, not acquired from native states or a graph distance.",
            "control_triangle_positions_A_B_C": origins.tolist(), "center_ranges_by_hypothesis":
                {arm: lengths.tolist() for arm, lengths in line_lengths.items()},
            "separation_between_predicted_bearings_deg_A_B_C": delta[0],
            "separation_from_reflected_alternative_deg_A_B_C": delta[1],
            "minimum_bearing_separation_including_mirrors_deg_A_B_C": list(map(min, zip(*delta, strict=True))),
            "held_C_absolute_bearing_elevation_above_local_seam_plane_deg": c_elevations,
            "conditional_99_percent_joint_binary_mean_error_radius": EPS, "draw_seed": SEED,
            "counts_per_channel": SHOTS, "cases": cases}


def measure(material, ports):
    previous = json.loads(RING_RECEIPT.read_text())
    ring = previous["ring_stations"]
    require(previous["footprint"] == FOOTPRINT and ring[:2] == [SOURCE, PARTNER], "Wrong Level 202 reference")
    views = [3, 2, 4]
    target, viewers = ring[0], [ring[v] for v in views]
    return {"schema": "reciprocal-seam-v3.three-view-range.v1", "footprint": FOOTPRINT,
            "ring_receipt_sha256": file_hash(RING_RECEIPT), "viewers_A_B_holdout_C": viewers,
            "formed_tag_source_offset": target,
            "native": native(material, ports, previous["ring_gateway_pairs_in_order"], target, viewers),
            "supplied_control": supplied_control(previous["survey"], views, 0)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("ports", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(measure(args.material, args.ports), indent=2) + "\n"
    if args.verify:
        require(result == RECEIPT.read_text(), "Changed three-view comparison")
    else:
        print(result, end="")
