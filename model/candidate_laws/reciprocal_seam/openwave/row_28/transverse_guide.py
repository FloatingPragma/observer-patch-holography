"""Range two Level 202 echo-shell stations along different enrolled routes with one added wave meter."""

import argparse
from collections import deque
from hashlib import sha256
from itertools import product
import json
from math import acos, log, pi, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
BALL = HERE / "level202-v16-enrolled-ball.json"
SHELLS = HERE / "beacon_area/results.json"
RESULT = HERE / "transverse-guide.json"
COUNTS = HERE / "transverse-guide-counts.npz"
SITES, TAPS, SHOTS = 21, 512, 2**25
SEED = 2026120228


def shortest(edges, start, stop, excluded):
    previous = {start: None}
    queue = deque([start])
    while queue:
        owner = queue.popleft()
        if owner == stop:
            route = []
            while owner is not None:
                route.append(owner)
                owner = previous[owner]
            return route[::-1]
        for peer in edges[owner]:
            if peer not in previous and peer not in excluded:
                previous[peer] = owner
                queue.append(peer)
    raise ValueError("The selected enrolled path is absent")


def extend(edges, route, excluded):
    """Fix all four wall separations before looking at any detector counts."""
    if len(route) == SITES:
        return route
    for peer in edges[route[-1]]:
        if peer not in route and peer not in excluded:
            found = extend(edges, route + [peer], excluded)
            if found is not None:
                return found


def select():
    ball = json.loads(BALL.read_text())
    area = json.loads(SHELLS.read_text())
    center = ball["central_key_offset"]
    if center != area["receiver_offset"] or ball["inputs_sha256"] != area["material_sha256"]:
        raise ValueError("Shell survey and enrolled ball have different source records")
    edges = {i: sorted(j for _, j in peers) for i, _, peers in ball["enrolled_owners"]}
    depth = {i: k for i, k, _, _ in ball["central_first_receipts"]}
    links = [(i, j) for i, peers in edges.items() for j in peers if i < j]
    if any(abs(depth[i] - depth[j]) != 1 for i, j in links):
        raise ValueError("The recorded ball contains an edge within a receipt shell")
    survey = []
    for shell in area["all_echo_shells"]:
        owners = set(shell["responder_offsets"])
        duration = shell["return_version"]
        if any(2 * depth[i] != duration for i in owners):
            raise ValueError("A selected echo shell mixes native first-receipt depths")
        survey.append(
            {
                "return_version": duration,
                "responders": len(owners),
                "within_shell_mutually_enrolled_edges": sum(i in owners and j in owners for i, j in links),
            }
        )
    first = area["preselected_beacon"]["source_offset"]
    second = min(set(area["all_echo_shells"][0]["responder_offsets"]) - {first})
    short = shortest(edges, second, first, {center})
    long = shortest(edges, second, first, {center, *short[1:-1]})
    routes = {}
    for name, path, exclude in [
        ("center_to_beacon", shortest(edges, center, first, set()), set()),
        ("center_to_second", shortest(edges, center, second, set()), set()),
        ("short_detour", short, {center}),
        ("disjoint_detour", long, {center}),
    ]:
        chain = extend(edges, path, exclude)
        if chain is None or any(b not in edges[a] for a, b in zip(chain, chain[1:])):
            raise ValueError("Unable to construct an equal-length enrolled guide")
        routes[name] = (chain, path[-1])
    return ball, area, survey, len(links), routes


def acquire(routes):
    rng = np.random.default_rng(SEED)
    time = np.arange(TAPS) * pi / 6
    # Compute the signed endpoint trace directly from a tridiagonal seam-exchange generator.
    h = 3 * np.eye(SITES) - np.eye(SITES, k=1) - np.eye(SITES, k=-1)
    energies, states = np.linalg.eigh(h)

    def clicks(contrast):
        probabilities = np.column_stack(((1 + contrast) / 2, (1 - contrast) / 2))
        return rng.binomial(SHOTS, probabilities).astype("<u4")

    counts = {}
    time_modes = np.cos(time[:, None] * energies)
    for name, (chain, source) in routes.items():
        for label, stock, brightness in [("reference", 0, 0.82), ("source", chain.index(source), 0.65)]:
            trace = time_modes @ (states[0] * states[stock])
            counts[name + "_" + label] = clicks(brightness * trace)
    cut_h = h.copy()
    cut_h[0, 1] = cut_h[1, 0] = 0
    cut_energies, cut_states = np.linalg.eigh(cut_h)
    chain, source = routes["short_detour"]
    cut_trace = np.cos(time[:, None] * cut_energies) @ (cut_states[0] * cut_states[chain.index(source)])
    counts["short_detour_cut"] = clicks(0.65 * cut_trace)
    return counts


def measured_trace(words):
    if words.shape != (TAPS, 2) or words.dtype != np.dtype("<u4") or np.any(words > SHOTS):
        raise ValueError("Invalid endpoint click record")
    return (words[:, 0].astype(float) - words[:, 1]) / SHOTS


def distance_and_prediction(cal, target):
    # Modal gains are obtained only from the receiver's local reference clicks.
    c1, c2, c3 = cal
    t1, t2 = target
    if min(c1, c2, c3, t1) <= 0:
        raise ValueError("Signed reference or target fundamental unresolved")
    ratio = (t2 / t1) * sqrt(c1 / c2)
    distance = (SITES + 1) * acos(np.clip(ratio / 2, -1.0, 1.0)) / pi - 1
    third = sqrt(c3 / c1) * t1 * (ratio**2 - 1)
    return distance, third


def analyze(counts, selected, interleaved=False):
    ball, area, shells, links, routes = selected
    time = np.arange(TAPS) * pi / 6
    frequencies = 3 - 2 * np.cos(pi * np.arange(1, SITES + 1) / (SITES + 1))
    design = np.cos(time[:, None] * frequencies)
    train = (np.arange(TAPS) % 4 < 2) if interleaved else np.arange(TAPS) < TAPS // 2
    if any(np.linalg.matrix_rank(design[g]) != SITES for g in (train, ~train)):
        raise ValueError("Held or training exposures cannot separate every mode")
    fit, held = (np.linalg.pinv(design[g])[:3] for g in (train, ~train))
    # Report both splits on identical clicks and cover their combined family.
    # The contiguous half-windows resolve mode two much better on the 21-site guide.
    scale = sqrt(log(2 * (2 * 6 * len(routes) + TAPS) / 0.01) / SHOTS)
    amplitude_error = max(np.linalg.norm(fit, axis=1).max(), np.linalg.norm(held[2])) * scale
    measured = {}
    for name, (chain, source) in routes.items():
        reference = measured_trace(counts[name + "_reference"])
        target = measured_trace(counts[name + "_source"])
        cal, two = fit @ reference[train], fit[:2] @ target[train]
        if abs(two[1]) <= amplitude_error:
            raise ValueError("Target second harmonic is unresolved")
        distance, prediction = distance_and_prediction(cal, two)
        corners = []
        for signs in product((-1, 1), repeat=5):
            point = np.r_[cal, two] + np.asarray(signs) * amplitude_error
            corners.append(distance_and_prediction(point[:3], point[3:]))
        ranges, thirds = np.asarray(corners).T
        held_read = float(held[2] @ target[~train])
        if not thirds.min() - amplitude_error <= held_read <= thirds.max() + amplitude_error:
            raise ValueError("The independently read third mode disagrees with the first two")
        if not ranges.min() <= chain.index(source) <= ranges.max():
            raise ValueError("The recorded position fails the range prediction")
        measured[name] = {
            "receiver": chain[0],
            "source": source,
            "guide_owners_in_order": chain,
            "enrolled_route_edges_to_source": chain.index(source),
            "measured_reference_first_three": cal.tolist(),
            "measured_source_first_two": two.tolist(),
            "inferred_guide_range": distance,
            "range_joint_99": [max(0.0, ranges.min()), ranges.max()],
            "predicted_third": prediction,
            "predicted_third_joint_99": [thirds.min(), thirds.max()],
            "held_third_reading": held_read,
        }
    cut_max = np.max(np.abs(measured_trace(counts["short_detour_cut"])))
    if cut_max > scale:
        raise ValueError("The disconnected guide gives a resolved click contrast")
    sum_upper = sum(
        measured[name]["range_joint_99"][1] for name in ("center_to_beacon", "center_to_second")
    )
    lower = measured["short_detour"]["range_joint_99"][0]
    longer_lower = measured["disjoint_detour"]["range_joint_99"][0]
    counts_hash = sha256()
    for name in sorted(counts):
        counts_hash.update(name.encode("ascii"))
        counts_hash.update(counts[name].tobytes())
    return {
        "central_observer": ball["central_key_offset"],
        "level202_material_sha256": ball["inputs_sha256"]["rows.u8"],
        "level202_journal_sha256": ball["journal_file_sha256"],
        "compact_ball_sha256": sha256(BALL.read_bytes()).hexdigest(),
        "echo_survey_sha256": sha256(SHELLS.read_bytes()).hexdigest(),
        "enrolled_ball_owners": len(ball["enrolled_owners"]),
        "mutually_enrolled_links": links,
        "links_joining_equal_native_depth_parity": 0,
        "echo_shells": shells,
        "selected_beacon_offset": area["preselected_beacon"]["source_offset"],
        "named_beacon_native_clock_booking_receiver": area["preselected_beacon"][
            "terminal_booking_by_source"
        ]["receiver"],
        "instrument": "Added isolated coherent seam guide on native enrolled links, H=3I-A, signed phase comparator and common pi/6 dwell. The active route, local gains and guide length are part of the measurement apparatus.",
        "guide_sites_in_every_arm": SITES,
        "sampling_taps": TAPS,
        "binomial_copies_per_tap_per_phase_arm": SHOTS,
        "sampling_seed": SEED,
        "click_arrays_sha256": counts_hash.hexdigest(),
        "train_design_condition_number": np.linalg.cond(design[train]),
        "held_design_condition_number": np.linalg.cond(design[~train]),
        "conditional_simultaneous_confidence": 0.99,
        "modal_estimate_absolute_error_bound": amplitude_error,
        "guide_measurements": measured,
        "severed_first_link_max_observed_contrast": cut_max,
        "simultaneous_cut_contrast_allowance": scale,
        "sum_of_central_radial_ranges_upper_bound": sum_upper,
        "shorter_transverse_detour_lower_bound": lower,
        "shorter_detour_exceeds_radial_triangle_bound": bool(lower > sum_upper),
        "longer_transverse_detour_lower_bound": longer_lower,
        "longer_detour_exceeds_radial_triangle_bound": bool(longer_lower > sum_upper),
        "two_detour_range_intervals_disjoint": bool(
            longer_lower > measured["short_detour"]["range_joint_99"][1]
        ),
        "proper_shell_area_from_these_records": None,
        "inference": "Both reflectors are identified on the same central echo shell. Traversing different enrolled paths between them changes the measured guide range. The longer detour exceeds the sum of the radial ranges, so those three readings cannot all be shortest distances in one bulk metric. The shorter comparison remains unresolved at this precision. No enrolled path stays on the observed shell between distinct reflectors, so the guide has not surveyed an arc confined to that shell. These results constrain this instrument and the eight tested echo shells.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--read-counts", type=Path, help="Analyze the saved endpoint clicks without resampling"
    )
    parser.add_argument(
        "--save-counts", type=Path, help="Save this acquisition's complete integer click arrays"
    )
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    selected = select()
    if args.read_counts:
        with np.load(args.read_counts, allow_pickle=False) as raw:
            counts = {name: raw[name] for name in raw.files}
    else:
        counts = acquire(selected[-1])
    result = analyze(counts, selected)
    pilot = analyze(counts, selected, interleaved=True)
    result["original_interleaved_analysis_on_same_clicks"] = {
        k: pilot[k]
        for k in (
            "train_design_condition_number",
            "held_design_condition_number",
            "sum_of_central_radial_ranges_upper_bound",
            "shorter_transverse_detour_lower_bound",
            "shorter_detour_exceeds_radial_triangle_bound",
        )
    }
    result["training_split"] = (
        "The original two-on/two-off time split poorly separates mode two on this longer path. The first 256 taps fit and the last 256 test the modes on the same counts. The union bound covers both splits."
    )
    if args.save_counts:
        np.savez_compressed(args.save_counts, **counts)
    if args.verify:
        previous = json.loads(RESULT.read_text())
        if counts and previous["click_arrays_sha256"] != result["click_arrays_sha256"]:
            raise ValueError("Integer endpoint clicks differ from the deposited acquisition")

        def close(x, y):
            if isinstance(x, dict):
                return x.keys() == y.keys() and all(close(v, y[k]) for k, v in x.items())
            if isinstance(x, list):
                return len(x) == len(y) and all(close(i, j) for i, j in zip(x, y))
            if isinstance(x, float):
                return abs(x - y) < 1e-9
            return x == y

        if not close(result, previous):
            raise ValueError("Transverse guide replay differs")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
