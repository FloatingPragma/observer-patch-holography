"""Test the same-source return ruler on every archived LSS202 center cut."""

import argparse
from collections import deque
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import carrier
from model.experiments.mamenas_visser_formation.center_visibility import negative_mask
from model.experiments.mamenas_visser_formation.dynamic_slice import (
    EXTERNAL, INTERNAL, READER, SHOTS, X, Y, read_protocol, rotation, source_words, wide_draws,
)
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.sphere_slice import certified_gateways


HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parents[2]
VISIBILITY = OPENWAVE / "submission_readiness/rows_04_28_30/CENTER_VISIBILITY.json"
TRANSPORT = HERE.parent / "horizon_diamond_transport/result.json"
EDGES = tuple(sorted(mv.LABELLING))
FACES = tuple(sorted(tuple(sorted(face)) for face in carrier.cell().faces()))
FACE_EDGES = np.array([
    [EDGES.index((a, b)), EDGES.index((a, c)), EDGES.index((b, c))]
    for a, b, c in FACES
])
SEEDS = (202611302801, 202611302802)
TRIALS = 2**20
CLOCK_RATE = 0.5
CONFIDENCE = 0.99
CHECKPOINTS = (1, 100, 130, 132, 133, 135, 140, 500, 1000)


def read_inputs(archive_directory, protocol_file):
    visibility = json.loads(VISIBILITY.read_bytes())
    record_path = archive_directory / "center.records.json"
    clock_path = archive_directory / "center.clock.json"
    record_bytes, clock_bytes = record_path.read_bytes(), clock_path.read_bytes()
    assert sha256(record_bytes).hexdigest() == visibility["center_records_sha256"]
    assert sha256(clock_bytes).hexdigest() == visibility["center_clock_sha256"]
    assert sha256(protocol_file.read_bytes()).hexdigest() == visibility["registered_protocol_sha256"]
    record = json.loads(record_bytes)
    clock = json.loads(clock_bytes)
    assert record["run"] == visibility["run"]
    center, = record["owners"]
    assert str(clock["owner"]) == center["owner"] == record["run"]["center"]
    assert center["sector_word"] == clock["sector_word"]
    assert clock["source_array_hashes"] == record["run"]["records_sha256"]
    assert clock["topology_digest"] == record["run"]["topology_digest"]
    return center, clock, visibility


def transverse_route(protocol, level, owner, gateway_ports, start, end):
    """Find the shortest registered relay path between the tagged neighbors via other owners."""
    pending = deque([start])
    parents = {start: None}
    while pending:
        here = pending.popleft()
        if here == end:
            vertices = [here]
            while parents[vertices[-1]] is not None:
                vertices.append(parents[vertices[-1]])
            vertices.reverse()
            contacts = []
            for left, right in zip(vertices[:-1], vertices[1:], strict=True):
                slot, reverse = next(
                    (slot, back) for slot in range(3)
                    for other, back in (peer(protocol, level, left, slot),)
                    if other == right
                )
                assert peer(protocol, level, right, reverse) == (left, slot)
                contacts.append([gateway_ports(left)[slot], gateway_ports(right)[reverse]])
            return {
                "owner_address_offsets_from_center": [site - owner for site in vertices],
                "booked_gateway_endpoint_ports": contacts,
                "one_way_gateway_hops": len(contacts),
                "round_trip_dependency_lower_bound_in_sweeps": 2 * len(contacts),
            }
        for slot in range(3):
            neighbor, _ = peer(protocol, level, here, slot)
            if neighbor != owner and neighbor not in parents:
                parents[neighbor] = here
                pending.append(neighbor)
    raise ValueError("No transverse route between the enrolled gateway neighbors")


def replay(center, clock, protocol_file):
    protocol = read_protocol(protocol_file)
    level = 202
    owner = int(center["owner"])
    assert int(source_words(level, (owner,), "native")[0]) == center["sector_word"]
    sectors = (center["sector_word"] >> np.arange(12)) & 1
    gateway_ports = certified_gateways(protocol, level)
    frames = mv.port_vectors()
    gateways = []
    echo_neighbors = []
    for slot, center_port in enumerate(gateway_ports(owner)):
        neighbor, reverse = peer(protocol, level, owner, slot)
        peer_port = gateway_ports(neighbor)[reverse]
        assert peer(protocol, level, neighbor, reverse) == (owner, slot)
        assert clock["gateways"][slot]["center_port"] == center_port
        assert clock["gateways"][slot]["peer_port"] == peer_port
        labels = int(source_words(level, (neighbor,), "native")[0])
        same_sector = ((labels >> peer_port) & 1) == sectors[center_port]
        antipodal = all(np.array_equal(frame[center_port], -frame[peer_port]) for frame in frames)
        assert antipodal or not same_sector
        if antipodal:
            echo_neighbors.append(neighbor)
        if owner < neighbor:
            pair, draw_owner, draw_slot = (center_port, peer_port), owner, slot
        else:
            pair, draw_owner, draw_slot = (peer_port, center_port), neighbor, reverse
        gateways.append((center_port, pair, draw_owner, draw_slot, same_sector, antipodal))

    draw = wide_draws(level)
    stocks = np.where(sectors[:, None], Y, X).astype(complex)
    before_gateway, after_gateway = [], []
    visit_counts = np.zeros(5, dtype=int)
    contrast_sq = np.arange(5) / 2
    visit_weights = np.sqrt(contrast_sq * (4 + contrast_sq) / 12)
    for sweep, record in enumerate(center["history"]):
        assert sweep + 1 == record["sweep"]
        banks = record["sign_banks"]
        assert len(banks) == 33
        order = range(30) if sweep % 2 == 0 else range(29, -1, -1)
        for index in order:
            p, q = mv.LABELLING[index]
            probability = (1 - abs(np.vdot(stocks[p], stocks[q])) ** 2) / 2
            bank = negative_mask(draw(sweep, INTERNAL, index, (owner,), SHOTS), probability)
            assert bank == banks[index], (sweep + 1, index)
            marks = bank.bit_count()
            turn = rotation(p, q, marks)
            stocks[p], stocks[q] = turn @ stocks[p], turn @ stocks[q]
            if clock["clock_port"] in (p, q):
                visit_counts[min(marks, 4)] += 1
        assert not np.any(stocks.imag)
        before_gateway.append(stocks.real.copy())
        for slot, (p, pair, draw_owner, draw_slot, same_sector, antipodal) in enumerate(gateways):
            bank = banks[30 + slot]
            if not same_sector:
                expected = negative_mask(draw(sweep, EXTERNAL, draw_slot, (draw_owner,), SHOTS), 0.5)
                assert bank == expected, (sweep + 1, slot)
            turn = rotation(*pair, bank.bit_count())
            if antipodal:
                np.testing.assert_array_equal(turn, np.eye(6))
            stocks[p] = turn @ stocks[p]
        probability = np.clip(1 - abs(stocks[np.arange(12), 3 * sectors]) ** 2, 0, 1)
        draws = draw(sweep, READER, 0, (owner,), 24).reshape(2, 12)
        decoded = (draws < probability) @ (1 << np.arange(12))
        np.testing.assert_array_equal(decoded, [record["click_word_A"], record["click_word_B"]])
        np.testing.assert_allclose(
            visit_counts @ visit_weights, clock["clock_port_reference_visits_by_sweep"][sweep],
            rtol=0, atol=1e-9,
        )
        assert not np.any(stocks.imag)
        after_gateway.append(stocks.real.copy())
    assert visit_counts.tolist() == clock["clock_count_distribution"]
    route = transverse_route(protocol, level, owner, gateway_ports, *echo_neighbors)
    return np.array(before_gateway), np.array(after_gateway), sectors, route


def comparison_rates(checkpoints, sectors):
    triplets = np.take_along_axis(
        checkpoints, (3 * sectors[:, None] + np.arange(3))[None, :, :], axis=2
    )
    norms = np.linalg.norm(triplets, axis=-1, keepdims=True)
    np.testing.assert_allclose(norms, 1, rtol=0, atol=2e-12)
    triplets = triplets / norms
    left, right = np.array(EDGES).T
    cross = np.cross(triplets[:, left], triplets[:, right])
    rates = np.clip(np.sum(cross ** 2, axis=-1) / 2, 0.0, 0.5)
    # Orthogonal committed sectors give literal 1/2 independently of orientation.
    mixed = sectors[left] != sectors[right]
    rates[:, mixed] = 0.5
    return rates, mixed


def acquire(rates, seed, tail):
    """Group the failure ticks of independent two-mark return appointments."""
    rng = np.random.default_rng(seed)
    finite = rates > 0
    target = 2 * TRIALS
    probability = rates[finite] / (rates[finite] + CLOCK_RATE)
    ticks = rng.negative_binomial(target, probability)
    lo = beta.ppf(tail, target, ticks + 1)
    hi = beta.ppf(1 - tail, target, ticks)
    lower = np.empty_like(rates)
    upper = np.full_like(rates, np.inf)
    lower[finite] = (1 - hi) / hi
    upper[finite] = (1 - lo) / lo
    # An unresolved return gets a separate finite negative-mark challenge.
    upper_rate = -np.expm1(np.log(tail) / TRIALS)
    np.testing.assert_array_equal(rng.binomial(TRIALS, rates[~finite]), 0)
    lower[~finite] = CLOCK_RATE / upper_rate
    return lower, upper


def distances_by_paths(edge_lengths, excluded=None):
    distances = np.full((len(edge_lengths), 12, 12), np.inf)
    edges = np.array(EDGES)
    distances[:, edges[:, 0], edges[:, 1]] = edge_lengths
    distances[:, edges[:, 1], edges[:, 0]] = edge_lengths
    diagonal = np.arange(12)
    distances[:, diagonal, diagonal] = 0.0
    for via in range(12):
        if via == excluded:
            continue
        distances = np.minimum(distances, distances[:, :, via, None] + distances[:, None, via, :])
    return distances


def collapsed_within_center(lower, upper):
    """Certify that a shortest received path between two vertices must pass through the third."""
    distances_upper = distances_by_paths(upper)
    avoid_lower = [distances_by_paths(lower, excluded=port) for port in range(12)]
    collapsed = np.zeros((len(lower), len(FACES)), dtype=bool)
    for index, (a, b, c) in enumerate(FACES):
        for via, start, end in ((a, b, c), (b, a, c), (c, a, b)):
            route_upper = distances_upper[:, start, via] + distances_upper[:, via, end]
            collapsed[:, index] |= route_upper * (1 + 1e-12) < avoid_lower[via][:, start, end]
    return collapsed


def summarize_faces(rates, mixed, lower, upper, visits):
    lengths = np.divide(CLOCK_RATE, rates, out=np.full_like(rates, np.inf), where=rates > 0)
    face_lengths = lengths[:, FACE_EDGES]
    direct_slot = np.argmax(face_lengths, axis=2)
    selector = np.arange(3) == direct_slot[..., None]
    lower_long = np.max(np.where(selector, lower[:, FACE_EDGES], 0), axis=-1)
    upper_legs = np.sum(np.where(selector, 0, upper[:, FACE_EDGES]), axis=-1)
    excess = lower_long - upper_legs
    certified = excess > 0
    finite = np.all(np.isfinite(face_lengths), axis=2)
    tolerance = np.divide(
        np.where(certified, excess, 0), lower_long + upper_legs,
    )
    # A path of two contacts each of length 1 attains the exact global
    # lower bound for a non-direct path. The direct ranged side exceeds 2.
    collapsed_with_outside_paths = (np.sum(mixed[FACE_EDGES], axis=-1) == 2) & np.any(
        (~mixed[FACE_EDGES]) & (lower[:, FACE_EDGES] > 2), axis=-1,
    )
    collapsed = collapsed_within_center(lower, upper) | collapsed_with_outside_paths
    checkpoints = {}
    for sweep in CHECKPOINTS:
        index = sweep - 1
        face_index = int(np.argmax(excess[index]))
        checkpoints[str(sweep)] = {
            "native_center_clock_reference_visits": visits[index],
            "fully_ranged_faces": int(finite[index].sum()),
            "certified_finite_direct_triangle_violations": int((certified[index] & finite[index]).sum()),
            "certified_collapsed_faces_after_path_replacement": int(collapsed[index].sum()),
            "certified_collapsed_faces_even_with_extra_paths": int(collapsed_with_outside_paths[index].sum()),
            "largest_gap_witness_face": list(FACES[face_index]),
            "long_side_lower": float(lower_long[index, face_index]),
            "other_two_sides_sum_upper": float(upper_legs[index, face_index]),
        }
    finite_tolerance = np.max(np.where(finite, tolerance, 0), axis=-1)
    best_face = np.argmax(tolerance, axis=-1)
    weakest = np.argmin(np.max(tolerance, axis=-1))
    return {
        "sweeps": len(rates),
        "sweeps_with_all_direct_edges_returning": int(np.all(rates > 0, axis=1).sum()),
        "sweeps_with_a_certified_triangle_violation": int(np.any(certified, axis=1).sum()),
        "sweeps_with_a_certified_finite_triangle_violation": int(np.any(certified & finite, axis=1).sum()),
        "minimum_best_finite_violation_relative_tolerance": float(min(finite_tolerance)),
        "minimum_best_violation_relative_tolerance": float(np.max(tolerance[weakest])),
        "smallest_relative_violation_witness": {
            "sweep": int(weakest + 1),
            "face": list(FACES[best_face[weakest]]),
            "long_side_lower": float(lower_long[weakest, best_face[weakest]]),
            "other_two_sides_sum_upper": float(upper_legs[weakest, best_face[weakest]]),
        },
        "sweeps_with_a_provably_collapsed_face_after_local_path_replacement": int(np.any(collapsed, axis=1).sum()),
        "minimum_provably_collapsed_faces_with_local_paths": int(min(collapsed.sum(axis=1))),
        "sweeps_with_a_provably_collapsed_face_even_with_extra_paths": int(
            np.any(collapsed_with_outside_paths, axis=1).sum()
        ),
        "fixed_collapsed_faces_on_every_sweep": [
            list(face) for face, always in zip(FACES, np.all(collapsed, axis=0), strict=True) if always
        ],
        "checkpoints": checkpoints,
    }


def match_transport(center, clock, visibility, route):
    payload = TRANSPORT.read_bytes()
    reference = json.loads(payload)
    assert reference["center"] == center["owner"]
    assert reference["archive_topology_digest"] == visibility["run"]["topology_digest"]
    assert reference["protocol_sha256"] == visibility["registered_protocol_sha256"]
    for name in ("center_records_sha256", "center_clock_sha256"):
        assert reference[name] == visibility[name]

    visits = clock["clock_port_reference_visits_by_sweep"]
    start = reference["launch_sweep"]
    arms = [arm for arm in reference["gateway_arms"] if arm["antipodal"]]
    route_owners = route["owner_address_offsets_from_center"]
    assert {arm["owner_delta"] for arm in arms} == {route_owners[0], route_owners[-1]}
    assert {arm["origin_port"] for arm in arms} == {1, 3}
    absolute = reference["center_clock_absolute_reference_visits_by_enrolled_sweep"]
    matched_cuts = {}
    for name, stop in reference["return_sweeps"].items():
        midpoints = set()
        row = center["history"][stop - 1]
        for arm in arms:
            echo, withheld = (arm["windows"][name][key] for key in ("echo", "withheld_reply"))
            midpoint = echo["peer_commit"]["sweep"]
            midpoints.add(midpoint)
            assert echo["origin_reference_visit_counts"] == withheld["origin_reference_visit_counts"]
            assert echo["origin_terminal_click_words"] == withheld["origin_terminal_click_words"]
            assert echo["origin_terminal_click_words"] == [row["click_word_A"], row["click_word_B"]]
            assert echo["peer_commit"] == withheld["peer_commit"]
            for sweep in (start, midpoint, stop):
                np.testing.assert_allclose(visits[sweep - 1], absolute[str(sweep)], rtol=0, atol=1e-9)
            np.testing.assert_allclose(
                echo["origin_elapsed_reference_visits"], visits[stop - 1] - visits[start - 1],
                rtol=0, atol=2e-9,
            )
        assert len(midpoints) == 1
        assert {start, stop, *midpoints}.issubset(CHECKPOINTS)
        matched_cuts[name] = {
            "launch_sweep": start,
            "peer_commit_sweep": next(iter(midpoints)),
            "return_sweep": stop,
            "matched_echo_and_withheld_arms": len(arms),
        }
    return {
        "receipt_sha256": sha256(payload).hexdigest(),
        "matched_pre_gateway_cuts": matched_cuts,
    }


def calculate(archive_directory, protocol_file):
    center, clock, visibility = read_inputs(archive_directory, protocol_file)
    pre_gateway, post_gateway, sectors, route = replay(center, clock, protocol_file)
    pre_rates, mixed = comparison_rates(pre_gateway, sectors)
    post_rates, _ = comparison_rates(post_gateway, sectors)
    assert pre_rates.shape == post_rates.shape == (1000, 30)
    # An independent ordinary axial reference has overlap 1/5 on every seam.
    dirs, _ = mv.port_vectors()
    axes = dirs / np.linalg.norm(dirs, axis=1, keepdims=True)
    ordinary = np.array([[np.linalg.norm(np.cross(axes[p], axes[q])) ** 2 / 2 for p, q in EDGES]])
    np.testing.assert_allclose(ordinary, 0.4, rtol=0, atol=1e-15)
    panel = np.vstack((pre_rates, post_rates, ordinary))
    tail = (1 - CONFIDENCE) / (2 * panel.size * len(SEEDS))
    low1, high1 = acquire(panel, SEEDS[0], tail)
    low2, high2 = acquire(panel, SEEDS[1], tail)
    # Each rejection must hold in either bank using the wider enclosing interval.
    lower = np.minimum(low1, low2)
    upper = np.maximum(high1, high2)
    assert np.all(lower[-1] <= 1.25) and np.all(1.25 <= upper[-1])
    control_low, control_high = min(lower[-1]), max(upper[-1])
    # On this interval all triangles are acute, so area increases in each side.
    assert control_high**2 < 2 * control_low**2
    equilateral_area = len(FACES) * np.sqrt(3) / 4
    visits = clock["clock_port_reference_visits_by_sweep"]
    sweeps = len(pre_rates)
    return {
        "archive": {
            "owner": center["owner"],
            "sector_word": center["sector_word"],
            "clock_port": clock["clock_port"],
            "topology_digest": visibility["run"]["topology_digest"],
            "records_sha256": visibility["center_records_sha256"],
            "clock_sha256": visibility["center_clock_sha256"],
            "protocol_sha256": visibility["registered_protocol_sha256"],
        },
        "ruler": {
            "clock_unit": "auxiliary half-rate ticks",
            "completions_or_negative_mark_challenges_per_edge": TRIALS,
            "seeds": list(SEEDS),
            "simultaneous_confidence": CONFIDENCE,
            "ordinary_control_expected_half_return": CLOCK_RATE / 0.4,
            "ordinary_control_union_interval": [float(control_low), float(control_high)],
            "ordinary_control_total_face_area_interval": [
                float(equilateral_area * bound**2) for bound in (control_low, control_high)
            ],
        },
        "transport_matching": match_transport(center, clock, visibility, route),
        "calibrated_proper_waist_areas": {"T": None, "2T": None},
        "transverse_topology": route,
        "pre_gateway_center_faces": summarize_faces(
            pre_rates, mixed, lower[:sweeps], upper[:sweeps], visits
        ),
        "post_gateway_center_faces": summarize_faces(
            post_rates, mixed, lower[sweeps:-1], upper[sweeps:-1], visits
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_directory", type=Path)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    answer = calculate(args.archive_directory, args.protocol)
    encoded = json.dumps(answer, indent=2, allow_nan=False) + "\n"
    receipt = HERE / "result.json"
    if args.write:
        receipt.write_text(encoded)
    elif encoded != receipt.read_text():
        raise ValueError("The measured ruler receipt differs from the replay")
    for phase in ("pre_gateway_center_faces", "post_gateway_center_faces"):
        result = answer[phase]
        print(
            f"{phase}: {result['sweeps_with_a_certified_finite_triangle_violation']} cuts with "
            "finite triangle violations, "
            f"{result['sweeps_with_a_provably_collapsed_face_after_local_path_replacement']} "
            "cuts with forced collapsed faces."
        )


if __name__ == "__main__":
    main()
