"""Compare finite central relay observations in two explicit static de Sitter geometries."""
import argparse
from collections import Counter, defaultdict, deque
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from math import acosh, asinh, atanh, cos, isclose, pi, sin, sinh, sqrt, tanh
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_28.read_beacon_evidence import require

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
STOP = 16
DURATIONS = (2, 4, 8)
SHELL_FRACTION = 1 / 32


def inventory(home, neighbors, *, stop=STOP):
    """Only an enrolled distance ball is needed for the bounded relay replay."""
    depth = {home: 0}
    queue = deque([home])
    while queue:
        source = queue.popleft()
        if depth[source] == stop:
            continue
        for peer in neighbors(source).values():
            if peer not in depth:
                depth[peer] = depth[source] + 1
                queue.append(peer)
    return depth


def assigned_flight_times(home, owners, horizon):
    """Countermodel placements only. The archive supplies no measured angular separations."""
    others = sorted(set(owners) - {home})
    directions = {}
    for i, key in enumerate(others):
        z = 1 - 2 * (i + 0.5) / len(others)
        transverse = sqrt(1 - z*z)
        angle = i * pi * (3 - sqrt(5))
        directions[key] = (transverse * cos(angle), transverse * sin(angle), z)
    radial = atanh(SHELL_FRACTION)

    @cache
    def flight(source, target):
        if source == target:
            return 0.0
        if home in (source, target):
            return horizon * radial
        # H^3 optical distance between equal-radius directions. Half the
        # Euclidean unit-vector chord is sin(theta/2).
        chord = sqrt(sum((a-b)**2 for a, b in zip(directions[source], directions[target])))
        return 2 * horizon * asinh(sinh(radial) * chord/2)
    return flight


def relay(home, depths, row, neighbors, flight, *, stop=STOP):
    acquired = {owner: {owner: (0, 3, int(row(owner)[1][0]))} for owner in depths}
    fresh = {owner: [owner] for owner in depths}
    parents = {}
    longest = 0.0
    for version in range(1, stop+1):
        updated = {}
        for target, depth in depths.items():
            if depth + version > stop:
                continue
            newly_read = []
            suppliers = []
            readings = acquired[target]
            for slot, source in sorted(neighbors(target).items()):
                travel = flight(source, target)
                longest = max(travel, longest)
                # A comparison made at the next local appointment can consume
                # a prior snapshot only if its transmission is already there.
                require(travel <= 1, "A transmission misses its recorded comparison")
                adds = [tag for tag in fresh[source] if tag not in readings]
                if adds:
                    suppliers.append((source, version-1))
                for tag in adds:
                    readings[tag] = (version, slot, acquired[source][tag][2])
                newly_read.extend(adds)
            updated[target] = newly_read
            if newly_read:
                parents[(target, version)] = [(target, version-1), *suppliers]
        fresh = updated

    # Only recorded productive comparisons in the central tip's past
    # may forward a conditional challenge or acknowledgment.
    tip = (home, stop)
    past = {tip}
    pending = [tip]
    successors = defaultdict(list)
    while pending:
        event = pending.pop()
        if event[1] == 0:
            continue
        for parent in parents[event]:
            successors[parent].append(event)
            if parent not in past:
                past.add(parent)
                pending.append(parent)
    return acquired[home], successors, len(past), longest


def closed_paths(home, successors):
    @cache
    def first_receivers(start):
        seen = {start}
        queue = deque([start])
        first = {}
        while queue:
            event = queue.popleft()
            first.setdefault(event[0], event[1])
            for nxt in successors[event]:
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append(nxt)
        return first

    outward = first_receivers((home, 0))
    direct = {}
    for owner, stage in outward.items():
        if owner != home:
            direct[owner] = first_receivers((owner, stage)).get(home)

    def via(first, second):
        read = first_receivers((first, outward[first])).get(second)
        if read is not None:
            return first_receivers((second, read)).get(home)
        return None

    pairs = []
    for duration in DURATIONS:
        reflectors = sorted(x for x, d in direct.items() if d == duration)
        for i, j in combinations(reflectors, 2):
            pairs.append([duration, i, j, via(i, j), via(j, i)])
    return sorted(direct.items()), pairs


def transcript_digest(readings, direct, pairs):
    value = [sorted(readings.items()), direct, pairs]
    return sha256(json.dumps(value, separators=(",", ":")).encode()).hexdigest()


def waist_predictions(radius):
    horizon = 4*pi*radius**2
    a, b, c = [horizon*tanh(duration/(2*radius))**2 for duration in DURATIONS]
    inferred = a/(2*sqrt(a/b)-1)
    predicted = 4*b/(1+b/inferred)**2
    require(isclose(inferred, horizon) and isclose(predicted, c), "Waist inversion failed")
    # A different instrument could use a freely propagating radar pulse and
    # two stationary proper clocks observing crests from the same emitter.
    free_return = 2*radius*atanh(SHELL_FRACTION)
    lapse = sqrt(1-SHELL_FRACTION**2)
    from_free_signal = free_return / (2*acosh(1/lapse))
    require(isclose(from_free_signal, radius), "Free-signal and lapse control failed")
    return {"assigned_horizon_radius": radius, "horizon_area_over_pi": 4*radius**2,
            "waist_areas_over_pi_at_2_4_8": [round(x/pi, 9) for x in (a, b, c)],
            "second_to_first_waist_ratio": round(b/a, 9),
            "horizon_area_over_pi_if_proper_waists_measured": round(inferred/pi, 9),
            "held_8_pulse_area_over_pi_from_first_two": round(predicted/pi, 9),
            "hypothetical_prompt_radar_duration_to_shell": round(free_return, 9),
            "horizon_radius_from_prompt_radar_and_lapse_control": round(from_free_signal, 9)}


def audit(material):
    import numpy as np
    from model.candidate_laws.reciprocal_seam.openwave.row_30.cross_level import central_reads, enrolled_graph, level202_rows

    folder = RUNS / "level202-r3000"
    receipt = json.loads((folder / "level202-central.json").read_text())
    home = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
    archived = central_reads(folder / receipt["journal"], receipt, max_version=STOP)
    material_row = level202_rows(material, receipt)

    def row(key):
        return material_row(np.uint64(key))

    neighbors = enrolled_graph(row)
    depths = inventory(home, neighbors)
    previous = json.loads((HERE / "waist_test/results.json").read_text())["level202_certified_window"]
    models = []
    for radius in (2, 4):
        flight = assigned_flight_times(home, depths, radius)
        reads, successors, events, longest = relay(home, depths, row, neighbors, flight)
        require(reads == archived, "Central sharp reading, first version or ingress changed")
        direct, pairs = closed_paths(home, successors)
        counts = Counter(str(v) for _, v in direct if v is not None)
        require(counts == previous["reply_duration_histogram"], "Central return histogram changed")
        require(events == previous["original_events_in_final_tip_past"], "Causal past changed")
        for duration in DURATIONS:
            valid = [p for p in pairs if p[0] == duration and None not in p[3:]]
            old = previous["same_duration_challenges"][str(duration)]
            require(len(valid) == old["counts"]["two_orders_observed"], "Reflector pairs changed")
            require(sum(p[3] != p[4] for p in valid) == old["counts"].get("order_asymmetry", 0),
                    "Order asymmetries changed")
        universal_bound = 2*radius*SHELL_FRACTION/(1-SHELL_FRACTION**2)
        require(longest <= universal_bound < 1, "Link deadline proof failed")
        models.append({**waist_predictions(radius),
                       "maximum_link_flight_in_replay": round(longest, 9),
                       "all_station_distances_bounded_by": round(universal_bound, 9),
                       "joint_observation_sha256": transcript_digest(reads, direct, pairs)})
    require(models[0]["joint_observation_sha256"] == models[1]["joint_observation_sha256"],
            "Joint recorded transcript distinguishes the models")
    require(models[0]["second_to_first_waist_ratio"] != models[1]["second_to_first_waist_ratio"],
            "Independent area-ratio control lacks sensitivity")
    return {"scope": "Central sharp journal through version 16 and conditional tagged return instrument on its actual dependencies. Proper-time normalization and placements are countermodel assumptions.",
            "receiver_native_address": receipt["observer_native_address"],
            "input_journal_sha256": receipt["journal_file_sha256"],
            "input_material_sha256": {k: receipt["inputs_sha256"][k] for k in ("keys.u64", "rows.u8", "neighbors.u32", "core-mask.u8")},
            "last_version_tested": STOP, "central_archived_first_receipts_compared": len(archived),
            "original_events_in_tip_past": events, "direct_returns": dict(sorted(counts.items(), key=lambda p: int(p[0]))),
            "ordered_transverse_readings_compared": 2*len(pairs),
            "reverse_order_disagreements": [[d, i, j, ij, ji] for d, i, j, ij, ji in pairs if ij != ji],
            "common_local_rule": "Transmit the recorded snapshot at the supplying appointment. Admit it at the recipient's next appointment.",
            "common_off_center_static_lapse": round(sqrt(1 - SHELL_FRACTION**2), 9),
            "curvature_models": models}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = audit(args.material)
    if args.verify:
        require(result == json.loads((HERE / "clocked-waist-ambiguity.json").read_text()), "Replay differs")
    else:
        print(json.dumps(result, indent=2))
