"""Range and discharge the same transported link on two commissioned paths."""

import argparse
from collections import defaultdict
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_20.independent_rod import measure as radar
from ..interacting_link import measure as link
from ..interacting_link import transported_discharge as transport
from . import held_calorimetry

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
CAP = 3
STARTS = 2**42
SEEDS = (22703, 22709)


def enrolled_graph(source):
    archive = link.route.archive
    raw = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    run = json.loads(archive.RUN.read_bytes())
    archive.verify_excerpt(raw["excerpts"], run["archive"], raw["source"])
    assert raw["source"]["run_sha256"] == digest(archive.RUN)
    owners = {int(row["owner"]): row for row in raw["excerpts"]}
    center, home = int(source["center"]), int(source["owner"])
    topology = json.loads(link.route.INPUTS.read_bytes())
    config = {
        "root_neighbor": topology["root_neighbors"],
        "root_reciprocal_slot": topology["root_reverse_slots"],
    }
    gateways = []
    for owner, row in owners.items():
        for slot, (port, pair) in enumerate(row["gateways"]):
            peer, reverse = link.face.sim.peer(config, 202, owner, slot)
            other = pair[owner < peer]
            if peer in owners:
                assert owners[peer]["gateways"][reverse] == [other, pair]
                assert link.face.sim.peer(config, 202, peer, reverse) == (owner, slot)
            if (owner < peer) or peer not in owners:
                gateways.append(((owner, port), (peer, other)))
    graph = radar.graph(
        owners, [edge for edge in gateways if all(v[0] in owners for v in edge)]
    )
    # No route from port 11 of the source or port 9 of the center can use
    # an external edge on its first or last step through those endpoints.
    assert 11 not in {p for p, _ in owners[home]["gateways"]}
    banks = bytes.fromhex(owners[center]["banks_hex"])
    edges = link.route.archive.law.LABELLING
    possible = []
    center_gateways = {p for p, _ in owners[center]["gateways"]}
    for idx, edge in enumerate(edges):
        if 1 in edge:
            port = next(p for p in edge if p != 1)
            if port not in center_gateways and not owners[center]["sector_word"] & (
                1 << port
            ):
                possible.append((port, idx))
    sweep, target, index = min(
        (sweep, port, idx)
        for sweep in range(source["sweep"] + 1, 1001)
        for port, idx in possible
        if banks[33 * (sweep - 1) + idx] == 0
    )
    assert (sweep, target) == (54, 9)
    return graph, (home, 11), (center, 1), (center, target), sweep, index


def ranges(graph, home, near, far):
    paths = [
        radar.path_to(home, v, radar.shortest_routes(graph, home)) for v in (near, far)
    ]
    results = {}
    for path, ticks, label in zip(paths, (4, 6), ("near", "far"), strict=True):
        attempts = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, ticks])
            bank = {
                key: radar.echo(p, graph, rng, cut=cut)
                for key, p, cut in (
                    ("forward", path, False),
                    ("reverse", path[::-1], False),
                    ("cut", path, True),
                )
            }
            for key in ("forward", "reverse"):
                assert bank[key]["roundtrip_ticks"] == ticks
                assert bank[key]["wrong"] == 0 and bank[key]["correct"] > 990
            assert bank["cut"]["erasures"] == radar.STARTS
            attempts.append(bank)
        results[label] = {
            "path": path,
            "half_return_ticks": ticks // 2,
            "keys": attempts,
        }
    return results


def certify_move(edge):
    """Check both address branches on all products of mark and clear clock rays."""
    pulse = link.face.sim.rotation(*edge, 0)
    np.testing.assert_allclose(pulse, np.eye(6), atol=2e-13)
    for m, c, sign, reversed_move in product(
        range(3, 6), range(3), link.SIGNS, (False, True)
    ):
        start = np.outer(np.eye(6)[m], np.eye(6)[c])
        if reversed_move:
            start = start.T
        final = link.booking(start, (0, 1), sign, pulse)
        np.testing.assert_allclose(final[start.astype(bool)], [0.5], atol=2e-13)
        np.testing.assert_allclose(final[start.T.astype(bool)], [sign / 2], atol=2e-13)
        np.testing.assert_allclose(link.face.weight(final), 0.5, atol=2e-13)


def route_law(distance):
    if distance == "near":
        return {("completed", 0): 1.0}
    # Each outcome is a fair sign times a fair retained location on this
    # calibrated mixed-sector contact.
    legs = defaultdict(float)
    for n in range(1, CAP + 1):
        for signs in product((0, 1), repeat=n):
            legs[True, sum(signs)] += 0.25**n
            if n == CAP:
                legs[False, sum(signs)] += 0.25**n
    ledger = defaultdict(float)
    for (moved, debit), chance in legs.items():
        if moved:
            for (returned, debit_back), return_chance in legs.items():
                slot = "completed" if returned else "return_stop"
                ledger[slot, debit + debit_back] += chance * return_chance
        else:
            ledger["outward_stop", debit] += chance
    np.testing.assert_allclose(sum(ledger.values()), 1)
    return ledger


def extract(pair, gateway, far, joint, weight_active):
    """Retain every sign as well as the final cold stock and remaining rungs."""
    identity = link.I3
    wave = np.einsum("abk,c,d,e->abcdek", pair, identity[0], identity[0], identity[0])
    probabilities = defaultdict(float)
    for i, j, k in product(range(2), repeat=3):
        s, t, u = [link.SIGNS[v] for v in (i, j, k)]
        first = link.booking(wave, (0, 2), s, gateway[s])
        tapped = link.booking(first, (1, 3), t, far[t])
        compared = link.booking(tapped, (2, 3), u, joint[u])
        choices = (
            [
                (v, link.booking(compared, (2, 4), link.SIGNS[v], identity))
                for v in range(2)
            ]
            if k and weight_active
            else [(-1, compared)]
        )
        for v, final in choices:
            for a, b, c, d, w in np.ndindex((3,) * 5):
                p = link.face.weight(final[a, b, c, d, w])
                if p < 1e-25:
                    continue
                assert a + b + c + d + w == 1
                probabilities[i, j, k, v, a + b, c + d, w] += p
    np.testing.assert_allclose(sum(probabilities.values()), 1)
    return probabilities


def resolved_table(path, final):
    result = {}
    for (slot, debit), p in path.items():
        if slot != "completed":
            result[slot, debit, -1, -1, -1, -1, 1, 0, 0] = p
            continue
        for row, mass in final.items():
            result[slot, debit, *row] = p * mass
    return result


def verify_switch(maximum):
    supply = link.reset
    for mode in ("recover", "dump"):
        aggregate = []
        for n in range(maximum + 1):
            # One commissioned slot per negative booking. Each returns
            # its pointer to zero and keeps its separate reserve/dump read.
            written = supply.shuttle(supply.READY, 0)
            reset = supply.shuttle(written, int(mode == "dump"))
            assert written[2] == 1 and reset[2] == 0
            assert sum(reset) == sum(supply.READY)
            aggregate.append(n * (supply.CAPACITY - reset[0]))
        assert aggregate == (
            [0] * (maximum + 1) if mode == "recover" else list(range(maximum + 1))
        )


def work(source, frames, settings, dial, gate, meter, pair):
    before, per_route, upper = transport.arrival(source, settings, frames, dial)
    herald = per_route * np.asarray(upper) / 16
    # Include original failures from the very same route and receiver enrollment.
    stops = [*before, 16 * per_route - 4 * sum(herald)]
    prefix_law = np.r_[stops, np.repeat(herald, 4)]
    carry = link.register_in_clock((4, 11), 0, dial)
    compare = link.register_in_clock((2, 4), 0, dial)
    weight_pulses = link.register_in_clock((2, 6), 0, dial)
    for pulse in weight_pulses.values():
        np.testing.assert_allclose(pulse, link.I3, atol=2e-13)
    copied = pair * np.eye(3)[None, :, :]
    verify_switch(2 * CAP + 4)
    arms = {}
    for distance, case in product(
        ("near", "far"), ("coherent", "copied", "weight_parked", "gateway_parked")
    ):
        material = copied if case == "copied" else pair
        transport.verify_herald(material, gate, meter)
        final = extract(material, gate, carry, compare, case != "weight_parked")
        table = resolved_table(route_law(distance), final)
        names = list(table)
        p = np.array(list(table.values()))
        completed = np.array([r[0] == "completed" for r in names])
        weights = np.array([r[-1] for r in names])
        signs = np.array([r[1] + sum(v == 1 for v in r[2:6]) for r in names])
        assert all(sum(r[-3:]) == 1 for r in names)
        available = (
            prefix_law
            if case != "gateway_parked"
            else np.r_[stops[:3], sum(prefix_law[3:]), np.zeros(len(prefix_law) - 4)]
        )
        records = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, len(arms)])
            first = counts(rng, available, STARTS)
            banks = np.array([counts(rng, p, int(h)) for h in first[4:]])
            assert int(first[:4].sum() + banks.sum()) == STARTS
            totals = banks.sum(axis=0)
            held = int(totals.sum())
            reached = int(totals[completed].sum())
            record = {
                "seed": seed,
                "original_stops": first[:4].tolist(),
                "prefix_banks": banks.tolist(),
            }
            if reached:
                radius_work = radius(reached)
                weight_received = float(totals @ weights / reached)
                weight_all = float(totals @ weights / held)
                sign_draw = float(totals @ signs / held)
                record.update(
                    heralds=held,
                    completed=reached,
                    weight_interval=[
                        weight_received - radius_work,
                        weight_received + radius_work,
                    ],
                    weight_per_herald_interval=[
                        weight_all - radius(held),
                        weight_all + radius(held),
                    ],
                    sign_rungs_per_herald_interval=[
                        sign_draw - radius(held, width=2 * CAP + 4),
                        sign_draw + radius(held, width=2 * CAP + 4),
                    ],
                    held_material_rungs=int(
                        totals @ np.sum([r[-3:] for r in names], axis=1)
                    ),
                )
                expected = {"coherent": 3 / 32, "copied": 1 / 16, "weight_parked": 0}[
                    case
                ]
                assert abs(weight_received - expected) < radius_work
                assert abs(reached / held - sum(p[completed])) < radius(held)
                assert abs(sign_draw - p @ signs) < radius(held, width=2 * CAP + 4)
            records.append(record)
        arms[f"{distance}_{case}"] = {
            "herald_probability": float(available[4:].sum()),
            "probability_completed_given_herald": float(sum(p[completed]))
            if case != "gateway_parked"
            else None,
            "raised_given_completed": float(p @ weights / sum(p[completed]))
            if case != "gateway_parked"
            else None,
            "dumped_rungs_given_herald": float(p @ signs)
            if case != "gateway_parked"
            else None,
            "record_axes": [
                "route_result",
                "move_negatives",
                "near_sign",
                "far_sign",
                "joint_sign",
                "battery_sign",
                "donor_rungs",
                "collector_rungs",
                "battery_rung",
            ],
            "bins": names,
            "station_records": records,
        }
    return arms


def compare_work(arms, gap):
    comparisons = []
    for station, seed in enumerate(SEEDS):
        rng = np.random.default_rng([seed, 11])
        matter = link.reset.clock(rng, gap)
        switch = link.reset.clock(rng, link.reset.GAP)
        records = {}
        for distance in ("near", "far"):
            a, b = (
                arms[f"{distance}_{case}"]["station_records"][station]
                for case in ("coherent", "copied")
            )

            def difference(field):
                x, y = a[field], b[field]
                return np.array([x[0] - y[1], x[1] - y[0]])

            excess = difference("weight_per_herald_interval") * matter["interval"]
            cost = difference("sign_rungs_per_herald_interval") * switch["interval"]
            net = excess - cost[::-1]
            assert 0 < excess[0] and net[1] < 0
            records[distance] = {
                "battery_excess_per_completed_pair": difference(
                    "weight_interval"
                ).tolist(),
                "recover_switch_net_battery_per_herald": excess.tolist(),
                "dump_switch_net_battery_per_herald": net.tolist(),
            }
        near = records["near"]["battery_excess_per_completed_pair"]
        far = records["far"]["battery_excess_per_completed_pair"]
        comparison = [far[0] - near[1], far[1] - near[0]]
        assert comparison[0] < 0 < comparison[1]
        comparisons.append(
            dict(
                matter_clock=matter,
                sign_clock=switch,
                stations=records,
                far_less_near_conditional_battery_excess=comparison,
            )
        )
    return comparisons


def acquire():
    source, knobs, frames, _, _ = link.route.booking_records()
    dial, gap, gate, meter, preparation = link.clock_and_bookings(source, knobs)
    _, _, admitted = link.enrolled_link(preparation)
    initial = np.outer(link.I3[0], link.I3[1])
    pair = link.booking(initial, (0, 1), -1, preparation[-1])[..., None] / np.sqrt(
        admitted
    )
    graph, home, near, far, sweep, index = enrolled_graph(source)
    assert (far[0], far[1]) in graph[near]
    certify_move((near[1], far[1]))
    arms = work(source, frames, knobs, dial, gate, meter, pair)
    return {
        "source": source,
        "source_receipt_sha256": digest(link.RECEIPT),
        "excerpt_sha256": digest(link.route.archive.RECEIPT),
        "design_sha256": digest(HERE / "DESIGN.md"),
        "held_move": [near, far],
        "recorded_zero_turn_booking": [sweep, index],
        "ranges": ranges(graph, home, near, far),
        "calibrated_matter_rung": round(gap, 12),
        "sign_rung": link.reset.GAP,
        "starts_per_station_and_arm": STARTS,
        "attempt_cap_each_way": CAP,
        "original_stop_order": [
            "reference_or_face",
            "route_stay",
            "link_refused",
            "lower_cold_rung",
        ],
        "prefix_order_route_gateway_meter": [
            [*word, left, right]
            for word in link.route.SIGNS
            for left, right in product(link.SIGNS, repeat=2)
        ],
        "post_herald_sign_encoding": {"plus": 0, "minus": 1, "unoffered": -1},
        "terminal_arms": arms,
        "held_local_collections": held_calorimetry.acquire(
            pair, dial, {"near": 1.0, "far": 1.0 - 0.5**CAP}, SEEDS
        ),
        "work_and_switch_comparisons": compare_work(arms, gap),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    answer = parser.parse_args()
    result = json.loads(json.dumps(acquire()))
    if answer.write:
        with RECEIPT.open("w") as out:
            json.dump(result, out, separators=(",", ":"))
            out.write("\n")
    else:
        assert result == json.loads(RECEIPT.read_text())
    print("Ranged native discharge, held controls and counts verified")


if __name__ == "__main__":
    main()
