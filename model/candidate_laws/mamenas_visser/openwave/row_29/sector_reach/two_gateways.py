"""Compare a far gateway booking and a far material read on two archived routes."""

import argparse
from hashlib import sha256
import json
from math import comb, log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation import reader, reference
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import Topology
from model.experiments.mamenas_visser_formation.lss202_records import RecordArchive

from .first_sweep import NEGATIVES, click_probabilities


RECEIPT = Path(__file__).with_name("two-gateways.json")
COUNTS = range(sim.SHOTS + 1)
STARTS = 2**27
SEEDS = (20261130101, 20261130109)
ARMS = ("aligned", "orthogonal_first", "orthogonal_second", "first_turn_held")
TOLERANCE = 3e-13


def negative_probability(left, right):
    return np.clip((1 - np.abs(left.conj() @ right) ** 2) / 2, 0, 1)


def ordered_ports(*edge):
    return tuple(port for _, port in sorted(edge))


def replay_internal(word, masks, shots, draws):
    sectors = (word >> np.arange(12)) & 1
    local = np.where(sectors[:, None], reference.Y, reference.X).astype(complex)
    for slot, (p, q) in enumerate(law.LABELLING):
        bits = draws(slot) < negative_probability(local[p], local[q])
        mask = sum(int(bit) << i for i, bit in enumerate(bits))
        assert mask == masks[slot]
        local[[p, q]] = (
            local[[p, q]] @ sum(reference.operators(p, q, mask.bit_count(), shots)).T
        )
    return local


def level13_route(folder):
    sim.read_protocol(folder / "protocol.json")
    route = ((30336, 8), (31808, 10), (31808, 7), (31808, 8), (31808, 3), (32512, 0))
    local, banks, gateway_checks = {}, {}, []
    for owner in dict(route):
        record = reader.read(folder, 13, owner)
        word = sum(bit << p for p, bit in enumerate(record["first_sectors"]))
        masks = [int(sign < 0) for sign in record["internal_AB_sign"]]

        def uniform(tag):
            return (
                reference.word(reference.BASE + 13, owner, tag) >> 11
            ) / reference.SCALE

        local[owner] = replay_internal(word, masks, 1, lambda slot: [uniform(slot + 1)])
        probability = click_probabilities(local[owner])
        for station, start in (("A", 32), ("B", 48)):
            hits = [
                int(uniform(start + p) < prob) for p, prob in enumerate(probability)
            ]
            assert hits == record[f"internal_reader_{station}"]
        banks[owner] = (word, masks)
        for link in record["external"]:
            endpoint = (owner, link["port"])
            peer = (link["peer_cell"], link["peer_port"])
            if (endpoint, peer) in (
                route[:2],
                route[-2:],
                route[:2][::-1],
                route[-2:][::-1],
            ):
                gateway_checks.append((min(endpoint, peer), tuple(link["AB_sign"])))

    for edge in (route[:2], route[-2:]):
        masks = [word for key, word in gateway_checks if key == min(edge)]
        assert len(masks) == 2 and masks[0] == masks[1]
    return (
        route,
        local,
        {
            "initial_sector_and_internal_banks": banks,
            "reciprocal_gateway_words": gateway_checks,
        },
    )


def level202_route(records, topology):
    top = Topology.load(topology)
    owners = top.owners
    local, archived, neighbors_by_owner = {}, {}, {}
    wide_draw = sim.wide_draws(202)
    with records.open("rb") as stream:
        archive = RecordArchive(stream)
        meta = archive.metadata
        assert meta["topology_digest"] == top.digest() and meta["arm"] == "native"
        core = np.flatnonzero(top.distance <= meta["radius"])
        neighbors = top.neighbors[core]
        assert len(core) == archive.owner_count and np.all(neighbors >= 0)
        vectors, _ = law.port_vectors()
        facing = top.ports[neighbors, top.reverse_slots[core]]
        can_turn = np.any(vectors[top.ports[core]] != -vectors[facing], axis=-1)
        degree = np.bincount(can_turn.sum(axis=1), minlength=4).tolist()
        center = int(meta["center"])
        route = (
            (center - 3, 10),
            (center - 5, 8),
            (center - 5, 1),
            (center - 5, 0),
            (center - 328, 3),
        )
        for owner in dict(route):
            record = archive.owner_record(owner, [1])
            first = record["history"][0]
            masks = first["sign_banks"]
            word = record["sector_word"]
            local[owner] = replay_internal(
                word,
                masks[:30],
                8,
                lambda slot: wide_draw(0, sim.INTERNAL, slot, (owner,), 8)[0],
            )
            row = owners.index(owner)
            links = {}
            after = local[owner].copy()
            for slot, port in enumerate(top.ports[row]):
                neighbor, back = top.neighbors[row, slot], top.reverse_slots[row, slot]
                endpoint = (owner, int(port))
                peer = (owners[neighbor], int(top.ports[neighbor, back]))
                mask = masks[30 + slot]
                links[endpoint] = (peer, mask)
                after[port] = (
                    sim.rotation(*ordered_ports(endpoint, peer), NEGATIVES[mask])
                    @ after[port]
                )
            neighbors_by_owner[owner] = links
            draws = wide_draw(0, sim.READER, 0, (owner,), 24).reshape(2, 12)
            np.testing.assert_array_equal(
                (draws < click_probabilities(after)) @ (1 << np.arange(12)),
                [first["click_word_A"], first["click_word_B"]],
            )
            archived[str(owner)] = record
        for a, b in (route[:2], route[-2:]):
            peer, mask = neighbors_by_owner[a[0]][a]
            assert peer == b and neighbors_by_owner[b[0]][b] == (a, mask)
    return (
        route,
        local,
        {"topology_sha256": top.digest(), "first_sweep_records": archived},
        degree,
    )


def binomial_probabilities(probability):
    return np.stack(
        [
            comb(sim.SHOTS, n) * probability**n * (1 - probability) ** (sim.SHOTS - n)
            for n in COUNTS
        ],
        axis=-1,
    )


def measure(level, route, local):
    rays = np.array([local[owner][port] for owner, port in route])
    np.testing.assert_allclose(np.linalg.norm(rays, axis=1), 1, atol=TOLERANCE, rtol=0)
    sectors = np.linalg.norm(rays[:, 3:], axis=1) > 0.5
    assert np.all(sectors == sectors[0])
    edges = tuple(
        ordered_ports(a, b) for a, b in zip(route[:-1], route[1:], strict=True)
    )
    assert set(edges[1:-1]) <= set(law.LABELLING)
    rotations = np.array([[sim.rotation(*edge, n) for n in COUNTS] for edge in edges])
    np.testing.assert_array_equal(
        rotations[-1], np.broadcast_to(np.eye(6), rotations[-1].shape)
    )

    start = 3 * int(sectors[0])
    aligned = rays[1, start : start + 3].real.copy()
    aligned /= np.linalg.norm(aligned)
    axis = np.eye(3)[np.argmin(np.abs(aligned))]
    axis -= np.dot(axis, aligned) * aligned
    axis /= np.linalg.norm(axis)
    basis = np.vstack((aligned, axis, np.cross(aligned, axis)))
    np.testing.assert_allclose(basis @ basis.T, np.eye(3), atol=TOLERANCE, rtol=0)
    sources = np.zeros((len(ARMS), 6))
    sources[:, start : start + 3] = basis[[0, 1, 2, 1]]
    first_probability = negative_probability(sources, rays[1])
    np.testing.assert_allclose(
        first_probability, [0, 0.5, 0.5, 0.5], atol=TOLERANCE, rtol=0
    )
    first = binomial_probabilities(first_probability)

    waiting = rotations @ rays[1:, None, :, None]
    waiting = waiting[..., 0]
    transitions = [
        binomial_probabilities(negative_probability(moved, ray))
        for moved, ray in zip(waiting[:-1], rays[2:], strict=True)
    ]
    # Retain the first comparison in the held arm and take its identity service.
    held_transition = np.broadcast_to(transitions[0][0], transitions[0].shape)
    arm_transitions = [transitions] * 3 + [[held_transition, *transitions[1:]]]

    terminal = []
    for law_at_stop, following in zip(first, arm_transitions, strict=True):
        for transition in following:
            law_at_stop = law_at_stop @ transition
        terminal.append(law_at_stop)
    terminal = np.asarray(terminal)
    np.testing.assert_allclose(
        terminal[[1, 3]], terminal[[2, 0]], atol=TOLERANCE, rtol=0
    )
    event = terminal[1] > terminal[0]
    event_probability = terminal[:, event].sum(axis=1)
    click_probability = float(click_probabilities(rays[-1]))

    # Two observables, two routes, all arms and both laboratories share the allowance.
    allowance = sqrt(log(2 * 2 * 2 * len(ARMS) * len(SEEDS) / 0.01) / (2 * STARTS))
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, level])
        observations = {}
        for arm, first_bins, following in zip(
            ARMS, first, arm_transitions, strict=True
        ):
            counts = rng.multinomial(STARTS, first_bins)
            first_counts = counts.copy()
            for transition in following:
                counts = sum(
                    rng.multinomial(int(n), row)
                    for n, row in zip(counts, transition, strict=True)
                )
            hits = rng.binomial(counts, click_probability)
            observations[arm] = {
                "first_gateway_count_histogram": first_counts.tolist(),
                "second_gateway_count_histogram": counts.tolist(),
                "second_gateway_count_histogram_with_material_click": hits.tolist(),
            }
            actual_event, actual_click = (
                counts[event].sum() / STARTS,
                hits.sum() / STARTS,
            )
            assert abs(actual_event - event_probability[ARMS.index(arm)]) < allowance
            assert abs(actual_click - click_probability) < allowance
        stations.append(observations)

    def contrasts(obs, histogram, index):
        rates = [np.asarray(obs[arm][histogram])[index].sum() / STARTS for arm in ARMS]
        return [float(rate - rates[0]) for rate in rates[1:]]

    observed = [
        {
            "second_gateway_event_contrasts": contrasts(
                obs, "second_gateway_count_histogram", event
            ),
            "far_material_click_contrasts": contrasts(
                obs, "second_gateway_count_histogram_with_material_click", slice(None)
            ),
        }
        for obs in stations
    ]
    for station in observed:
        positive, second, held = station["second_gateway_event_contrasts"]
        assert (
            min(positive, second) > 2 * allowance
            and abs(second - positive) < 2 * allowance
        )
        assert abs(held) < 2 * allowance
    return {
        "owner_and_port_route": [[str(owner), port] for owner, port in route],
        "first_gateway_negative_probability": first_probability.tolist(),
        "compared_second_gateway_counts": np.flatnonzero(event).tolist(),
        "forecast_second_gateway_count_laws": terminal.tolist(),
        "forecast_selected_event_probabilities": event_probability.tolist(),
        "forecast_far_material_click_probability_all_arms": click_probability,
        "simultaneous_99pct_difference_half_width": 2 * allowance,
        "station_counts": stations,
        "station_contrasts_relative_to_aligned": observed,
    }


def run(usb, records, topology):
    result = {
        "arms": ARMS,
        "starts_per_station_arm_and_route": STARTS,
        "station_seeds": SEEDS,
        "routes": {},
    }
    route202, local202, provenance202, degree = level202_route(records, topology)
    result["level202_core_owner_counts_by_number_of_nonantipodal_gateways"] = degree
    for level, (route, local, provenance) in (
        (13, level13_route(usb)),
        (202, (route202, local202, provenance202)),
    ):
        result["routes"][level] = {
            "archived_excerpt_sha256": sha256(
                json.dumps(provenance, sort_keys=True).encode()
            ).hexdigest(),
            **measure(level, route, local),
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("usb", type=Path)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    precise = json.dumps(run(args.usb, args.records, args.topology))
    rounded = json.loads(
        precise,
        parse_float=lambda x: float(f"{float(x):.10g}")
        if abs(float(x)) > 1e-13
        else 0.0,
    )
    output = json.dumps(rounded, indent=2) + "\n"
    if args.write:
        RECEIPT.write_text(output)
    elif output != RECEIPT.read_text():
        raise ValueError("Two-gateway observer records differ")
    print("Verified both routes and all held source and material comparisons.")
