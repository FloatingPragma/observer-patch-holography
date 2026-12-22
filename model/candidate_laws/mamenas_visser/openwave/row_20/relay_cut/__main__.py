"""Reconstruct authenticated and material ranges with and without surface gateways."""

import argparse
from itertools import pairwise
import json
from pathlib import Path

import numpy as np
from scipy.stats import nbinom

from model.executable_model import federation
from model.experiments.mamenas_visser_formation import reader
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import Topology
from model.experiments.mamenas_visser_formation.lss202_records import RecordArchive

from ...observer_atlas.smart_batch.records import digest, radius
from ...row_21.radar_frames.rail import BANK, decode_rails
from ..comparison_green.instrument import one_contact
from ..independent_rod import measure as survey

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json"
STARTS = 2**16
SEEDS = (2016089, 2016101)
MATERIAL_LIMIT = 192
# Survey receiver indices, fixed before replay.
TARGET = {2: 1, 13: 2, 202: 1}


def restrict(neighbors, permitted):
    return {
        site: [peer for peer in peers if permitted(site, peer)]
        for site, peers in neighbors.items()
    }


def endpoints(graph, home, far):
    prior = survey.shortest_routes(graph, home)
    direct = survey.path_to(home, far, prior)
    gateways = {
        tuple(sorted((site, peer)))
        for site in graph
        if site[0] == home[0]
        for peer in graph[site]
        if peer[0] != home[0]
    }
    original_gateway = next(
        tuple(sorted((a, b))) for a, b in pairwise(direct) if a[0] != b[0]
    )
    # Retain just one alternative home gateway. Choose by address and incidence
    # before either reader runs. All other route edges use the registered menu.
    for kept in sorted(gateways - {original_gateway}):
        closed = gateways - {kept}
        reduced = restrict(graph, lambda a, b: tuple(sorted((a, b))) not in closed)
        tree = survey.shortest_routes(reduced, home)
        if far in tree:
            detour = survey.path_to(home, far, tree)
            if len(detour) > len(direct):
                break
    else:
        raise ValueError("No alternative home gateway changes the measured range")
    adjacent = next(site for site in min(gateways) if site[0] != home[0])

    def two_owners(target):
        owners = {home[0], target[0]}
        return restrict(graph, lambda a, b: a[0] == b[0] or {a[0], b[0]} <= owners)

    surviving = survey.shortest_routes(two_owners(far), home)
    assert far not in surviving and all(site[0] == home[0] for site in surviving)
    neighbor_tree = survey.shortest_routes(two_owners(adjacent), home)
    control = survey.path_to(home, adjacent, neighbor_tree)
    return (
        {
            "open": direct,
            "diverted": detour,
            "terminal_only": [],
            "adjacent_terminal_only": control,
        },
        sorted(closed),
        len(surviving),
    )


def echo(path, rng, blind=False):
    home = rng.integers(0, 2, STARTS)
    key = rng.integers(0, 2, STARTS)
    message = home.copy()
    active = np.ones(STARTS, bool)
    legs = len(path) - 1
    for appointment in range(2 * legs):
        live = np.flatnonzero(active)
        minus = rng.binomial(BANK, 0.5, len(live))
        bits = message[live]
        read = decode_rails(
            np.where(bits == 0, minus, 0), np.where(bits == 1, minus, 0)
        )
        active[live] = read >= 0
        message[live] = read
        if appointment == legs - 1:
            message[active] ^= key[active]
    reply = np.where(active, message ^ home, 2)
    if not path:
        reply.fill(2)
    if blind:
        reply = rng.integers(0, 2, STARTS)
    table = np.bincount(3 * key + reply, minlength=6).reshape(2, 3)
    if path:
        assert table[0, 1] == table[1, 0] == 0
        assert abs(table[:, :2].sum() / STARTS - (1 - 2**-BANK) ** (2 * legs)) < radius(
            STARTS
        )
    if blind:
        accuracy = (table[0, 0] + table[1, 1]) / STARTS
        assert abs(accuracy - 0.5) < radius(STARTS)
    return {
        "half_return_offers": legs if path else None,
        "key_by_reply": table.tolist(),
    }


def marker(path, rng):
    """Range the same endpoint with an independent sharp move meter."""
    if not path:
        return {
            "round_trip_offer_histogram": [0] * (MATERIAL_LIMIT + 1),
            "censored": STARTS,
        }
    contacts = 2 * (len(path) - 1)
    # Opposite sharp stocks give four equiprobable sign/destination pairs.
    # Fresh offers at the current edge until the committed marker moves are
    # geometric. The negative binomial samples the stopped sum of those waits.
    times = rng.negative_binomial(contacts, 0.5, STARTS) + contacts
    events = np.minimum(times, MATERIAL_LIMIT + 1)
    counts = np.bincount(events, minlength=MATERIAL_LIMIT + 2)
    obs = np.cumsum(counts[:-1]) / STARTS
    target = nbinom.cdf(np.arange(MATERIAL_LIMIT + 1) - contacts, contacts, 0.5)
    assert max(abs(obs - target)) < radius(STARTS)
    assert counts[-1] == 0
    mean = (counts[:-1] @ np.arange(MATERIAL_LIMIT + 1)) / (2 * STARTS)
    error = radius(STARTS, width=MATERIAL_LIMIT / 2)
    assert abs(mean - contacts) < error
    return {
        "round_trip_offer_histogram": counts[:-1].tolist(),
        "censored": int(counts[-1]),
        "predicted_mean_half_return_offers": contacts,
        "mean_half_return_offers": float(mean),
        "mean_half_return_interval": [mean - error, mean + error],
    }


def authentication(paths, folder, pilot, topology, level):
    gateways = sorted(
        {
            tuple(sorted((a, b)))
            for path in paths.values()
            for a, b in pairwise(path)
            if a[0] != b[0]
        }
    )
    result = []
    if level == 13:
        local = {
            owner: reader.read(folder, 13, owner)
            for edge in gateways
            for owner, _ in edge
        }
        for a, b in gateways:
            (first,) = [
                link
                for link in local[a[0]]["external"]
                if (link["port"], link["peer_cell"], link["peer_port"]) == (a[1], *b)
            ]
            second = local[b[0]]["external"][first["peer_slot"]]
            assert (second["port"], second["peer_cell"], second["peer_port"]) == (
                b[1],
                *a,
            )
            signs = first["AB_sign"]
            assert signs == second["AB_sign"]
            result.append({"endpoints": [a, b], "shared_signs": signs})
    elif level == 202:
        top = Topology.load(topology)
        owners = top.owners
        by_owner = {owner: i for i, owner in enumerate(owners)}
        with pilot.open("rb") as stream:
            archive = RecordArchive(stream)
            sweeps = range(1, archive.sweeps + 1)
            local = {
                o: archive.owner_record(o, sweeps) for edge in gateways for o, _ in edge
            }
            for a, b in gateways:
                row, remote = by_owner[a[0]], by_owner[b[0]]
                (slot,) = np.flatnonzero(
                    (top.neighbors[row] == remote) & (top.ports[row] == a[1])
                )
                back = int(top.reverse_slots[row, slot])
                assert (
                    top.neighbors[remote, back] == row
                    and top.ports[remote, back] == b[1]
                )
                signs = [x["sign_banks"][30 + slot] for x in local[a[0]]["history"]]
                assert signs == [
                    x["sign_banks"][30 + back] for x in local[b[0]]["history"]
                ]
                result.append({"endpoints": [a, b], "shared_eight_shot_banks": signs})
    return result


def acquire(folder, pilot, topology, center):
    prior = survey.HERE / "records.json"
    historical = json.loads(prior.read_text())
    graph13, receipt13 = survey.level13(folder)
    graph202, _, receipt202 = survey.level202(pilot, topology, center)
    assert receipt13 == historical["level13_input"]
    assert receipt202 == historical["level202_input"]
    # Read sign/position sensitivity independently of the echo decoder.
    for a, b in ((0, 1), (1, 0)):
        np.testing.assert_allclose(one_contact((0, 1), a, b, "retained")[:, 1:3], 0.25)
    board = federation(2)
    graph2 = survey.graph(
        range(board.cells), [(divmod(a, 12), divmod(b, 12)) for a, b in board.external]
    )
    result = {}
    for level, graph in ((2, graph2), (13, graph13), (202, graph202)):
        old = historical["cohorts"][str(level)]
        home = tuple(old["sites"][0])
        far = tuple(old["sites"][TARGET[level]])
        paths, cut, reached = endpoints(graph, home, far)
        assert len(paths["open"]) - 1 == old["half_return_ticks"][TARGET[level] - 1]
        banks = []
        for seed in SEEDS:
            echo_rng, marker_rng = [
                np.random.default_rng(s)
                for s in np.random.SeedSequence([seed, level]).spawn(2)
            ]
            reading = {
                label: {
                    "echo": echo(path, echo_rng),
                    "material": marker(path, marker_rng),
                }
                for label, path in paths.items()
            }
            reading["blind_echo"] = echo([], echo_rng, blind=True)
            banks.append({"seed": seed, "readings": reading})
        result[str(level)] = {
            "home": home,
            "held_receiver": far,
            "disabled_home_gateways": cut,
            "ports": len(graph),
            "ports_reachable_with_terminal_only_bookings": reached,
            "paths": paths,
            "archived_shared_bookings": authentication(
                paths, folder, pilot, topology, level
            ),
            "stations": banks,
        }
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "survey_sha256": digest(prior),
        "level13": receipt13,
        "level202": receipt202,
        "starts_per_bank": STARTS,
        "max_material_offers": MATERIAL_LIMIT,
        "panels": result,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("usb", "pilot", "topology", "center"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = acquire(args.usb, args.pilot, args.topology, args.center)
    payload = json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise ValueError("The cut comparison differs from its receipt")
    for level, panel in data["panels"].items():
        print(
            level,
            {
                label: len(path) - 1 if path else None
                for label, path in panel["paths"].items()
            },
        )


if __name__ == "__main__":
    main()
