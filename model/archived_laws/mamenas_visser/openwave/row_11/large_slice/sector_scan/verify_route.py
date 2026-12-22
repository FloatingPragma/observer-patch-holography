"""Replay the stations' detector words on selected native sector-zero routes."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import (
    ARRAYS,
    Topology,
)
from model.experiments.mamenas_visser_formation.reference import X, Y


def owner_rows(topology, owners):
    base = int(topology.meta["address_base"])
    packed = topology.address_suffixes
    rows = {}
    for owner in owners:
        suffix = int(owner) - base
        lo, hi = 0, len(packed)
        while lo < hi:
            mid = (lo + hi) // 2
            if int.from_bytes(packed[mid], "big") < suffix:
                lo = mid + 1
            else:
                hi = mid
        if lo == len(packed) or int.from_bytes(packed[lo], "big") != suffix:
            raise ValueError(f"Owner {owner} is absent from the topology")
        rows[owner] = lo
    return rows


def contact(topology, row, slot):
    neighbor = int(topology.neighbors[row, slot])
    reverse = int(topology.reverse_slots[row, slot])
    if neighbor < 0 or topology.neighbors[neighbor, reverse] != row:
        raise ValueError("The selected route lacks a reciprocal gateway")
    p, q = int(topology.ports[row, slot]), int(topology.ports[neighbor, reverse])
    return neighbor, reverse, p, q


def replay(topology, row, record):
    owner = int(record["owner"])
    word = int(record["sector_word"])
    stocks = np.array(
        [Y if word >> port & 1 else X for port in range(12)], dtype=complex
    )
    gates = [contact(topology, row, slot) for slot in range(3)]
    bits = 1 << np.arange(12)
    draw = sim.wide_draws(202)
    minimum = 1.0
    completed = 0
    for index, read in enumerate(record["history"]):
        if read["sweep"] != index + 1:
            break
        banks = [bank.bit_count() for bank in read["sign_banks"]]
        seams = range(30) if index % 2 == 0 else range(29, -1, -1)
        for i in seams:
            if banks[i]:
                p, q = law.LABELLING[i]
                stocks[[p, q]] = stocks[[p, q]] @ sim.rotation(p, q, banks[i]).T
        for slot, (other, _, p, q) in enumerate(gates):
            if banks[30 + slot]:
                a, b = (p, q) if row < other else (q, p)
                stocks[p] = sim.rotation(a, b, banks[30 + slot]) @ stocks[p]
        probability = np.clip(1 - np.sum(abs(stocks[:, [0, 3]]) ** 2, axis=1), 0, 1)
        uniforms = draw(index, sim.READER, 0, (owner,), 24).reshape(2, 12)
        minimum = min(minimum, float(np.min(abs(uniforms - probability))))
        predicted = (uniforms < probability) @ bits
        if tuple(predicted) != (read["click_word_A"], read["click_word_B"]):
            raise ArithmeticError(
                f"Detector replay differs at owner {owner}, sweep {index + 1}"
            )
        completed += 1
    return completed, minimum


def verify(topology, route, data):
    if len(route) < 3 or len({tuple(port) for port in route}) != len(route):
        raise ValueError("The selected circuit must be a simple cycle")
    records = {record["owner"]: record for record in data["owners"]}
    if set(records) != {owner for owner, _ in route}:
        raise ValueError("Fragment and route enroll different owners")
    positions = owner_rows(topology, records)
    if any(
        topology.distance[row] > data["run"]["radius"] for row in positions.values()
    ):
        raise ValueError("The selected circuit leaves the reported core")
    edges = set(tuple(sorted(edge)) for edge in law.LABELLING)
    shared = 0
    for (a, p), (b, q) in zip(route, route[1:] + route[:1], strict=True):
        if records[a]["sector_word"] >> p & 1 or records[b]["sector_word"] >> q & 1:
            raise ValueError("Route contains a port outside sector zero")
        if a == b:
            if tuple(sorted((p, q))) not in edges:
                raise ValueError("Route includes an unregistered internal seam")
            continue
        row = positions[a]
        slots = np.flatnonzero(topology.ports[row] == p)
        if len(slots) != 1:
            raise ValueError("Route assigns a port to the wrong gateway")
        slot = int(slots[0])
        peer, back, _, remote = contact(topology, row, slot)
        if peer != positions[b] or remote != q:
            raise ValueError("Route includes an unregistered gateway")
        for first, second in zip(
            records[a]["history"], records[b]["history"], strict=True
        ):
            if (
                first["sweep"] != second["sweep"]
                or first["sign_banks"][30 + slot] != second["sign_banks"][30 + back]
            ):
                raise ArithmeticError(
                    "Two stations disagree on the gateway's recorded bank"
                )
            shared += 1
    replays = [
        replay(topology, positions[owner], record) for owner, record in records.items()
    ]
    observations = sum(steps for steps, _ in replays)
    return {
        "route_ports": len(route),
        "owners": len(positions),
        "equal_gateway_bank_pairs": shared,
        "replayed_owner_sweeps": observations,
        "replayed_detector_bits": 24 * observations,
        "minimum_replayed_detector_margin": min(margin for _, margin in replays),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument("route", type=Path)
    parser.add_argument("fragment", type=Path)
    args = parser.parse_args()
    payload = args.fragment.read_bytes()
    if args.fragment.suffix == ".gz":
        payload = gzip.decompress(payload)
    data = json.loads(payload)
    with np.load(args.topology, allow_pickle=False) as source:
        topology = Topology(
            json.loads(source["metadata"].tobytes()),
            **{name: source[name] for name in ARRAYS},
        )
        if topology.digest() != data["run"]["topology_digest"]:
            raise ValueError(
                "Archive fragment and certificate have different topologies"
            )
    receipt = verify(topology, json.loads(args.route.read_bytes()), data)
    receipt["fragment_sha256"] = sha256(payload).hexdigest()
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
