"""Test which neighboring polarization changes can reach the archived center."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv

from .center_clock import CLOCK_PORT, decode
from .dynamic_slice import EXTERNAL, INTERNAL, READER, SHOTS, X, Y, rotation, wide_draws
from .lss202_geometry.topology import Topology
from .lss202_records import RecordArchive


RECEIPT = Path(__file__).with_name("center_visibility.json")
SHOT_BITS = 1 << np.arange(SHOTS)
PORT_BITS = 1 << np.arange(12)


@dataclass(frozen=True)
class Gateway:
    port: int
    pair: tuple[int, int]
    draw_owner: int
    draw_slot: int
    antipodal: bool


def enroll(archive, topology, owner, sectors, banks):
    home = topology.owners.index(owner)
    generators = mv.generators(*mv.port_vectors())
    words = archive.map_array("words")

    def word(index):
        return int(words[archive.owner_row(topology.owners[index])])

    gateways = []
    observations = []
    for slot, port_number in enumerate(topology.ports[home]):
        port = int(port_number)
        peer, reverse, peer_port = other_endpoint(topology, home, slot)
        peer_owner = topology.owners[peer]
        peer_sector = (word(peer) >> peer_port) & 1
        center_sector = int(sectors[port])
        antipodal = np.array_equal(generators[port], -generators[peer_port])
        if not antipodal and center_sector == peer_sector:
            raise ValueError(f"Center gateway {slot} can transmit polarization")

        # Aligned generators satisfy D_p = -D_q on an antipodal pair.
        # Both generator terms vanish for every recorded contrast.
        if owner < peer_owner:
            pair, draw_owner, draw_slot = (port, peer_port), owner, slot
        else:
            pair, draw_owner, draw_slot = (peer_port, port), peer_owner, reverse
        if antipodal:
            for count in range(SHOTS + 1):
                np.testing.assert_array_equal(rotation(*pair, count), np.eye(6))
        gateways.append(Gateway(port, pair, draw_owner, draw_slot, antipodal))
        observations.append({
            "center_port": port,
            "peer_port": peer_port,
            "center_sector": center_sector,
            "peer_sector": peer_sector,
            "antipodal": antipodal,
            "nonzero_archived_banks": int(np.count_nonzero(banks[:, 30 + slot])),
            "closed_peer_component": peer_component(topology, word, generators, peer, peer_port),
        })
    return gateways, observations


def other_endpoint(topology, index, slot):
    neighbor = int(topology.neighbors[index, slot])
    reverse = int(topology.reverse_slots[index, slot])
    return neighbor, reverse, int(topology.ports[neighbor, reverse])


def peer_component(topology, word, generators, peer, port):
    """Bound which stocks can affect an immediate peer before it compares with the center."""
    sectors = (word(peer) >> np.arange(12)) & 1
    sector = int(sectors[port])
    component = {port}
    pending = [port]
    while pending:
        port = pending.pop()
        for p, q in mv.LABELLING:
            if port in (p, q):
                neighbor = p + q - port
                if int(sectors[neighbor]) == sector and neighbor not in component:
                    component.add(neighbor)
                    pending.append(neighbor)
    for slot, port_number in enumerate(topology.ports[peer]):
        port = int(port_number)
        if port in component:
            neighbor, _, other_port = other_endpoint(topology, peer, slot)
            other_sector = (word(neighbor) >> other_port) & 1
            antipodal = np.array_equal(generators[port], -generators[other_port])
            if not antipodal and sector == other_sector:
                raise ValueError("A peer's same-sector component can transmit beyond its owner")
    return sorted(component)


def negative_mask(uniforms, probability):
    return int((uniforms.ravel() < np.clip(probability, 0, 1)) @ SHOT_BITS)


def replay(owner, sectors, gateways, banks, clicks, antipodal_override):
    stocks = np.where(sectors[:, None], Y, X).astype(complex)
    draw = wide_draws(202)
    clock_counts = [0] * 5
    for sweep, (recorded_banks, recorded_clicks) in enumerate(zip(banks, clicks, strict=True)):
        order = range(30) if sweep % 2 == 0 else range(29, -1, -1)
        for seam in order:
            p, q = mv.LABELLING[seam]
            probability = (1 - abs(np.vdot(stocks[p], stocks[q]))**2) / 2
            bank = negative_mask(draw(sweep, INTERNAL, seam, (owner,), SHOTS), probability)
            if bank != recorded_banks[seam]:
                raise ValueError(f"Internal bank mismatch on sweep {sweep + 1}, seam {seam}")
            count = bank.bit_count()
            if CLOCK_PORT in (p, q):
                clock_counts[min(count, 4)] += 1
            turn = rotation(p, q, count)
            stocks[p], stocks[q] = turn @ stocks[p], turn @ stocks[q]

        for slot, gate in enumerate(gateways):
            if gate.antipodal:
                bank = antipodal_override
            else:
                # The two committed sector subspaces are orthogonal. Every
                # independent endpoint comparison has negative probability 1/2.
                uniforms = draw(sweep, EXTERNAL, gate.draw_slot, (gate.draw_owner,), SHOTS)
                bank = negative_mask(uniforms, 0.5)
                if bank != recorded_banks[30 + slot]:
                    raise ValueError(f"Opposite-sector bank mismatch on sweep {sweep + 1}, slot {slot}")
            stocks[gate.port] = rotation(*gate.pair, bank.bit_count()) @ stocks[gate.port]

        probabilities = np.clip(1 - abs(stocks[np.arange(12), 3 * sectors])**2, 0, 1)
        uniforms = draw(sweep, READER, 0, (owner,), 24).reshape(2, 12)
        np.testing.assert_array_equal((uniforms < probabilities) @ PORT_BITS, recorded_clicks)
    return clock_counts


def run(records, topology):
    center = decode(records, topology)
    layout = Topology.load(topology)
    owner = int(center["owner"])
    sectors = (center["sector_word"] >> np.arange(12)) & 1
    with records.open("rb") as stream:
        archive = RecordArchive(stream)
        row = archive.owner_row(owner)
        banks = np.array(archive.map_array("sign_banks")[:, row])
        clicks = np.array(archive.map_array("click_words")[:, row])
        gateways, observations = enroll(archive, layout, owner, sectors, banks)
    controls = []
    for override in (0, (1 << SHOTS) - 1):
        clock_counts = replay(owner, sectors, gateways, banks, clicks, override)
        np.testing.assert_array_equal(clock_counts, center["clock_count_distribution"])
        controls.append({"antipodal_bank_override": override, "clock_count_distribution": clock_counts})
    return {
        "owner": center["owner"],
        "topology_digest": center["topology_digest"],
        "source_array_hashes": center["source_array_hashes"],
        "independent_reference_sha256": center["independent_reference_sha256"],
        "sweeps": len(banks),
        "gateways": observations,
        "regenerated_internal_banks_per_control": 30 * len(banks),
        "regenerated_opposite_sector_banks_per_control": sum(not g.antipodal for g in gateways) * len(banks),
        "compared_detector_bits_per_control": 12 * clicks.size,
        "clock_port_reference_visits": center["clock_port_reference_visits_by_sweep"][-1],
        "controls": controls,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(run(args.records, args.topology), indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(encoded)
    elif encoded != RECEIPT.read_text():
        raise SystemExit("Center visibility audit differs from the receipt")
    print(encoded, end="")


if __name__ == "__main__":
    main()
