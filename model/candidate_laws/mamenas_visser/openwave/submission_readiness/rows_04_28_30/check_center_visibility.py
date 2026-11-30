"""Replay the two center visibility controls on the 1,000-sweep export."""

import argparse
from collections import deque
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from model.experiments.mamenas_visser_formation.center_visibility import Gateway, replay
from model.experiments.mamenas_visser_formation.dynamic_slice import read_protocol, source_words
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.sphere_slice import certified_gateways


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_directory", type=Path)
    parser.add_argument("protocol_file", type=Path)
    args = parser.parse_args()
    archive_directory, protocol_file = args.archive_directory, args.protocol_file
    record_file = archive_directory / 'center.records.json'
    clock_file = archive_directory / 'center.clock.json'
    archive_manifest = {}
    for line in (archive_directory / 'archive.sha256').read_text().splitlines():
        digest, name = line.split('  ', 1)
        archive_manifest[name] = digest
    for path in (record_file, clock_file):
        assert sha256(path.read_bytes()).hexdigest() == archive_manifest[path.name]
    record = json.loads(record_file.read_text())
    clock = json.loads(clock_file.read_text())
    center, = record['owners']
    address = int(center['owner'])
    level = record['run']['level']
    assert address == int(clock['owner']) and level == 202
    assert record['run']['topology_digest'] == clock['topology_digest']
    protocol = read_protocol(protocol_file)
    ports = certified_gateways(protocol, level)

    def label_at(owner, port):
        return (int(source_words(level, (owner,), 'native')[0]) >> port) & 1

    def antipodal(port_a, port_b):
        return all(np.array_equal(frame[port_a], -frame[port_b]) for frame in frames)

    frames = candidate.port_vectors()
    center_sectors = (int(center['sector_word']) >> np.arange(12)) & 1
    assert int(source_words(level, (address,), 'native')[0]) == center['sector_word']
    assert 0 not in ports(address)
    probes = []
    observations = []
    for slot, center_port in enumerate(ports(address)):
        neighbor, reverse_slot = peer(protocol, level, address, slot)
        peer_port = ports(neighbor)[reverse_slot]
        assert peer(protocol, level, neighbor, reverse_slot) == (address, slot)
        assert clock['gateways'][slot]['center_port'] == center_port
        assert clock['gateways'][slot]['peer_port'] == peer_port
        peer_sector = label_at(neighbor, peer_port)
        quiet = antipodal(center_port, peer_port)
        assert quiet or center_sectors[center_port] != peer_sector

        # Trace only the equal-sector dependencies of the neighbor stock.
        reachable = {peer_port}
        pending = deque(reachable)
        while pending:
            port = pending.popleft()
            for left, right in candidate.LABELLING:
                if port not in (left, right):
                    continue
                adjacent = left + right - port
                if adjacent not in reachable and label_at(neighbor, adjacent) == peer_sector:
                    reachable.add(adjacent)
                    pending.append(adjacent)
        for neighbor_slot, neighbor_port in enumerate(ports(neighbor)):
            if neighbor_port not in reachable:
                continue
            exterior, exterior_slot = peer(protocol, level, neighbor, neighbor_slot)
            exterior_port = ports(exterior)[exterior_slot]
            exterior_sector = label_at(exterior, exterior_port)
            assert antipodal(neighbor_port, exterior_port) or exterior_sector != peer_sector

        if address < neighbor:
            pair = center_port, peer_port
            draw_owner, draw_slot = address, slot
        else:
            pair = peer_port, center_port
            draw_owner, draw_slot = neighbor, reverse_slot
        probes.append(Gateway(center_port, pair, draw_owner, draw_slot, quiet))
        observations.append({
            'center_port': center_port,
            'peer_port': peer_port,
            'center_sector': int(center_sectors[center_port]),
            'peer_sector': peer_sector,
            'antipodal': quiet,
            'neighbor_component_ports': sorted(reachable),
        })

    history = center['history']
    assert len(history) == record['run']['sweeps'] == 1000
    assert [row['sweep'] for row in history] == list(range(1, 1001))
    banks = np.asarray([row['sign_banks'] for row in history])
    clicks = np.asarray([[row['click_word_A'], row['click_word_B']] for row in history])
    for override in (0, 255):
        clock_counts = replay(address, center_sectors, probes, banks, clicks, override)
        assert clock_counts == clock['clock_count_distribution']

    print(json.dumps({
        'scope': 'Center visibility on the fixed independent-stock formation schedule and archived sector words. Within-sector polarization changes beyond the adjacent owners are invisible to the enrolled center records. This is an extension of the existing center replay, which imports the formation operators and addressed draws.',
        'run': record['run'],
        'registered_protocol_sha256': sha256(protocol_file.read_bytes()).hexdigest(),
        'center_records_sha256': archive_manifest[record_file.name],
        'center_clock_sha256': archive_manifest[clock_file.name],
        'sweeps_checked': len(history),
        'gateway_conditions': observations,
        'antipodal_sign_bank_overrides': [0, 255],
        'per_override': {
            'internal_banks_matched': len(candidate.LABELLING) * len(history),
            'opposite_sector_gateway_banks_matched': sum(not g.antipodal for g in probes) * len(history),
            'detector_bits_matched': len(center_sectors) * clicks.size,
            'clock_port_reference_visits': clock['clock_port_reference_visits_by_sweep'][-1],
        },
        'source_checks': 'Archived center and clock SHA-256 match. Recomputed center and neighboring geometry from the registered protocol and checked the reported port pairs. Neighbor labels derive from the addressed preparation rule. Replayed both extreme sign-bank interventions against all center detector words.'
    }, indent=2))


if __name__ == "__main__":
    main()
