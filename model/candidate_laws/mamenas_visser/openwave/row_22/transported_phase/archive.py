"""Read the preregistered level-13 receiver cohort and replay its preparation."""

import json
from pathlib import Path

import numpy as np

from model.executable_model import cell
from model.experiments.mamenas_visser_formation import reader, reference
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

from ...observer_atlas.smart_batch.records import digest

LEVEL = 13
CELLS = 20 * 4**LEVEL
WINDOW = 65536
START = CELLS // 2
COHORT = 8
SPHERE = rest.sphere
MANIFEST = Path(reader.__file__).with_name("manifest.json")


def extract(folder):
    manifest = json.loads(MANIFEST.read_bytes())["files"]
    protocol = folder / "protocol.json"
    assert digest(protocol) == manifest["protocol.json"]["sha256"]
    config = json.loads(protocol.read_text())
    sources = {}
    for kind, width in SPHERE.FILES.items():
        name = f"L{LEVEL}.{kind}"
        assert (folder / name).stat().st_size == CELLS * width
        sources[name] = manifest[name]["sha256"]

    def sector_word(address):
        data = reader.row(folder, LEVEL, address, "internal", 9)
        word = int.from_bytes(data[:2], "little") & 4095
        assert word == reference.word(reference.BASE + LEVEL, address, 0) & 4095
        return word

    def excerpt(address):
        public = reader.read(folder, LEVEL, address)
        peers = []
        for contact in public["external"]:
            neighbor, peer_port = contact["peer_cell"], contact["peer_port"]
            a, k = reader.peer(config, LEVEL, neighbor, contact["peer_slot"])
            assert a == address
            reciprocal = reader.row(folder, LEVEL, neighbor, "gates", 3)[
                contact["peer_slot"]
            ]
            assert reciprocal == (contact["port"] << 4) | peer_port
            assert reader.peer(config, LEVEL, address, k)[0] == neighbor
            peers.append(
                {
                    **{
                        key: contact[key]
                        for key in ("port", "peer_cell", "peer_port", "peer_slot")
                    },
                    "peer_sector": (sector_word(neighbor) >> peer_port) & 1,
                }
            )
        return {
            "cell": address,
            "peers": peers,
            "cell_bytes_hex": {
                kind: reader.row(folder, LEVEL, address, kind, width).hex()
                for kind, width in SPHERE.FILES.items()
            },
        }

    with (folder / f"L{LEVEL}.internal").open("rb") as f:
        f.seek(9 * START)
        data = f.read(9 * WINDOW)
    assert len(data) == 9 * WINDOW
    words = [
        int.from_bytes(data[i : i + 2], "little") & 4095 for i in range(0, len(data), 9)
    ]
    assert words == [
        reference.word(reference.BASE + LEVEL, START + i, 0) & 4095
        for i in range(WINDOW)
    ]
    samples = []
    board = cell()
    singletons = 0
    for i, word in enumerate(words):
        if word.bit_count() != 1:
            continue
        singletons += 1
        address = START + i
        port = word.bit_length() - 1
        gates = reader.row(folder, LEVEL, address, "gates", 3)
        for slot, gate in enumerate(gates):
            if gate & 15 != port:
                continue
            peer, _ = reader.peer(config, LEVEL, address, slot)
            receiver_port = gate >> 4
            receiver_word = sector_word(peer)
            if receiver_word & (1 << receiver_port):
                continue
            local = [
                v
                for v in board.neighbours[receiver_port]
                if not receiver_word & (1 << v)
            ]
            if local:
                samples.append(
                    {
                        "source": excerpt(address),
                        "receiver": excerpt(peer),
                        "gateway_ports": [port, receiver_port],
                        "reference_port": min(local),
                    }
                )
        if len(samples) == COHORT:
            break
    assert len(samples) == COHORT
    return {
        "protocol_sha256": digest(protocol),
        "level": LEVEL,
        "start": START,
        "screened_addresses": i + 1,
        "singletons_screened": singletons,
        "archive_manifest_file_sha256": sources,
        "samples": samples,
    }


def stock(record, port, sector):
    """Reprepare a named material from its recorded sectors and public appointments."""
    assert SPHERE.first_word(record)[port] == sector
    rotation, _ = rest.material(SPHERE.steps(record), port, sector, np.sqrt(2))
    vector = rotation[:, 0]
    return np.outer(vector, vector.conj())
