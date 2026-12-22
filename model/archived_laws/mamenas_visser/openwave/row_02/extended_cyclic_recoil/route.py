"""Verify the extended gateway cycles against the selected USB formation records."""

import gzip
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import reader, reference

from ...row_11.held_daughter_order import extract as held
from ..charged_phase_transfer import measure as phase

ROW = Path(__file__).resolve().parents[1]
ARCHIVE = Path("/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129")
INPUT_ROUTES = ROW / "charged_gateway_phase" / "gateway_sources.json.gz"
INPUT_CLOCK = ROW / "gateway_cyclic_clock" / "records.json.gz"
NATIVE_SEAMS = set(law.LABELLING)
ROUTES = {
    ("12", 4194413, 0): (
        (4194410, 1), (4194410, 5), (4194410, 4), (4194410, 3),
        (4194411, 0), (4194411, 1), (4194411, 8),
        (4194409, 10), (4194409, 0), (4194409, 1),
        (4194414, 2), (4194414, 10), (4194414, 0),
        (4194415, 3), (4194415, 2), (4194415, 10),
        (4194413, 8), (4194413, 3), (4194413, 4), (4194413, 2),
    ),
    ("13", 16777454, 9): (
        (16777442, 0), (16777442, 1), (16777442, 8),
        (16777443, 10), (16777443, 2), (16777443, 3),
        (16777440, 0), (16777440, 10), (16777440, 2),
        (16777360, 1), (16777360, 0), (16777360, 10),
        (16777363, 8), (16777363, 1), (16777363, 0),
        (16777361, 3), (16777361, 8), (16777361, 1),
        (16777442, 2), (16777442, 10),
    ),
}


def digest(data):
    return sha256(data).hexdigest()


def first_word(record):
    packed = bytes.fromhex(record["cell_bytes_hex"]["internal"])
    return [(packed[port // 8] >> (port % 8)) & 1 for port in range(12)]


def owner_record(archive, protocol, level, cell):
    recorded = held.excerpt(archive, protocol, level, cell)
    word = first_word(recorded)
    generated = reference.word(reference.BASE + level, cell, 0)
    assert word == [(generated >> port) & 1 for port in range(12)]
    return {**recorded, "archived_word": word}


def link_record(cells, start, finish):
    owner_a, port_a = start
    owner_b, port_b = finish
    packet = {"ports": [list(start), list(finish)]}
    if owner_a == owner_b:
        edge = sorted((port_a, port_b))
        assert tuple(edge) in NATIVE_SEAMS
        return {**packet, "kind": "internal", "labels": edge}

    left, right = cells[owner_a], cells[owner_b]
    (slot_a,) = [i for i, gate in enumerate(left["peers"])
                 if (gate["port"], gate["peer_cell"], gate["peer_port"]) == (port_a, owner_b, port_b)]
    slot_b = left["peers"][slot_a]["peer_slot"]
    assert right["peers"][slot_b] == {
        "port": port_b, "peer_cell": owner_a, "peer_port": port_a, "peer_slot": slot_a,
    }
    bytes_a = bytes.fromhex(left["cell_bytes_hex"]["gates"])
    bytes_b = bytes.fromhex(right["cell_bytes_hex"]["gates"])
    assert bytes_a[slot_a] == ((port_b << 4) | port_a)
    assert bytes_b[slot_b] == ((port_a << 4) | port_b)
    labels = [port_a, port_b] if owner_a < owner_b else [port_b, port_a]
    return {**packet, "kind": "gateway", "labels": labels,
            "gate_slots": [slot_a, slot_b], "gate_bytes": [bytes_a[slot_a], bytes_b[slot_b]]}


def load_routes(archive: Path):
    """Read the two frozen routes and the archive source backing every stop."""
    manifest = (archive / "manifest.json").read_bytes()
    assert manifest == Path(reader.__file__).with_name("manifest.json").read_bytes()
    archive_files = json.loads(manifest)["files"]
    protocol_bytes = (archive / "protocol.json").read_bytes()
    assert digest(protocol_bytes) == archive_files["protocol.json"]["sha256"]
    protocol = json.loads(protocol_bytes)
    assert [tuple(edge) for edge in protocol["internal_seams"]] == list(law.LABELLING)

    held_bytes = gzip.decompress((held.HERE / "sources.json.gz").read_bytes())
    assert digest(held_bytes) == phase.EXCERPT
    held_sources = json.loads(held_bytes)
    assert held_sources["archive_manifest_sha256"] == digest(manifest)
    gateway_bytes = INPUT_ROUTES.read_bytes()
    gateway_sources = json.loads(gzip.decompress(gateway_bytes))
    assert gateway_sources["manifest_sha256"] == digest(manifest)
    assert gateway_sources["formation_excerpt_sha256"] == digest(held_bytes)
    releases = {tuple(route["source"]): route for route in gateway_sources["routes"]}
    clock_bytes = gzip.decompress(INPUT_CLOCK.read_bytes())
    clocks = json.loads(clock_bytes)
    assert clocks["gateway_sources_sha256"] == digest(gateway_bytes)
    assert clocks["formation_excerpt_sha256"] == digest(held_bytes)
    assert set(ROUTES) == {tuple(row["source"]) for row in clocks["donors"]}

    verified = []
    for clock in clocks["donors"]:
        key = tuple(clock["source"])
        label, source_cell, source_port = key
        level = int(label)
        source_file_sha256 = {}
        for kind in held.sphere.FILES:
            filename = f"L{label}.{kind}"
            pinned = held_sources["source_file_sha256"][filename]
            assert pinned == archive_files[filename]["sha256"]
            assert (archive / filename).stat().st_size == archive_files[filename]["bytes"]
            source_file_sha256[filename] = pinned
        cycle = ROUTES[key]
        assert len(cycle) == len(set(cycle)) == 20
        peer = clock["peer_cell"]
        assert cycle[:2] == tuple((peer, port) for port in clock["cycle"][:2])

        release = releases[key]
        entered = release["gates"][release["selected_slot"]]
        assert entered["peer_cell"] == peer and entered["peer_port"] == cycle[0][1]
        (selected,) = [donor for window in held_sources["levels"][label]
                       for donor in window["donors"] if donor["cell"] == source_cell]
        assert first_word(selected) == [int(port == source_port) for port in range(12)]
        assert held.excerpt(archive, protocol, level, source_cell) == selected
        assert held.excerpt(archive, protocol, level, peer) == release["peer_excerpt"]

        cells = {cell: owner_record(archive, protocol, level, cell)
                 for cell in dict.fromkeys(owner for owner, _ in cycle)}
        word = [cells[owner]["archived_word"][port] for owner, port in cycle]
        assert cells[peer]["archived_word"] == clock["archived_word"]
        assert word[0] == word[1] == 0
        links = [link_record(cells, start, finish) for start, finish in pairwise((*cycle, cycle[0]))]
        assert sum(link["kind"] == "gateway" for link in links) == len(cells) == 6
        verified.append({
            "source": list(key), "peer_cell": peer, "exit_ports": [port for _, port in cycle[:2]],
            "cycle": [list(site) for site in cycle], "links": links, "owners": list(cells.values()),
            "archived_word": word, "archive_manifest_sha256": digest(manifest),
            "protocol_sha256": digest(protocol_bytes), "formation_excerpt_sha256": digest(held_bytes),
            "gateway_sources_sha256": digest(gateway_bytes), "cyclic_clock_sha256": digest(clock_bytes),
            "archive_file_sha256": source_file_sha256,
        })
    return verified
