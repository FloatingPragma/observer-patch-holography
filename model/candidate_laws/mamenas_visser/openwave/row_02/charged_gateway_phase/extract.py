"""Retain the held singleton's measured route and the actual archived gateway stock."""

import argparse
from collections import deque
import gzip
from hashlib import sha256
import json
from pathlib import Path

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import reader, reference

from ..charged_phase_transfer import measure as phase
from ...row_11.held_daughter_order import extract as held

HERE = Path(__file__).resolve().parent


def shortest_paths(origin, forbidden):
    neighbors = {site: [] for site in range(12)}
    for a, b in law.LABELLING:
        neighbors[a].append(b)
        neighbors[b].append(a)
    paths = {origin: [origin]}
    pending = deque([origin])
    while pending:
        site = pending.popleft()
        for neighbor in sorted(neighbors[site]):
            if neighbor not in paths and neighbor != forbidden:
                paths[neighbor] = [*paths[site], neighbor]
                pending.append(neighbor)
    return paths


def acquire(folder):
    archived = gzip.decompress((held.HERE / "sources.json.gz").read_bytes())
    assert sha256(archived).hexdigest() == phase.EXCERPT
    source = json.loads(archived)
    manifest = (folder / "manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == source["archive_manifest_sha256"]
    protocol = (folder / "protocol.json").read_bytes()
    assert sha256(protocol).hexdigest() == json.loads(manifest)["files"]["protocol.json"]["sha256"]
    cfg = json.loads(protocol)
    routes = []
    for label, windows in source["levels"].items():
        level = int(label)
        for window in windows:
            for donor in window["donors"]:
                port, ring, _ = phase.recovered(donor)
                paths = shortest_paths(ring[1], port)
                gates = []
                for slot, gate in enumerate(donor["peers"]):
                    other = gate["peer_cell"]
                    raw = reader.row(folder, level, other, "internal", 9)
                    word = int.from_bytes(raw[:2], "little") & 4095
                    assert word == reference.word(reference.BASE + level, other, 0) & 4095
                    peer_gate = reader.row(folder, level, other, "gates", 3)[gate["peer_slot"]]
                    assert peer_gate == ((gate["port"] << 4) | gate["peer_port"])
                    gates.append({**gate, "slot": slot, "peer_first_word": word,
                                  "peer_sector": (word >> gate["peer_port"]) & 1,
                                  "local_path": paths.get(gate["port"])})
                eligible = [gate for gate in gates if gate["local_path"] and not gate["peer_sector"]]
                selected = min(eligible, key=lambda g: (len(g["local_path"]), g["slot"]), default=None)
                peer = None
                if selected is not None:
                    peer = held.excerpt(folder, cfg, level, selected["peer_cell"])
                routes.append({"source": [label, donor["cell"], port], "gates": gates,
                               "selected_slot": selected["slot"] if selected is not None else None,
                               "peer_excerpt": peer})
    assert len(routes) == 240
    return {"manifest_sha256": source["archive_manifest_sha256"], "formation_excerpt_sha256": phase.EXCERPT,
            "routes": routes}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = acquire(args.archive)
    raw = held.encoded(data)
    path = HERE / "gateway_sources.json.gz"
    if args.write:
        with path.open("xb") as archive:
            archive.write(gzip.compress(raw, mtime=0))
    elif gzip.decompress(path.read_bytes()) != raw:
        raise SystemExit("Gateway archives differ from the earlier extraction")
    print(sum(row["selected_slot"] is not None for row in data["routes"]), "archived routes with clear peers")


if __name__ == "__main__":
    main()
