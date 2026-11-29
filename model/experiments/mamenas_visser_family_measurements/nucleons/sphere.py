"""Bounded, read-only extraction of one previously recorded sphere cell."""
import argparse
from itertools import combinations
import json
from pathlib import Path

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from model.experiments.mamenas_visser_formation import reader


HERE = Path(__file__).resolve().parent
EXCERPT = HERE / "archive_cell.json"
LEVEL = 13
FILES = {"gates": 3, "internal": 9, "external": 3, "internal2": 7, "external2": 3}


def selected_sites(word):
    faces, remote = {}, {}
    for total in (1, 2):
        candidates = [f for f in cell().faces() if sum(word[p] for p in f) == total]
        if not candidates:
            return {}, {}
        faces[str(total)] = candidates[0]
        triples = (tri for tri in combinations(range(12), 3) if sum(word[p] for p in tri) == total)
        remote[str(total)] = min(triples, key=lambda tri: (sum(edge in law.LABELLING
                                               for edge in combinations(tri, 2)), tri))
    return faces, remote


def extract(folder):
    for address in range(20 * 4**LEVEL):
        bits = int.from_bytes(reader.row(folder, LEVEL, address, "internal", 9)[:2], "little")
        word = [(bits >> p) & 1 for p in range(12)]
        faces, _ = selected_sites(word)
        if faces:
            break
    r = reader.read(folder, LEVEL, address)
    peers = []
    for contact in r["external"]:
        peer_word = int.from_bytes(reader.row(folder, LEVEL, contact["peer_cell"], "internal", 9)[:2], "little")
        peers.append({**{k: contact[k] for k in ("port", "peer_cell", "peer_port", "peer_slot")},
                      "peer_sector": (peer_word >> contact["peer_port"]) & 1})
    return {"level": LEVEL, "cell": address, "screen_cells": 20 * 4**LEVEL, "peers": peers,
            "cell_bytes_hex": {name: reader.row(folder, LEVEL, address, name, size).hex()
                               for name, size in FILES.items()}}


def first_word(record):
    field = int.from_bytes(bytes.fromhex(record["cell_bytes_hex"]["internal"])[:2], "little")
    return [(field >> p) & 1 for p in range(12)]


def steps(record):
    """Local endpoint indices, ordered generator labels and archived SWAP sign."""
    data = {key: bytes.fromhex(v) for key, v in record["cell_bytes_hex"].items()}
    tape = []
    for sweep in range(2):
        signs = int.from_bytes(data["internal"][2:6] if sweep == 0 else data["internal2"][:4], "little")
        for i in (range(30) if sweep == 0 else reversed(range(30))):
            a, b = law.LABELLING[i]
            tape.append((a, b, (a, b), 1 - 2*((signs >> i) & 1)))
        for slot, contact in enumerate(record["peers"]):
            a, q = contact["port"], contact["peer_port"]
            pair = (a, q) if record["cell"] < contact["peer_cell"] else (q, a)
            signs = data["external" if sweep == 0 else "external2"][slot]
            for j in range(4):
                tape.append((a, 12 + slot, pair, 1 - 2*((signs >> j) & 1)))
    return tape


def archived_clicks(record):
    cuts = []
    for name, begin in (("internal", 6), ("internal2", 4)):
        bits = int.from_bytes(bytes.fromhex(record["cell_bytes_hex"][name])[begin:], "little")
        cuts.append([[int((bits >> (port + 12*j)) & 1) for port in range(12)] for j in range(2)])
    return cuts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    text = json.dumps(extract(args.archive), indent=2) + "\n"
    if args.record:
        with EXCERPT.open("x") as f:
            f.write(text)
    elif text != EXCERPT.read_text():
        raise SystemExit("level-13 archive differs from the local excerpt")
    else:
        print("The level-13 cell excerpt matches its archive.")
