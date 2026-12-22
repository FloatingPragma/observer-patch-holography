"""Extract identified byte ranges from the released formation archive."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

from model.experiments.mamenas_visser_formation import reader, reference
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere


HERE = Path(__file__).resolve().parent
MANIFEST = Path(reader.__file__).with_name("manifest.json")
WINDOW = 4096


def extract(folder):
    manifest = json.loads(MANIFEST.read_bytes())
    protocol = (folder / "protocol.json").read_bytes()
    assert sha256(protocol).hexdigest() == manifest["files"]["protocol.json"]["sha256"]
    cfg = json.loads(protocol)
    out = {
        "protocol_sha256": sha256(protocol).hexdigest(),
        "source_files": {},
        "levels": {},
    }
    for level in (12, 13):
        for kind, size in sphere.FILES.items():
            name = f"L{level}.{kind}"
            assert (folder / name).stat().st_size == 20 * 4**level * size
            out["source_files"][name] = manifest["files"][name]["sha256"]
        with (folder / f"L{level}.internal").open("rb") as f:
            prefix = f.read(9 * WINDOW)
        words = [
            int.from_bytes(prefix[i : i + 2], "little") & 4095
            for i in range(0, len(prefix), 9)
        ]
        assert words == [
            reference.word(reference.BASE + level, i, 0) & 4095 for i in range(WINDOW)
        ]
        cells = []
        singles = [i for i, word in enumerate(words) if word.bit_count() == 1]
        for i in sorted(set(range(16)) | set(singles)):
            parts = {
                kind: reader.row(folder, level, i, kind, n).hex()
                for kind, n in sphere.FILES.items()
            }
            peers = []
            for slot, gates in enumerate(bytes.fromhex(parts["gates"])):
                other, back = reader.peer(cfg, level, i, slot)
                peer_port = gates >> 4
                peer_word = (
                    int.from_bytes(
                        reader.row(folder, level, other, "internal", 9)[:2], "little"
                    )
                    & 4095
                )
                assert (
                    peer_word == reference.word(reference.BASE + level, other, 0) & 4095
                )
                peers.append(
                    {
                        "port": gates & 15,
                        "peer_cell": other,
                        "peer_port": peer_port,
                        "peer_slot": back,
                        "peer_sector": (peer_word >> peer_port) & 1,
                    }
                )
            cells.append(
                {
                    "level": level,
                    "cell": i,
                    "screen_cells": 20 * 4**level,
                    "peers": peers,
                    "cell_bytes_hex": parts,
                }
            )
        if level == 13:
            assert cells[0] == json.loads(sphere.EXCERPT.read_bytes())
        out["levels"][str(level)] = {
            "initial_words": words,
            "internal_prefix_sha256": sha256(prefix).hexdigest(),
            "cells": cells,
        }
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = (
        json.dumps(extract(args.archive), sort_keys=True, separators=(",", ":")) + "\n"
    ).encode()
    path = HERE / "formation.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    elif gzip.decompress(path.read_bytes()) != raw:
        raise ValueError("Archived byte ranges changed")
    print(
        "Verified both 4,096-address windows and all selected complete formation excerpts."
    )
