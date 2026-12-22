"""Enrol held formation excerpts from the USB archive without modifying it."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_formation import reader, reference

HERE = Path(__file__).resolve().parent
LEVELS = (12, 13)
WINDOW = 8192
PER_FACE = 6


def encoded(value):
    return (json.dumps(value, separators=(",", ":"), allow_nan=False) + "\n").encode()


def excerpt(folder, cfg, level, index):
    parts = {kind: reader.row(folder, level, index, kind, size)
             for kind, size in sphere.FILES.items()}
    peers = []
    for slot, pair in enumerate(parts["gates"]):
        other, back = reader.peer(cfg, level, index, slot)
        local, remote = pair & 15, pair >> 4
        other_gates = reader.row(folder, level, other, "gates", 3)
        assert other_gates[back] == ((local << 4) | remote)
        for kind in ("external", "external2"):
            remote_record = reader.row(folder, level, other, kind, 3)[back]
            # The low nibble holds shared signs. The high nibble holds local clicks.
            assert (remote_record ^ parts[kind][slot]) & 15 == 0
        peers.append({"port": local, "peer_cell": other, "peer_port": remote, "peer_slot": back})
    return {"cell": index, "peers": peers,
            "cell_bytes_hex": {kind: row.hex() for kind, row in parts.items()}}


def acquire(folder):
    registry = Path(reader.__file__).with_name("manifest.json").read_bytes()
    assert (folder / "manifest.json").read_bytes() == registry
    manifest = json.loads(registry)["files"]
    protocol = (folder / "protocol.json").read_bytes()
    assert sha256(protocol).hexdigest() == manifest["protocol.json"]["sha256"]
    cfg = json.loads(protocol)
    assert [tuple(edge) for edge in cfg["internal_seams"]] == list(law.LABELLING)
    used = {}
    levels = {}
    for level in LEVELS:
        for kind in sphere.FILES:
            name = f"L{level}.{kind}"
            assert (folder / name).stat().st_size == manifest[name]["bytes"]
            used[name] = manifest[name]["sha256"]
        root_size = 4**level
        windows = []
        with (folder / f"L{level}.internal").open("rb") as source:
            for face in range(20):
                start = face * root_size + root_size // 4
                source.seek(9 * start)
                tape = source.read(9 * WINDOW)
                assert len(tape) == 9 * WINDOW
                words = np.ndarray((WINDOW,), dtype="<u2", buffer=tape, strides=(9,)) & 4095
                expected = np.array([reference.word(reference.BASE + level, i, 0) & 4095
                                     for i in range(start, start + WINDOW)])
                np.testing.assert_array_equal(words, expected)
                singletons = [i for i, word in enumerate(words.tolist()) if word.bit_count() == 1]
                donors = [excerpt(folder, cfg, level, start + i) for i in singletons[:PER_FACE]]
                windows.append({"face": face, "first_address": start, "sha256": sha256(tape).hexdigest(),
                                "singleton_offsets": singletons, "donors": donors})
        levels[str(level)] = windows
    return {"archive_manifest_sha256": sha256(registry).hexdigest(), "source_file_sha256": used,
            "window_addresses": WINDOW, "enrolment_cap_per_window": PER_FACE, "levels": levels}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = acquire(args.archive)
    records = encoded(result)
    path = HERE / "sources.json.gz"
    if args.write:
        with path.open("xb") as target:
            target.write(gzip.compress(records, mtime=0))
    elif gzip.decompress(path.read_bytes()) != records:
        raise SystemExit("USB excerpts differ")
    print({level: sum(len(window["donors"]) for window in windows)
           for level, windows in result["levels"].items()})


if __name__ == "__main__":
    main()
