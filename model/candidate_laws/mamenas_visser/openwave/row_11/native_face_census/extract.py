"""Acquire every singleton in the previously frozen held USB windows."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..held_daughter_order import extract as held

HERE = Path(__file__).resolve().parent
KEYS_SHA = "1136e0a3948015cd0e6d2a2225b2f58cde420ea3ac0e57108529e302f6cf8078"


def acquire(folder):
    saved = (held.HERE/"sources.json.gz").read_bytes()
    previous = json.loads(gzip.decompress(saved))
    manifest = (folder/"manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == previous["archive_manifest_sha256"]
    protocol = (folder/"protocol.json").read_bytes()
    assert sha256(protocol).hexdigest() == json.loads(manifest)["files"]["protocol.json"]["sha256"]
    rules = json.loads(protocol)
    keys, levels = [], {}
    for level, windows in previous["levels"].items():
        levels[level] = []
        with (folder/f"L{level}.internal").open("rb") as reader:
            for window in windows:
                start = window["first_address"]
                reader.seek(9*start)
                tape = reader.read(9*previous["window_addresses"])
                assert sha256(tape).hexdigest() == window["sha256"]
                words = np.ndarray((previous["window_addresses"],), dtype="<u2", buffer=tape, strides=(9,)) & 4095
                singletons = [i for i, word in enumerate(words.tolist()) if word.bit_count() == 1]
                assert singletons == window["singleton_offsets"]
                records = [held.excerpt(folder, rules, int(level), start+i) for i in singletons]
                assert records[:len(window["donors"])] == window["donors"]
                keys.extend((level, row["cell"], int(words[i]).bit_length()-1)
                            for i, row in zip(singletons, records, strict=True))
                levels[level].append({**window, "donors": records})
    assert sha256(held.encoded(keys)).hexdigest() == KEYS_SHA
    return {"held_excerpts_sha256": sha256(saved).hexdigest(), "singleton_keys_sha256": KEYS_SHA,
            "levels": levels}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    records = acquire(args.archive)
    data = held.encoded(records)
    path = HERE/"sources.json.gz"
    if args.write:
        with path.open("xb") as output:
            output.write(gzip.compress(data, compresslevel=6, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise SystemExit("Full native face census source differs")
    print({level: sum(len(w["donors"]) for w in windows) for level, windows in records["levels"].items()})


if __name__ == "__main__":
    main()
