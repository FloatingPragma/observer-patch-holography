"""Count published repair bookings, hashing the original first-sweep files in the same pass."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from model.executable_model import cell, rotations

HERE = Path(__file__).resolve().parent
FORMATION = HERE.parents[1] / "mamenas_visser_formation"
BOOKINGS = HERE / "bookings.json"


def decode(executable, path, incident, expected):
    byte_count = 0
    digest = sha256()
    header = " ".join(str(i) for edges in incident for i in edges) + "\n"
    with subprocess.Popen(
        [executable], stdin=subprocess.PIPE, stdout=subprocess.PIPE
    ) as proc:
        proc.stdin.write(header.encode())
        with path.open("rb") as source:
            while block := source.read(9 * 1024 * 1024):
                byte_count += len(block)
                digest.update(block)
                proc.stdin.write(block)
        proc.stdin.close()
        output = proc.stdout.read().splitlines()
        if (
            proc.wait()
            or byte_count != expected["bytes"]
            or digest.hexdigest() != expected["sha256"]
        ):
            raise ValueError(
                f"Incomplete or mismatched first-sweep archive at {path.name}"
            )
    words = np.zeros((4096, 5), dtype="int64")
    histories = np.zeros((2, 12, 32, 4), dtype="int64")
    for line in output:
        tag, *values = line.split()
        numbers = [int(i) for i in values]
        if tag == b"W":
            words[numbers[0]] = numbers[1:]
        elif tag == b"H":
            histories[tuple(numbers[:3])] = numbers[3:]
        else:
            raise ValueError("Unexpected decoder output")
    return words, histories


def make(archive):
    manifest_path = FORMATION / "manifest.json"
    if (archive / "manifest.json").read_bytes() != manifest_path.read_bytes():
        raise ValueError("The attached universe and repository manifests differ")
    manifest = json.loads(manifest_path.read_bytes())
    protocol = (archive / "protocol.json").read_bytes()
    if sha256(protocol).hexdigest() != manifest["files"]["protocol.json"]["sha256"]:
        raise ValueError("Unrecognized seam protocol")
    cfg = json.loads(protocol)
    seams = cell().seams
    incident = [[i for i, e in enumerate(seams) if p in e] for p in range(12)]
    if cfg["internal_seams"] != [list(e) for e in seams] or cfg["incident"] != incident:
        raise ValueError(
            "Incident seam ordering differs from the registered detector chart"
        )
    labels = np.arange(4096)
    bits = (labels[:, None] >> np.arange(12)) & 1
    canonical = (bits @ (1 << np.array(rotations())).T).min(axis=1)
    shapes, groups = np.unique(canonical, return_inverse=True)
    words = [f"{w:012b}"[::-1] for w in shapes]
    published = {
        s["word"]: s
        for s in json.loads((FORMATION / "patterns.json").read_bytes())["shapes"]
    }
    levels = {}
    with TemporaryDirectory() as temp:
        executable = Path(temp) / "census"
        subprocess.run(
            [
                "c++",
                "-std=c++20",
                "-O3",
                str(HERE / "census.cpp"),
                "-o",
                str(executable),
            ],
            check=True,
        )
        for level in manifest["levels"]:
            name = f"L{level}.internal"
            expected = manifest["files"][name]
            raw_words, hist = decode(executable, archive / name, incident, expected)
            counts = np.zeros((len(shapes), 5), dtype="int64")
            np.add.at(counts, groups, raw_words)
            if counts[:, 0].sum() != 20 * 4**level:
                raise ValueError("An address is missing")
            for w, row in zip(words, counts, strict=True):
                old = published[w]["levels"][str(level)]
                if row[0] != old["cells"] or row[4] != sum(
                    v[1] for v in old["port_orbits"].values()
                ):
                    raise ValueError(
                        f"Independent shape counts disagree at L{level}, {w}"
                    )
            for sector, w in ((1, "100000000000"), (0, "111111111110")):
                minority_port = w.index(str(sector))
                previous = published[w]["levels"][str(level)]["port_orbits"][
                    str(minority_port)
                ]
                totals = hist[sector].sum(axis=(0, 1))
                if (totals[0], totals[3]) != (previous[0], previous[1]):
                    raise ValueError(
                        "Minority port ordering differs from the archived detector counts"
                    )
            levels[str(level)] = {
                "raw": expected,
                "shape_counts": counts.tolist(),
                "minority_port_histories": hist.tolist(),
            }
            print(f"L{level} verified, {counts[:, 0].sum():,} cells", flush=True)
    return {
        "schema": "oph.mv.first_sweep_effort.v1",
        "manifest_sha256": sha256(manifest_path.read_bytes()).hexdigest(),
        "shapes": words,
        "incident_seam_indices": incident,
        "shape_columns": [
            "cells",
            "active_seams",
            "clicks_A",
            "clicks_B",
            "coincident_ports",
        ],
        "minority_axes": [
            "minority sector 0 or 1",
            "physical port",
            "five incident AB signs in service order, bit 0 first",
        ],
        "minority_columns": ["port_exposures", "clicks_A", "clicks_B", "coincidences"],
        "levels": levels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(make(args.archive), separators=(",", ":"), allow_nan=False) + "\n"
    if args.check:
        if BOOKINGS.read_text() != text:
            raise SystemExit("Archive replay differs")
    else:
        BOOKINGS.write_text(text)
