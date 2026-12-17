"""Retain a small sufficient statistic from the v5 world-mode reference comparisons."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
FILE = ROOT / "bank.json"
TRAIN = list(range(3, 18))
HOLD = list(range(175, 192))
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"


def stencils(order):
    """Centre edge j. Return which side of each of j-1,j,j+1 survives to a complete stop."""
    n = len(order) + 1
    assert all(order[i] != order[i + 1] for i in range(n - 2))
    for side in (0, 1):
        visible = [
            i + side in (0, n - 1) or order[i] > order[i - 1 + 2 * side]
            for i in range(n - 1)
        ]
        for j in range(1, n - 2):
            if all(visible[j - 1 : j + 2]):
                yield (
                    j + side,
                    int(order[j - 1] > order[j]),
                    int(order[j + 1] > order[j]),
                )


def collect(source):
    docs = {}
    hashes = {}
    for filename in ("public", "paths", "pooled", "pool_prediction"):
        data = (source / f"{filename}.json").read_bytes()
        hashes[filename] = sha256(data).hexdigest()
        docs[filename] = json.loads(data)
    run = docs["paths"]
    bank = docs["public"]
    out = {
        "job": run["job"],
        "registration_sha256": run["sha256"],
        "manifest_sha256": PIN,
        "sources_sha256": hashes,
        "shots": bank["shots"],
        "guides": [],
        "sharp": [],
    }
    for i, g in enumerate(run["paths"]):
        if g["level"] != 202:
            continue
        assert g["manifest"] == PIN
        row = bank["paths"][i]
        n = len(g["stations"])
        assert row["path"] == i and sorted(row["markers"]) == list(range(n))
        layers = row["calendar"]
        order = [
            next(j for j, E in enumerate(layers) if edge in E) for edge in range(n - 1)
        ]
        assert all(order[j] != order[j + 1] for j in range(n - 2))
        assert all(
            (order[j] < order[j + 1]) == (g["edges"].index(j) < g["edges"].index(j + 1))
            for j in range(n - 2)
        )
        cols = sorted({x + d for x, _, _ in stencils(order) for d in [-1, 0, 1]})
        if cols:
            steps = TRAIN + HOLD if g["id"] == "L202-1" else HOLD
            raw = np.asarray(row["returns"])[:, steps, :, :][
                :, :, :, np.argsort(row["markers"])
            ]
            assert (raw.sum(axis=-1) == bank["shots"]).all()
            diff = (raw[:, :, :2] - raw[:, :, 2:])[:, :, :, cols]
            out["guides"].append(
                {
                    "name": g["id"],
                    "stations": g["stations"],
                    "edges": g["edges"],
                    "order": order,
                    "columns": cols,
                    "steps": steps,
                    "differences": diff.tolist(),
                }
            )
    for a, b in zip(
        docs["pooled"]["paths"], docs["pool_prediction"]["paths"], strict=True
    ):
        n = a["length"]
        j = (n - 1) // 2
        gap = 4 * np.arcsin(np.sin(np.pi * (0.5 - j / n)) / np.sqrt(2))
        index = np.flatnonzero(abs(np.asarray(b["beats"]) - gap) < 1e-8)
        assert len(index) == 1 and b["visible"][index[0]]
        out["sharp"].append([a["id"], a["end"], a["chart"], n, b["beats"][index[0]]])
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(collect(args.source), separators=(",", ":")) + "\n"
    if args.check:
        assert FILE.read_text() == text
        print("Reference differences and sharp-beat visibility agree.")
    else:
        print(text, end="")
