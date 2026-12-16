"""What one own receipt and three contrasts can encode, for each receiver."""

import argparse
import json
from pathlib import Path

import numpy as np

from .assess import HASH, record
from .four import ANCHOR, lift
from .stream import HERE, PANEL, PIN, ROW, decode, digest


def scores(hist):
    out = []
    for s in range(16):
        minus = 15 - s
        accepted = minus * 16 + s
        out.append(sum(int(n) for j, n in enumerate(hist) if j & accepted == 0))
    return out


def faces(p):
    assert digest(p) == HASH
    data = np.memmap(p, dtype=ROW, mode="r")
    bins = np.zeros((7, 256), dtype=np.int64)
    examples = [{} for a in PANEL]
    for start in range(0, len(data), 1 << 20):
        v = data[start : start + (1 << 20)]
        c = v["c"].astype(np.int32)
        b = v["b"].astype(np.int32)
        z = decode(v)
        lead = [(1 + i) // 2 for i in z[:3]]
        s = 1 + z[3] + (1 + z[4]) // 2
        x = lift(c, b, lead, s)
        for j, r in enumerate((c, c - z[0], c - z[1], c - z[2], b, b - z[3], b - z[4])):
            labels = np.zeros(len(v), np.uint8)
            for i in range(4):
                y = x[i] - ANCHOR[j, i]
                assert np.all(abs(y) <= r)
                labels |= ((y == r).astype(np.uint8) << i) | (
                    (y == -r).astype(np.uint8) << (4 + i)
                )
            assert labels.all()
            counts = np.bincount(labels, minlength=256)
            for key in np.flatnonzero((counts > 0) & (bins[j] == 0)):
                examples[j][str(key)] = record(v[(labels == key).argmax()])
            bins[j] += counts
    table = [scores(row) for row in bins]
    return {
        "manifest_sha256": PIN,
        "joined_sha256": HASH,
        "receivers": list(PANEL),
        "cases": len(data),
        "counts": [{str(j): int(n) for j, n in enumerate(row) if n} for row in bins],
        "errors": table,
        "examples": examples,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "atlas.json")
    a = parser.parse_args()
    out = faces(a.scratch)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
    for j, row in enumerate(out["errors"]):
        print(
            PANEL[j],
            min(row),
            [i for i, v in enumerate(row) if v == min(row)],
            out["counts"][j],
        )
