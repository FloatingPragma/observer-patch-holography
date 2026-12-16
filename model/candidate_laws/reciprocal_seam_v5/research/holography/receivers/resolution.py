"""Count exactly what a single matched report can distinguish without the name."""

import argparse
import json
from pathlib import Path

import numpy as np

from .assess import HASH, record
from .lines import position, versions
from .stream import HERE, PIN, ROW, digest


def cells(sorted_labels):
    nb = len(sorted_labels)
    rows = 0
    singletons = 0
    largest = 1
    prev = 0
    for start in range(1, nb, 1 << 21):
        a = sorted_labels[start - 1 : min(start + (1 << 21), nb)]
        jumps = np.flatnonzero(a[1:] != a[:-1]) + start
        if not len(jumps):
            continue
        cnt = np.diff(jumps, prepend=prev)
        prev = int(jumps[-1])
        rows += len(jumps)
        singletons += int((cnt == 1).sum())
        largest = max(largest, int(cnt.max()))
    largest = max(largest, nb - prev)
    return [rows + 1, singletons + int(nb - prev == 1), largest]


def count(p):
    assert digest(p) == HASH
    data = np.memmap(p, dtype=ROW, mode="r")
    full = np.empty(len(data), dtype=np.uint64)
    coords = np.empty(len(data), dtype=np.int32)
    hist = np.zeros(9, dtype=np.int64)
    example = {}
    for start in range(0, len(data), 1 << 20):
        v = data[start : start + (1 << 20)]
        t = versions(v)
        assert np.all(abs(t[0] - t[1:4]) == 1) and np.all(abs(t[4] - t[5:]) == 1)
        label = (t[0].astype(np.uint64) << 14) + t[4].astype(np.uint64)
        for z in (*list(t[1:4] < t[0]), *list(t[5:] < t[4])):
            label = (label << 1) + z
        full[start : start + len(v)] = (label << 16) + v["reports"]
        x = position(t)
        u = (x[1] - x[0]) // 28 + 3 * (x[2] - x[0]) // 28 + 4
        coords[start : start + len(v)] = x[0] * 9 + u
        hist += np.bincount(u, minlength=9)
        if not example:
            tmp = full[start : start + len(v)]
            ix = np.argsort(tmp)
            eq = tmp[ix[:-1]] == tmp[ix[1:]]
            if eq.any():
                i = int(eq.argmax())
                example = {"x": record(v[ix[i]]), "y": record(v[ix[i + 1]])}
    coords.sort()
    locations = cells(coords)
    del coords
    full.sort()
    port = cells(full)
    full >>= 16
    versions_only = cells(full)
    return {
        "joined_sha256": HASH,
        "manifest_sha256": PIN,
        "origins": len(data),
        "spatial_codes": locations,
        "versions": versions_only,
        "versions_slots_load": port,
        "lines": hist.tolist(),
        "collision": example,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "resolution.json")
    a = parser.parse_args()
    out = count(a.scratch)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
    print(out)
