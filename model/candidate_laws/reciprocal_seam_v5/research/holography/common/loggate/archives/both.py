"""Verify the two independently stored slot readings on Levels 1–4."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.cloud import archive

from .scan import HERE, LOAD, PIN, Q


def material(root, name, meta):
    pin = meta["runs"][name]["sha256"]
    manifest = archive.read_verified(name + "/manifest.json", pin, root)
    assert manifest == archive.read_verified(name + "/manifest.json", pin)
    n = manifest["owners"]

    def read(file, fmt="u1"):
        key = name + "/material/" + file
        blob = (root / key).read_bytes()
        info = manifest["files"][key]
        assert len(blob) == info["bytes"] and sha256(blob).hexdigest() == info["sha256"]
        return np.frombuffer(blob, dtype=fmt).reshape(n, -1).astype(np.int64)

    rows = read("rows.u8")
    edges = read("neighbors.u32", "<u4")
    reverse = read("reverse.u8")
    visits = read("visits.u8")
    electric = read("electric.i8", "i1")
    stamps = rows[:, 8:14:2] + 256 * rows[:, 9:14:2]
    values = Counter()
    active = 0
    for i in range(n):
        for s in range(3):
            k, t = int(edges[i, s]), int(reverse[i, s])
            assert edges[k, t] == i and reverse[k, t] == s
            if i >= k:
                continue
            rank = int(stamps[i, s])
            assert rank == stamps[k, t]
            e = int(electric[i, s])
            if not rank:
                assert e == electric[k, t] == -128
                continue
            a, x = int(visits[i, 2 + s]), int(visits[i, 5 + s])
            b, y = int(visits[k, 2 + t]), int(visits[k, 5 + t])
            assert e == -electric[k, t] == Q[x] - Q[a] == Q[b] - Q[y]
            assert (rows[i, 4 + s] & 15) == LOAD[a] + 4 * LOAD[b]
            assert (rows[k, 4 + t] & 15) == LOAD[b] + 4 * LOAD[a]
            active += 1
            values[a, b, x, y, e, rank > 4] += 1
    assert active == manifest["summary"]["offers"] - manifest["summary"]["abstained"]
    return values


def check(root):
    meta = archive.read_verified("campaign.json", PIN)
    records = json.loads((HERE / "scan.json").read_text())
    for row in records["levels"][:4]:
        name = row["name"]
        direct = material(root, name, meta)
        census = Counter(
            {
                (a, b, x, y, e, k): m
                for tag, a, b, x, y, e, *numbers in row["receipts"]
                for k, m in enumerate(numbers)
            }
        )
        assert direct == census
        print(name, sum(direct.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    check(parser.parse_args().root)
