"""Reserved offers near the centre. A local appointment is a separate record."""

import argparse
import json
from pathlib import Path

import numpy as np

from .assess import HASH, record
from .glue import chart, signs
from .stream import HERE, PANEL, PIN, ROOT, ROW, SLICE, decode, digest, read_verified


def compare(p):
    assert digest(p) == HASH
    run = read_verified("manifest.json", PIN, ROOT)
    name = "catalogue/central.json"
    sha = run["files"][SLICE + "/" + name]["sha256"]
    pairs = read_verified(name, sha, ROOT)
    data = np.memmap(p, dtype=ROW, mode="r")
    ids = sorted({k for pair in pairs for k in pair["owners"]})
    index = data["k"].searchsorted(ids)
    v = data[index]
    assert np.array_equal(v["k"], ids)
    z = decode(v)
    lead = [(t + 1) // 2 for t in z[:3]]
    x = chart(
        v["c"].astype(np.int32),
        v["b"].astype(np.int32),
        lead,
        signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3),
    ).T
    cases = []
    for link in pairs:
        i, j = [ids.index(k) for k in link["owners"]]
        q = x[i] - x[j]
        cases.append(
            [
                *link["owners"],
                link["kind"],
                link["flux"],
                int(max(abs(q))),
                int(q.max() - q.min()),
                (ids[i] in PANEL or ids[j] in PANEL),
            ]
        )
    return {
        "manifest_sha256": PIN,
        "joined_sha256": HASH,
        "central_sha256": sha,
        "report": [
            [record(row), point.tolist()] for row, point in zip(v, x, strict=True)
        ],
        "pairs": cases,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "central.json")
    a = parser.parse_args()
    out = compare(a.scratch)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
    for i, j, kind, f, d, q, panel in out["pairs"]:
        print(i, j, kind, f, d, q / 2, panel)
