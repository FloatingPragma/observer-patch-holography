"""Read every archived gateway sign and spot a tempting alternate stopping rule."""

from hashlib import sha256
import json
import os
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ARCHIVE = Path(
    os.environ.get(
        "MV_ARCHIVE",
        "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129",
    )
)


def scan(k, manifest):
    name = f"L{k}.external"
    cells_per_face = 4**k
    hasher = sha256()
    by_face = []
    with (ARCHIVE / name).open("rb") as read:
        for _ in range(20):
            first = four = 0
            left = cells_per_face
            while left:
                n = min(left, 2**20)
                buf = read.read(3 * n)
                if len(buf) != 3 * n:
                    raise ValueError("Truncated gateway archive")
                hasher.update(buf)
                entrances = np.frombuffer(buf, dtype=np.uint8).reshape(-1, 3)
                visited = entrances[:, 0] | entrances[:, 1] | entrances[:, 2]
                first += int(np.count_nonzero(visited & 1))
                four += int(np.count_nonzero(visited & 15))
                left -= n
            by_face.append([first, four])
        assert not read.read(1)
    assert hasher.hexdigest() == manifest["files"][name]["sha256"]
    return {
        "level": k,
        "cells": 20 * cells_per_face,
        "sha256": hasher.hexdigest(),
        "first_positive": sum(x[0] for x in by_face),
        "four_positive": sum(x[1] for x in by_face),
        "root_face_counts_first_four": by_face,
    }


if __name__ == "__main__":
    manifest = json.loads((ARCHIVE / "manifest.json").read_bytes())
    results = [scan(k, manifest) for k in (12, 13)]
    output = HERE / "all-receipts.json"
    if "--write" in sys.argv:
        output.write_text(json.dumps(results, indent=2) + "\n")
    assert results == json.loads(output.read_bytes())
    for r in results:
        print(
            r["level"], r["four_positive"], r["cells"], r["four_positive"] / r["cells"]
        )
