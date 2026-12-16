"""Which delay directions actually occur at the two ends of a baseline?"""

import argparse
import json
from pathlib import Path

import numpy as np

from .assess import HASH, record
from .stream import HERE, PANEL, PIN, ROW, decode, digest


def axial(p):
    assert digest(p) == HASH
    v = np.memmap(p, dtype=ROW, mode="r")
    cnt = np.zeros((8, 4, 3729), np.int64)
    hits = {}
    for i in range(0, len(v), 1 << 21):
        a = v[i : i + 2**21]
        z = decode(a)
        m = sum((1 << j) * ((t + 1) // 2) for j, t in enumerate(z[:3]))
        s = z[3] + 1 + (z[4] + 1) // 2
        q = (a["c"].astype("i4") + 3728 - a["b"]) // 2
        codes = (m * 4 + s) * 3729 + q
        cnt += np.bincount(codes, minlength=cnt.size).reshape(cnt.shape)
        for code, j in zip(
            (1, 2, 4, 5, 6, 7), (1500, 0, 1500, 1500, 1500, 1500), strict=True
        ):
            if code not in hits:
                keep = (m == code) & (2 * q - 3728 > j)
                if np.any(keep):
                    hits[code] = record(a[keep.argmax()])
    rows = []
    for k in range(8):
        for j in range(4):
            ix = np.flatnonzero(cnt[k, j])
            if len(ix):
                rows.append(
                    [
                        k,
                        j,
                        int(cnt[k, j].sum()),
                        int(ix[0]),
                        int(ix[-1]),
                        int(cnt[k, j, 1865:].sum()),
                        int(cnt[k, j, 1]),
                    ]
                )
    return {
        "manifest_sha256": PIN,
        "joined_sha256": HASH,
        "panel": list(PANEL),
        "rows": rows,
        "witness": hits,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "axis.json")
    a = parser.parse_args()
    out = axial(a.scratch)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
    print(*out["rows"], sep="\n")
