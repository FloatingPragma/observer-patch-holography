"""Verify every enrolled local seal against the same public record and order."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import causal, receive


def seals(dist, T, root, book):
    """From measured headers, predict every incoming origin set by shortest path."""
    n = len(dist)
    hashes = book["active_root"]
    if sha256(hashes.tobytes()).hexdigest() != root:
        raise ValueError("different active packet set")
    hist = {}
    for who, d in enumerate(dist):
        end = T + int(max(d)) + 1
        if end != book["seal"][who] or np.count_nonzero(d == 0) != 1 or d[who] != 0:
            raise ValueError("bad seal age")
        current = hashes[who].tobytes()
        covered = 1
        for lag in range(1, end - T):
            bitset = d == lag
            raw = np.packbits(bitset, bitorder="little").tobytes()
            covered += int(bitset.sum())
            current = sha256(current + raw + bytes(33)).digest()
        if covered != n:
            raise ValueError("missing origin")
        sign = int(book["hand"][end - 1, who])
        suffix = bytes((n + 7) // 8) + bytes([sign % 256]) + bytes.fromhex(root)
        if (
            abs(sign) != 1
            or sha256(current + suffix).digest() != book["local_root"][who].tobytes()
        ):
            raise ValueError("wrong sealed packet set")
        hist[str(end)] = hist.get(str(end), 0) + 1
    return hist


def audit(name):
    log, _, _, receipts, _ = receive.load(name)
    d = causal.distances(log["neighbors"])
    root = receipts["home"]["active_sha256"]
    with np.load(receive.ROOT / name / "lab.npz", allow_pickle=False) as f:
        hist = seals(d, log["passes"], root, dict(f))
    return dict(
        homes=len(d),
        origins_per_home=len(d),
        duration=log["passes"],
        active_sha256=root,
        seal_histogram=hist,
        distance_sha256=sha256(d.tobytes()).hexdigest(),
    )


if __name__ == "__main__":
    rows = {name: audit(name) for name in ("panel", "reach", "pair", "duplex")}
    Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
    for name, row in rows.items():
        print(name, row["seal_histogram"], flush=True)
