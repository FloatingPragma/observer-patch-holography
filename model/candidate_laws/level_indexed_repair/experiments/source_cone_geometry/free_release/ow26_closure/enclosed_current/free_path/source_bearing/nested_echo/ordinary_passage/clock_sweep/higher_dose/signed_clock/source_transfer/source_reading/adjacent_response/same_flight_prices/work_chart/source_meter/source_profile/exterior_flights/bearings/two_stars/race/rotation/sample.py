"""Collect all three local journals with six separate registration controls."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys
import json

import numpy as np


def acquire(race):
    M = run_path(str(race / "acquire.py"))
    peers = ((36, 21), (92, 65), (16, 3), (38, 21), (42, 65), (10, 3))
    copies = [M["peer_openings"](*p) for p in peers]
    data = {}
    for plain, *twins in zip(M["S"]["sources"](), *copies, strict=True):
        mesh, rev, label, src, _ = plain
        initial = [(np.arange(mesh.sink + 1), src)]
        for idx, r, k, b in twins:
            assert (r, k) == (rev, label)
            initial.append((idx, b))
        M["compare"](initial)
        rows = {}
        for u in (8, 38, 42):
            runs = M["fork"](initial, [u])
            words = M["release"](runs, u, rev)
            M["compare"](runs)
            main = runs[0][1]
            users = (3, 21, 65)
            row = dict(
                books=words, ordinary={h: list(main.journal(h)) for h in users}, peer={}
            )
            for (a, v), (idx, b) in zip(peers, runs[1:], strict=True):
                row["peer"][a] = [list(b.journal(int(idx[h]))) for h in (v, a)]
            rows[str(u)] = row
        assert data.setdefault(label, rows) == rows
        print(rev, label, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    return raw


HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive once.")
    raw = acquire(HERE.parent)
    out = HERE / "sample.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print("Both traversals", sha256(raw).hexdigest())
