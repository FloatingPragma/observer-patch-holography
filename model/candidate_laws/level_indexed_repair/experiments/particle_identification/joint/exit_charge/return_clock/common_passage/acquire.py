"""Reacquire two opposite signed sources on one shared directed crossing."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
RING, RIM, S = (LAB[k] for k in ("RING", "RIM", "S"))
OPENING = (0, 0, 0, 2, 2, 2)


def acquire(width):
    mesh, ids, stock = LAB["PRIOR"]["apparatus"](width)
    cases, roster = {}, {}
    for preset, sources in ((False, (None, 0, 5)), (True, (None, 0))):
        hand = np.zeros_like(mesh.hand)
        hand[[ids[u] for u in RING]] = OPENING
        if preset:
            hand[ids[RING[3]]] = (OPENING[3] + 1) % 3
        cold = S.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        for source in sources:
            key = ("advanced/" if preset else "common/") + str(source)
            grants = [] if source is None else [RING[source]]
            cases[key] = LAB["PRIOR"]["PROBE"]["record"](
                cold, ids, (*RING, *RIM), roster, grants
            )
        if not preset:
            for i in (2, 3):
                cases[f"deposit/{i}"] = LAB["PRIOR"]["PROBE"]["record"](
                    cold, ids, (*RING, *RIM), roster, [RIM[i]]
                )
    return dict(ring=RING, rim=RIM, roster=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(3)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if not archive.exists() and sys.argv[1:]:
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "All seven paired-ticket and twelve-station price books match on collars 3 and 6."
    )
