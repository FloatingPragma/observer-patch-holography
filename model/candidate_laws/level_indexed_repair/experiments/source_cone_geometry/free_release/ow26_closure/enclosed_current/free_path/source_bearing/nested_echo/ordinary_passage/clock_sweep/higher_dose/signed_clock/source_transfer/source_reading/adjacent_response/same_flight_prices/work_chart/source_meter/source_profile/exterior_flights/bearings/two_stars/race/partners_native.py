"""Inspect the reciprocal reports at the two matched gaps on each single grant."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "acquire.py"))
RADAR = run_path(str(HERE / "radar.py"))
PEERS = ((16, 7), (18, 83), (16, 33), (16, 83))
OUT = HERE / "partners.json.gz"


def acquire(registrations=PEERS):
    data = {False: {}, True: {}}
    shots = {label: cases for label, _, _, _, cases, _ in RADAR["load"]()}
    peers = [M["peer_openings"](*p) for p in registrations]
    for ordinary, *twins in zip(M["S"]["sources"](), *peers, strict=True):
        mesh, rev, label, source, _ = ordinary
        copies = [(np.arange(mesh.sink + 1), source)]
        for idx, reverse, key, bank in twins:
            assert (reverse, key) == (rev, label)
            copies.append((idx, bank))
        M["compare"](copies)
        data[rev][label] = {}
        for u, shot in shots[label].items():
            runs = M["fork"](copies, [u])
            assert M["release"](runs, u, rev) == shot["books"]
            M["compare"](runs)
            b = runs[0][1]
            marks = {}
            for (a, v), (_, twin) in zip(registrations, runs[1:], strict=True):
                for i, (reader, peer) in enumerate(((a, v), (v, a))):
                    marks[f"{reader}/{peer}"] = twin.front[
                        i, : b.credit[reader]
                    ].tolist()
            data[rev][label][str(u)] = marks
        print(label, rev, "all three grants", flush=True)
    assert data[True] == data[False] and data[True].keys() == shots.keys()
    return json.dumps(data[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record saves a new archive.")
    raw = acquire()
    if sys.argv[1:]:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw
    print(sha256(raw).hexdigest())
