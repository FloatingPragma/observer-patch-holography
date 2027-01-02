"""Launch one additional unit at each occupied site outside the three readers."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
PLAN = "a96457d8510ddce9cb5c7d4da219061441f4ed7fdd48c1ec7b616ebe7d0c71c3"


def acquire():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    saved = {}
    for ordinary, twin in zip(
        A["S"]["sources"](), A["peer_openings"](8, 65), strict=True
    ):
        mesh, rev, label, src, _ = ordinary
        idx, reverse, key, registered = twin
        assert (rev, label) == (reverse, key)
        copies = [(np.arange(mesh.sink + 1), src), (idx, registered)]
        A["compare"](copies)
        occupied = list(map(int, np.flatnonzero(src.stock)))
        assert (
            src.settled
            and src.stock.max() == 1
            and all(mesh.active[u] for u in occupied)
        )
        rows = {}
        base = int(src.credit[65])
        for u in occupied:
            if u in (21, 65, 3):
                continue
            runs = A["fork"](copies, [u])
            words = A["release"](runs, u, rev)
            A["compare"](runs)
            b = runs[1][1]
            assert b.settled and not b.remaining
            n = int(b.credit[65])
            marks = b.front[1, base:n].tolist()
            if marks:
                assert (
                    marks
                    == [
                        e["latestForeignCredit"]
                        for e in b.journal(65)
                        if e["kind"] == "credit"
                    ][base:]
                )
            rows[str(u)] = [words, marks]
        roster = {
            str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()]
            for u in sorted({int(v) for words, _ in rows.values() for v in words})
        }
        entry = [int(mesh.active.sum()), occupied, roster, rows]
        assert saved.setdefault(label, entry) == entry
        print(label, rev, len(rows), flush=True)
    assert len(saved) == 3
    return json.dumps(saved, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive once.")
    raw = acquire()
    out = HERE / "launches.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print("Both traversals", sha256(raw).hexdigest())
