"""On repeated openings, admit the second unit at a recorded issue."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PAIRS = ((8, 3), (8, 21), (38, 3), (38, 21))
READERS = (3, 8, 19, 21, 36, 38)
# Use the indicated local issue count relative to the cleared opening.
CUTS = {
    "early": (36, 4),
    "inside": (21, 2),
    "later": (23, 1),
    "tie": (65, 1),
    "after": (92, 1),
}


def acquire():
    import numpy as np

    a = run_path(str(HERE.parents[1] / "acquire.py"))
    step = a["step"]
    twins = [a["peer_openings"](h, v) for h, v in PAIRS]
    panels = {}
    for (mesh, rev, label, b, _), *others in zip(
        a["S"]["sources"](), *twins, strict=True
    ):
        copies = [(np.arange(mesh.sink + 1), b)]
        for idx, r, name, active in others:
            assert (rev, label) == (r, name)
            copies.append((idx, active))
        a["compare"](copies)
        start = b.credit + b.debit
        rows = {}
        touched = set()
        menu = ["12", "36"] if label == "4,1,1,0,0" else ["12", "36", "blank", *CUTS]
        for name in menu:
            grants = {"12": [12], "36": [36], "blank": [36]}.get(name, [36, 12])
            runs = a["fork"](copies, grants)
            lead = runs[0][1]
            cut = {}
            if name in CUTS or name == "blank":
                h, n = CUTS["inside" if name == "blank" else name]
                for idx, r in runs:
                    step(r, [int(idx[36])], limit=0)
                    while r.debit[idx[h]] < b.debit[h] + n:
                        assert not r.settled
                        step(r, limit=1, reverse=rev)
                    assert r.debit[idx[h]] == b.debit[h] + n
                a["compare"](runs)
                cut = a["S"]["P"]["suffix"](lead, start)
                for idx, r in runs:
                    step(r, [] if name == "blank" else [int(idx[12])], reverse=rev)
            else:
                a["release"](runs, grants[0], rev)
            a["compare"](runs)
            assert all(r.settled and not r.remaining for _, r in runs)
            words = a["S"]["P"]["suffix"](lead, start)
            touched.update(map(int, words))
            local = {str(h): list(lead.journal(h)) for h in READERS}
            registered = {
                f"{u}/{v}": [list(r.journal(int(idx[h]))) for h in (u, v)]
                for (u, v), (idx, r) in zip(PAIRS, runs[1:], strict=True)
            }
            funds = [
                [
                    u,
                    int(start[u]) + len(cut.get(str(u), "")) // 2
                    if i
                    else int(start[u]),
                ]
                for i, u in enumerate(grants)
            ]
            assert all(lead.funding_log[u, j][-1] == 1 for u, j in funds)
            rows[name] = [cut, words, local, registered, funds]
        roster = {
            str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()] for u in touched
        }
        panel = [roster, rows]
        assert panels.setdefault(label, panel) == panel
        print(label, rev, len(rows), flush=True)
    assert len(panels) == 3
    return json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record saves a new archive.")
    raw = acquire()
    target = HERE / "records.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest())
