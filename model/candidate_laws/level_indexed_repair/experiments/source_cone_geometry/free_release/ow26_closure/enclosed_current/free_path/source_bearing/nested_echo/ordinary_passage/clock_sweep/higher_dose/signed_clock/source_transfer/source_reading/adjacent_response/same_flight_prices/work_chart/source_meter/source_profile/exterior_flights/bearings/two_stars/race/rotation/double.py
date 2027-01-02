"""Challenge the order, next report and count gaps after two prior releases."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "follow.py"))


def acquire(lead=7):
    import numpy as np

    A = run_path(str(HERE.parent / "acquire.py"))

    controls, pulses = F["menu"]()
    data = {}
    for ordinary, twin in zip(
        A["S"]["sources"](), A["peer_openings"](8, 65), strict=True
    ):
        mesh, rev, label, b, _ = ordinary
        if label != F["LABEL"]:
            continue
        idx, r, name, t = twin
        assert (rev, label) == (r, name)
        copies = [(np.arange(mesh.sink + 1), b), (idx, t)]
        A["compare"](copies)
        result = {}
        used = set()
        prefix = A["fork"](copies, [lead])
        first = A["release"](prefix, lead, rev)
        A["compare"](prefix)
        assert not first.keys() & {"3", "8", "21", "65"}
        for i, h in enumerate(controls):
            start = A["fork"](prefix, [h])
            setup = A["release"](start, h, rev)
            A["compare"](start)
            used.update(int(u) for u in setup)
            shots = {}
            if setup.keys() & {"3", "8", "21", "65"}:
                result[str(h)] = [setup, shots]
                continue
            for u in pulses:
                runs = A["fork"](start, [u])
                w = A["release"](runs, u, rev)
                A["compare"](runs)
                used.update(int(v) for v in w)
                active = runs[1][1]
                assert active.settled and not active.remaining
                n = int(active.credit[65])
                marks = active.front[1, int(b.credit[65]) : n].tolist()
                shots[str(u)] = [w, marks]
            result[str(h)] = [setup, shots]
            if i % 30 == 0:
                print(rev, i, flush=True)
        roster = {
            str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()] for u in used
        }
        data[rev] = [roster, first, result]
    assert data[False] == data[True]
    return json.dumps(data[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive once.")
    raw = acquire()
    out = HERE / "double.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print("Both traversals", sha256(raw).hexdigest())
