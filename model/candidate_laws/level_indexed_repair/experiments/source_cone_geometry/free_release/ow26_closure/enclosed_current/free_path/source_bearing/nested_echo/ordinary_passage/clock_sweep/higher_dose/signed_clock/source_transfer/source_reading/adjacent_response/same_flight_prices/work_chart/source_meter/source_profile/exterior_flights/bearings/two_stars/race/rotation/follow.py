"""One extra cleared payment that avoids all three readers and the reporter."""

from gzip import compress, decompress
import json
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LABEL = "3,3,0,0,0"
BASE = "8a170cc0169558e9b8ac793250f877b07ab849ce2d49ffbf9d254661a43c1534"


def menu():
    data = decompress((HERE / "launches.json.gz").read_bytes())
    assert sha256(data).hexdigest() == BASE
    rows = json.loads(data)[LABEL][-1]
    controls = sorted(
        int(h) for h, (w, _) in rows.items() if not w.keys() & {"3", "8", "21", "65"}
    )
    pulses = sorted(int(h) for h, (_, m) in rows.items() if len(m) >= 2)
    assert len(controls) == 119 and len(pulses) == 33
    return controls, pulses


def acquire():
    import numpy as np

    A = run_path(str(HERE.parent / "acquire.py"))

    controls, pulses = menu()
    data = {}
    for ordinary, twin in zip(
        A["S"]["sources"](), A["peer_openings"](8, 65), strict=True
    ):
        mesh, rev, label, b, _ = ordinary
        if label != LABEL:
            continue
        idx, r, name, t = twin
        assert (rev, label) == (r, name)
        copies = [(np.arange(mesh.sink + 1), b), (idx, t)]
        A["compare"](copies)
        result = {}
        used = set()
        for i, h in enumerate(controls):
            start = A["fork"](copies, [h])
            setup = A["release"](start, h, rev)
            A["compare"](start)
            assert not setup.keys() & {"3", "8", "21", "65"}
            shots = {}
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
        data[rev] = [roster, result]
    assert data[False] == data[True]
    return json.dumps(data[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive once.")
    raw = acquire()
    out = HERE / "follow.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print("Both traversals", sha256(raw).hexdigest())
