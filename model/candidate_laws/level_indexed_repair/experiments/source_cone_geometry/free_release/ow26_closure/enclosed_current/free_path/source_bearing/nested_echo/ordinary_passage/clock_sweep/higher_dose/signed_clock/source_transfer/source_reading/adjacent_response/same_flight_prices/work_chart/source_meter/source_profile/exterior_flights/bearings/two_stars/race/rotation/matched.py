"""Read each observer's own three credits with and without registration of 8."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PLAN = "9b4ada35ab3455d25e9645d7532a50230919d69535aaed0d499645d06b508c4b"
S = run_path(str(HERE / "shared.py"))


def acquire():
    import numpy as np

    A = run_path(str(HERE.parent / "acquire.py"))
    F = run_path(str(HERE / "follow.py"))
    quiet = {str(h) for h in (*S["READERS"], 8)}
    pulses = F["menu"]()[1]
    twins = [A["peer_openings"](8, h) for h in S["READERS"]]
    data = {}
    for ordinary, *others in zip(A["S"]["sources"](), *twins, strict=True):
        mesh, rev, label, b, _ = ordinary
        if label != F["LABEL"]:
            continue
        copies = [(np.arange(mesh.sink + 1), b)]
        for idx, r, name, t in others:
            assert (rev, label) == (r, name)
            copies.append((idx, t))
        A["compare"](copies)
        cases = {}
        used = set()
        for setup in ((), (166,), *S["SETUPS"]):
            start = copies
            steps = []
            for grant in setup:
                start = A["fork"](start, [grant])
                step = A["release"](start, grant, rev)
                A["compare"](start)
                used.update(map(int, step))
                steps.append(step)
            shots = {}
            cases[",".join(map(str, setup))] = [steps, shots]
            if any(quiet & w.keys() for w in steps):
                continue
            menu = (
                pulses
                if setup in S["SETUPS"]
                else ((10, 12, 36, 92) if not setup else (92,))
            )
            for u in menu:
                runs = A["fork"](start, [u])
                w = A["release"](runs, u, rev)
                A["compare"](runs)
                used.update(map(int, w))
                readings = {}
                for h, (idx, active) in zip(S["READERS"], runs[1:], strict=True):
                    assert idx[h] == h and active.settled and not active.remaining
                    full = list(active.journal(h))
                    k = int(b.credit[h])
                    marks = [
                        e["latestForeignCredit"] for e in full if e["kind"] == "credit"
                    ][k:]
                    readings[str(h)] = [marks, full if setup not in S["SETUPS"] else []]
                shots[str(u)] = [w, readings]
        roster = {
            str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()] for u in used
        }
        data[rev] = [roster, cases]
        print(rev, {k: len(s) for k, (_, s) in cases.items()}, flush=True)
    assert data[False] == data[True]
    return json.dumps(data[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive once.")
    assert sha256((HERE / "shared.py").read_bytes()).hexdigest() == PLAN
    raw = acquire()
    path = HERE / "matched.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
