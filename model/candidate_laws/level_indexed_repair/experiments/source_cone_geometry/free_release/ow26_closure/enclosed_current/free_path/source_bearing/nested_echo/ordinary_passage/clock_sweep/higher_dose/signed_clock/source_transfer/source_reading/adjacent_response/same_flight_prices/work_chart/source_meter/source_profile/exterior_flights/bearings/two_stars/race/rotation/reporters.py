"""Read the six foreign reports separately at each of the three observers."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
REPORTERS = (0, 8, 36, 38, 42, 92)
READERS = (21, 65, 3)
PAIRS = tuple((u, v) for v in READERS for u in REPORTERS)


def acquire():
    import numpy as np

    A = run_path(str(HERE.parent / "acquire.py"))
    pulses = run_path(str(HERE / "follow.py"))["menu"]()[1]
    twins = [A["peer_openings"](u, v) for u, v in PAIRS]
    data = {}
    for ordinary, *registered in zip(A["S"]["sources"](), *twins, strict=True):
        mesh, rev, label, b, _ = ordinary
        if label == "4,1,1,0,0":
            continue
        copies = [(np.arange(mesh.sink + 1), b)]
        for idx, r, key, t in registered:
            assert (rev, label) == (r, key)
            copies.append((idx, t))
        A["compare"](copies)
        result = {}
        for prep in [(), (7,), (7, 7)] if label == "3,3,0,0,0" else [()]:
            start = copies
            for donor in prep:
                start = A["fork"](start, [donor])
                words = A["release"](start, donor, rev)
                A["compare"](start)
            if prep and words.keys() & {"3", "8", "21", "65"}:
                continue
            ref = start[0][1]
            base = [int(ref.credit[u]) for u in REPORTERS]
            for u in pulses if not prep else (8, 38, 42):
                runs = A["fork"](start, [u])
                w = A["release"](runs, u, rev)
                A["compare"](runs)
                reports = []
                for (s, h), (idx, active) in zip(PAIRS, runs[1:], strict=True):
                    assert active.settled and not active.remaining
                    assert int(idx[s]) == 0 and int(idx[h]) == h
                    k = int(ref.credit[h])
                    n = int(active.credit[h])
                    marks = active.front[1, k:n].tolist()
                    assert (
                        marks
                        == [
                            e["latestForeignCredit"]
                            for e in active.journal(h)
                            if e["kind"] == "credit"
                        ][k:]
                    )
                    reports.append(marks)
                result[",".join(map(str, (*prep, u)))] = [base, w, reports]
        assert data.setdefault(label, result) == result
        print(label, rev, len(result), flush=True)
    assert len(data) == 2
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive once.")
    raw = acquire()
    path = HERE / "reporters.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("Both traversals", sha256(raw).hexdigest())
