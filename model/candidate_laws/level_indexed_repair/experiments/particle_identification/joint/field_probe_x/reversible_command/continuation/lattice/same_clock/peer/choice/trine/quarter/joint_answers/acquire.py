"""Two settled releases with a grant selected by the junction's own first receipt."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
A, Q, LAB = P["A"], P["Q"], P["LAB"]


def settle(b, ids, targets, reverse):
    lab = LAB["Lab"](b, ids)
    for v in targets:
        lab.funds(v, 2)
    b.progress[1] = 0
    assert (
        lab.engine.advance(
            ctypes.byref(lab.view), b.a.sink, b.a.bea, b.front.shape[1], reverse, -1
        )
        == 0
    )
    assert b.settled and b.stock[-1] == 24
    assert b.credit.sum() == b.debit.sum()


def page(b, j, physical):
    stamp = int(b.page[j, 0])
    if not stamp:
        return None
    credit, author = divmod(stamp, 1 << 32)
    return [physical[author - 1], credit]


def snapshot(b, sites):
    assert set(np.flatnonzero(b.credit + b.debit)).issubset(sites.values())
    return {u: b.words(i).tobytes().hex() for u, i in sites.items()}


def acquire(width, sense):
    a, ids, cells, chart, _, root = P["L"]["layout"](width, sense)
    quiet = A["Settlement"](a).advance()
    assert quiet.settled and not quiet.credit.any()
    sites = {u: ids[int(u)] for u in chart}
    j = ids[root]
    physical = {i: u for u, i in ids.items()}
    trials = {}
    for name, config, flip in Q["programs"]():
        if flip:
            continue
        for reverse in (False, True):
            b = P["prepare"](quiet, ids, cells, config, flip)
            assert b.credit[j] == 0
            settle(b, ids, [cells[k]["u"] for k in (0, 1)], reverse)
            assert b.credit[j] == 2 and b.debit[j] == 1
            before = snapshot(b, sites)
            first = int(b.words(j)[0])
            assert first % 8 in (3, 4, 5) and first // 8 in (3, 5, 7)
            original = page(b, j, physical)
            # Only the junction's own sealed original, never a forwarded copy.
            last = "u" if original == [root, 1] else "v"
            assert (last == "u") == (first // 8 == 3)
            settle(b, ids, [cells[2][last]], reverse)
            assert b.credit[j] == 3 and b.debit[j] == 2
            record = dict(
                before=before,
                page=original,
                last=last,
                after=snapshot(b, sites),
                final_page=page(b, j, physical),
            )
            assert trials.setdefault(name[:2], record) == record
    print(width, sense, root, len(trials), flush=True)
    return dict(mount=[width, sense], trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for first acquisition.")
    raw = json.dumps(
        [acquire(*m) for m in A["MOUNTS"]], sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
