"""Pay two facing pairs before allowing the detector to choose any of its five tests."""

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


def gate(b, ids, cells, sense):
    app = LAB["Lab"](b, ids)
    for j in (0, 2):
        app.funds(cells[j]["u"], 2)
    b.progress[1] = 0
    assert (
        app.engine.advance(
            ctypes.byref(app.view),
            b.a.sink,
            b.a.bea,
            b.front.shape[1],
            sense < 0,
            -1,
        )
        == 0
    )
    assert b.settled and b.stock[-1] == 24


def run(width, sense):
    a, ids, cells, chart, _, root = P["L"]["layout"](width, sense)
    quiet = A["Settlement"](a).advance()
    assert quiet.settled and not quiet.credit.any()
    names = {i: u for u, i in ids.items()}
    extra, records, prefixes = {}, {}, {}
    for name, config, flip in Q["programs"]():
        if flip or int(name[0]) not in (1, 2, 5, 6, 7):
            continue
        b = P["prepare"](quiet, ids, cells, config, 0)
        assert b.stock[:-1].max() <= 1 and not b.credit[ids[root]]
        gate(b, ids, cells, sense)
        assert b.credit[ids[root]] == 2 and b.debit[ids[root]] == 1
        prefixes[name[:2]] = b.words(ids[root]).tobytes().hex()
        for setting in (0, 1, 2, 4, 7):
            shot = P["release"](b, ids, cells, Q["bits"](setting), sense)
            assert shot.credit[ids[root]] == 3 and shot.debit[ids[root]] == 2
            words = {}
            for i in np.flatnonzero(shot.credit + shot.debit):
                u = names[i]
                assert (u ^ int(i)) % 2 == 0 and i not in (0, a.bea)
                if str(u) not in chart:
                    assert a.stock[i] == a.mask[i] == a.hand[i] == 0
                    extra[str(u)] = [
                        [A["physical"](a, int(j)) for j in side[i]]
                        for side in (a.near, a.priority)
                    ]
                words[str(u)] = shot.words(i).tobytes().hex()
            records[name[:2] + str(setting)] = words
    print(width, sense, root, len(records), "trials", flush=True)
    return dict(mount=[width, sense], extra=extra, prefixes=prefixes, records=records)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    data = [run(*m) for m in A["MOUNTS"]]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(archive.read_bytes()) == raw
    print(sha256(raw).hexdigest())
