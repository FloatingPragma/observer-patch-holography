"""A second payer can change the next receipt without changing either prefix."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


def check(race):
    a = run_path(str(race / "acquire.py"))
    step = a["step"]
    saved = {}
    for ordinary, peer in zip(
        a["S"]["sources"](), a["peer_openings"](18, 7), strict=True
    ):
        mesh, rev, label, bank, _ = ordinary
        idx, reverse, key, twin = peer
        assert (reverse, key) == (rev, label)
        runs = a["fork"]([(np.arange(mesh.sink + 1), bank), (idx, twin)], (7, 20) * 7)
        for u in (7, 20) * 7:
            a["release"](runs, u, rev)
        a["compare"](runs)
        b = runs[0][1]
        # Determine which ports are ready from the previous issues.
        for h, door in ((7, 2), (18, 0), (16, 2)):
            assert (
                next(int(op) for op in reversed(b.words(h)) if op < 3) + 1
            ) % 3 == door
        k, n = int(b.credit[7]), int(b.credit[18]) + 1
        cut = b.credit + b.debit
        prior = {}
        results = []
        shared = a["fork"](runs, (7,))
        for m, r in shared:
            step(r, [int(m[7])], limit=0)
            while r.credit[m[18]] < n:
                assert not r.settled
                step(r, limit=1, reverse=rev)
            assert r.credit[m[7]] == k
        a["compare"](shared)
        registered = shared[1][1]
        for h in (7, 18):
            prior[h] = list(registered.journal(int(idx[h])))
        assert prior[18][-1]["latestForeignCredit"] == k
        pool = (16, 0, 0, 0)
        for extra, size in enumerate((0, 1, 4)):
            grants = pool[:size]
            arms = a["fork"](shared, pool)
            p, registered = arms[0][1], arms[1][1]
            for m, r in arms:
                step(r, [int(m[h]) for h in grants], limit=1, reverse=rev)
            a["compare"](arms)
            for h in (7, 18):
                assert (
                    list(registered.journal(int(idx[h])))[: len(prior[h])] == prior[h]
                )
            prefix = {h: p.words(h)[cut[h] :].tolist() for h in (7, 18, 16)}
            assert prefix == {
                7: [2] + [3, 4][2 - extra :] + [5],
                18: [3, 0],
                16: [2] if extra else [],
            }
            assert p.credit[7] == k + 1 + extra
            ends = {
                h: list(registered.journal(int(idx[h])))[len(prior[h]) :]
                for h in (7, 18)
            }
            marks = [e["latestForeignCredit"] for e in ends[7]]
            assert marks == registered.front[1, k : k + 1 + extra].tolist()
            assert marks == [70] * extra + [73] and (k, n) == (112, 73)
            for m, r in arms:
                step(r, [int(m[h]) for h in pool[size:]], reverse=rev)
                assert r.settled and not r.remaining
            a["compare"](arms)
            results.append((grants, prefix, ends))
        assert saved.setdefault(label, (prior, results)) == (prior, results)
        print(label, rev, "reply at 113, 114, 115", flush=True)
    assert len(saved) == 3
    return json.dumps(saved, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    here = Path(__file__).resolve().parent
    raw = check(here.parent)
    path = here / "competing.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("Both traversals", sha256(raw).hexdigest())
