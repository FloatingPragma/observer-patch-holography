"""Native two-contact tests without cutting any contact or muting a source label."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE / "acquire.py"))
LAB = SOURCE["LAB"]


def record(a, s, b, c, away):
    hand = a.hand.copy()
    hand[b] = a.near[b].tolist().index(c)
    hand[c] = (a.near[c].tolist().index(b) + away) % 3
    q, swap = SOURCE["SWAP"](replace(a, hand=hand), s, b)
    assert all(a.address(x) == q.address(swap[x]) for x in (s, b, c))
    settle = LAB["Settlement"]
    run = settle(q).advance()
    twin = settle(q).advance(reverse=True)
    assert run.settled and twin.settled
    assert np.array_equal(run.tape, twin.tape) and np.array_equal(run.front, twin.front)

    def book(u):
        x = swap[u]
        tape = run.words(x)
        n = int(np.count_nonzero((tape & 7) >= 3))
        return [tape.tobytes().hex(), np.diff(run.front[int(x % 2), :n], prepend=0).tolist()]

    return dict(s=book(s), b=book(b), c=run.words(swap[c]).tobytes().hex(),
                events=len(run.tape), digest=sha256(run.tape).hexdigest())


def scans(seed):
    for level in (1, 2, 3, 202):
        for rev in ((0, 1) if seed == 1477 else (0,)):
            for s in (0, 1):
                for stock in ((1, 4) if seed == 1477 else (4,)):
                    a = LAB["prepare"](level, seed=seed, stock=stock,
                                              reverse_priority=rev)
                    if stock == 1:
                        a.stock[s] += 9
                    ring = {int(c) for b in a.near[s] for c in a.near[b] if c != s}
                    assert len(ring) == 6 and a.sink not in ring
                    for b in map(int, a.near[s]):
                        for c in map(int, a.near[b]):
                            if c == s:
                                continue
                            homes = [s, b, c]
                            yield dict(key=[level, rev, stock, s, b, c],
                                       address=[a.address(i) for i in homes],
                                       doors=a.near[homes].tolist(),
                                       peers=a.priority[homes].tolist(),
                                       runs=[record(a, s, b, c, j) for j in (0, 1)])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive once.")
    for seed, name in [(1477, "returns"), (74831, "transfer")]:
        raw = json.dumps(list(scans(seed)), separators=(",", ":")).encode()
        file = HERE / (name + ".json.gz")
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(file.read_bytes()) == raw
        print(name, sha256(raw).hexdigest())
