"""Run the charged guide only after the original, unassisted flight has finished."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
CORE, WORK, RECORD, WATCH = (P[k] for k in ("CORE", "WORK", "RECORD", "WATCH"))
U = 3046


def acquire():
    entry = RECORD["load"](RECORD["UN"] / "seeds202.json.gz")["1480"]
    opening = WORK["prepare"](202, seed=1480)
    names = [str(2 * h + l) for h in opening.names for l in (0, 1)]
    ids = {name: u for u, name in enumerate(names)}
    sites = np.flatnonzero(opening.active).tolist()
    bank = WORK["Settlement"](opening)
    bank.advance(limit=entry["firstCut"])
    for t in entry["lastWalk"][:253]:
        u, v = ids[t[0]], ids[t[1]]
        old = int(bank.debit[u])
        while int(bank.debit[u]) == old:
            bank.advance(limit=1)
        assert [names[u], names[v], int(bank.words(u)[-1]), int(bank.words(v)[-1]),
                int(bank.debit[u]), int(bank.credit[v])] == t
    assert bank.credit[U] == 808 and np.flatnonzero(bank.stock[:-1] > 1).tolist() == [U]
    expect = defaultdict(bytearray)
    for u, v, out, inc, debit, credit in entry["lastWalk"][253:]:
        expect[ids[u]].append(out)
        if v is not None:
            expect[ids[v]].append(inc)
    output = {}
    for source in (3225, 3048):
        for free in (False, True):
            child = CORE.reserve(bank, {source: 512, 2388: 512, U: 1})
            if not free:
                child.stock[U] -= 1
                child.stock[-1] += 1
            stages = []
            for pulse in range(5):
                old = child.debit + child.credit
                saved_sink = int(child.stock[-1])
                old_sent = child.sent[sites].copy()
                grants = Counter({source: 128, 2388: 128}) if pulse else Counter()
                CORE.advance_reserved(child, grants)
                assert child.settled and np.all(child.stock[sites] == 1)
                deposit = int(child.stock[-1]) - saved_sink
                assert deposit == grants.total() + int(not pulse and free)
                if not pulse:
                    for u in sites:
                        assert child.words(u)[old[u]:].tobytes() == (
                            bytes(expect[u]) if free else b"")
                receipts = {u: child.words(u)[old[u]:].tobytes().hex() for u in WATCH}
                changes = child.sent[sites] - old_sent
                assert changes.min() >= 0 and changes.max() < 2**32
                stages.append(dict(sink=deposit, local=receipts, paid=changes.astype("<u4").tobytes().hex()))
            output[f"{source}/{int(free)}"] = stages
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("The natural flight, dark gates and four later matched funding pulses reproduce.")
