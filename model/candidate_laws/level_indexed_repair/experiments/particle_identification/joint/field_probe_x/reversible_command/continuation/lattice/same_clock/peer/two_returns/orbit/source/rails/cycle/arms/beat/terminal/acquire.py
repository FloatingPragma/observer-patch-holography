"""Change only the date reader. Test each terminal separately on stopped copies."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "locate/acquire.py"))
A = BASE["A"]
M = run_path(str(HERE.parents[1] / "purchase/acquire.py"))["M"]


def price(bank, ids, enabled):
    workers = dict(enumerate(ids))
    cp = M["clone"](bank, workers, space=1100, roster=workers)
    cp.front = np.pad(cp.front, ((0, 0), (0, 1100)))
    lab = M["Lab"](cp, workers)
    before = cp.credit + cp.debit
    # Neither buyer nor either opposite arm can issue. No new grants.
    live = [ids[x] for x in [6, 7, 8, *enabled]]
    while any(cp.stock[u] > 1 for u in live):
        for u in live:
            if cp.stock[u] > 1:
                lab.command([u])
    payment = lab.pages(before)
    before = cp.credit + cp.debit
    h = ids[1]
    owned = int(cp.stock[h]) - 1
    fresh = 1026 - owned
    assert 0 < owned < 1026
    lab.command([h] * owned + [-h - 1, 1, h] * fresh)
    assert cp.stock[h] == 1 and cp.hand[h] == bank.hand[h]
    return [payment, fresh], lab.pages(before)


def trial(row, reverse):
    app = BASE["opening"](row)
    ids = row["ids"]
    p, h = ids[:2]
    result = {}
    for target in (7, 9):
        a = replace(app, bea=ids[target])
        b = A["Settlement"](a)
        if target == 7:
            tests = []
            jobs = None
            for j in range(169, 337):
                # End of H's intake of P payment j. The limit is a simulation aid.
                b.advance(limit=(2 * j - 1 if j == 169 else 2), reverse=reverse)
                assert b.debit[h] == 3 * (j - 1) and b.debit[p] == 3 * j
                slot = 3 + a.priority[h].tolist().index(p)
                assert b.words(h).tolist().count(slot) == j
                bill = []
                for enabled in ((), (10,), (9,), (9, 10)):
                    test, word = price(b, ids, enabled)
                    if jobs is None:
                        jobs = word
                    assert jobs == word
                    bill.append(test)
                tests.append(bill)
            result.update(tests=tests, jobs=jobs)
        b.advance(reverse=reverse)
        assert b.settled and b.stock[a.sink] == 2048
        assert row["words"] == [b.words(u).tobytes().hex() for u in ids]
        result[str(target)] = [
            b.front[i, : b.credit[u]].tolist() for i, u in enumerate((p, ids[target]))
        ]
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions. --record creates a missing archive.")
    raw = decompress((HERE.parent / "free.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(HERE.parent / "check.py"))["HASH"]
    rows = []
    for row in json.loads(raw):
        panel = trial(row, False)
        assert trial(row, True) == panel
        rows.append(panel)
        print(len(rows), row["level"], row["side"], row["extension"], flush=True)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "terminal.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
