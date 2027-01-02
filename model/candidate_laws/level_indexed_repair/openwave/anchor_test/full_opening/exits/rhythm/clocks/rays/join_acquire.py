"""Switch the local grant rule once, keeping signed pages and endpoint digests."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parents[1] / "acquire.py"))
L = A["LIB"]


def trial(lab, high_first, reverse):
    initial = dict.fromkeys((0, 2, 4, 10), 14400)
    workers = (3, 5, 11)
    bank = L["reserve"](lab, initial | dict.fromkeys(workers, 450))
    before = A["cut"](bank)
    assert bank.a.bea == 11
    base = bank.credit[[0, 11]].copy()
    L["advance_reserved"](bank, initial, limit=0, reverse=reverse)
    last = before.copy()
    held = sha256()
    n = 0
    while n < 4800:
        lane = int(bank.progress[0]) % 2
        L["advance_reserved"](bank, limit=1, reverse=reverse)
        assert not bank.settled
        relative = np.maximum(bank.known[:38] - base, 0).tolist()
        held.update(json.dumps(relative, separators=(",", ":")).encode())
        if lane == 0:
            n += 1
            for v in workers:
                end = int(bank.credit[v] + bank.debit[v])
                slot = list(bank.priority[v]).index(0)
                assert bank.words(v)[last[v] : end].tobytes().count(251 + slot) == 1
                last[v] = end
            if (n <= 2400) == high_first:
                j = n if high_first else n - 2400
                add = 3 * j // 16 - 3 * (j - 1) // 16
                if add:
                    L["advance_reserved"](
                        bank, dict.fromkeys(workers, add), limit=0, reverse=reverse
                    )
    assert not bank.remaining
    return [A["since"](bank, before), held.hexdigest()]


def acquire():
    records = []
    for flip in (False, True):
        lab = L["Settlement"](
            L["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        assert lab.settled and all(lab.stock[:38] == 1)
        panel = []
        for high_first in (False, True):
            result = trial(lab, high_first, False)
            assert result == trial(lab, high_first, True)
            panel.append([high_first, *result])
        records.append([flip, A["since"](lab, [0] * 38), panel])
    return json.dumps(records, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent archive.")
    raw = acquire()
    path = HERE / "join.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print("Both traversals agree.", len(raw), sha256(raw).hexdigest())
