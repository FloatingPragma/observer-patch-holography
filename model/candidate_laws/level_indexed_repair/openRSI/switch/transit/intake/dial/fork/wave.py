"""Start at 233, then respond at each participant's own first one or two intakes."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE / "acquire.py"))
A = N["A"]


def wave(base, clear, reverse, count):
    start = clear.credit + clear.debit
    members = [
        int(u) for u in np.flatnonzero(clear.credit - base.credit > (base.stock == 0))
    ]
    assert len(members) == 207 and 233 in members
    triggered = dict.fromkeys(members, 0)
    grants = {233: 3}
    bank = clear
    paid = {}
    while True:
        if grants:
            bank = A["reserve"](bank, grants)
            for u, q in grants.items():
                k = int(bank.credit[u] - clear.credit[u])
                paid.setdefault(str(u), []).append([k, q])
        old = bank.credit.copy()
        A["advance_reserved"](bank, grants, limit=1, reverse=reverse)
        if bank.settled:
            break
        grants = {}
        for v in np.flatnonzero(bank.credit - old):
            u = int(v)
            if u in triggered and triggered[u] < count:
                triggered[u] += 1
                size = int(bank.credit[u] - old[u])
                assert 1 <= size <= 3 and int(bank.stock[u]) == size + 1
                if size < 3:
                    grants[u] = 3 - size
    assert bank.settled and not bank.remaining
    names = np.flatnonzero(bank.credit + bank.debit > start)
    words = {str(u): bank.words(u)[start[u] :].tobytes().hex() for u in names}
    roster = {
        str(u): [
            bank.a.near[u].tolist(),
            bank.priority[u].tolist(),
            int(clear.stock[u]),
            int(clear.hand[u]),
        ]
        for u in names
    }
    return dict(
        words=words,
        roster=roster,
        paid=paid,
        loss=int(bank.stock[base.a.sink] - clear.stock[base.a.sink]),
    )


def check(write):
    records = {}
    trials = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    repeated = set()
    for _, reverse, label, base in N["L"]["OLD"]["S"]["openings"]():
        if label not in N["CASES"].values():
            continue
        arm = next(k for k, v in N["CASES"].items() if v == label)
        for priority in (False, True):
            clear = N["stage"](base, arm, priority, reverse)
            clear.advance(reverse=reverse)
            assert clear.settled and not clear.remaining
            start = base.credit + base.debit
            initial = {
                str(u): clear.words(u)[start[u] :].tobytes().hex()
                for u in np.flatnonzero(clear.credit + clear.debit > start)
            }
            assert initial == trials[f"{arm}/{int(priority)}/plain"]["words"]
            for count in (1, 2):
                item = wave(base, clear, reverse, count)
                key = f"{arm}/{int(priority)}/{count}"
                if reverse:
                    assert item == records[key]
                    repeated.add(key)
                else:
                    records[key] = item
    assert len(records) == 8 and records.keys() == repeated
    data = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "returns.json.gz"
    if write:
        with path.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(path.read_bytes()) == data
    print("Eight post-clearance panels on both service orders.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    check(bool(sys.argv[1:]))
