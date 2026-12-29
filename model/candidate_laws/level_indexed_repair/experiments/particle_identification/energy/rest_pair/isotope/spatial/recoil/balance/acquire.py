"""Challenge three catchers on copies of the actual single and serial Level 202 captures."""

from dataclasses import replace
from itertools import combinations
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
WHOLE = PARENT["whole"]


def acquire():
    ring, support, hands = PARENT["fixture"](2000)
    traps = [ring["ports"][k]["trap"] for k in (0, 2, 4)]
    donors = [ring["ports"][k]["donors"][0] for k in (0, 2, 4)]
    peers = {v for u in traps for v in WHOLE.chart(u)}
    mesh = WHOLE.native_map(support | peers)

    def loc(u):
        return 2 * mesh.names.index(u // 2) + u % 2

    def snap(bank):
        return (bank.debit.copy(), bank.credit.copy())

    def pages(bank, before):
        debit, credit = before
        changed = np.flatnonzero(bank.credit + bank.debit != credit + debit)
        return {
            str(2 * mesh.names[int(i) // 2] + int(i) % 2): [
                int(debit[i]),
                int(credit[i]),
                bank.words(i)[int(debit[i] + credit[i]) :].tobytes().hex(),
            ]
            for i in changed
        }

    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    for u, k in hands.items():
        hand[loc(u)] = k
    stock[[loc(u) for u in traps]] = 0
    cold = WHOLE.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    schedules = {"dark": []}
    schedules.update({f"solo-{i}": [(i,)] for i in range(3)})
    for i, j in combinations(range(3), 2):
        schedules[f"serial-{i}{j}"] = [(i,), (j,)]
        schedules[f"joint-{i}{j}"] = [(i, j)]
    rows = {}
    for name, groups in schedules.items():
        grants = [loc(donors[i]) for group in groups for i in group]
        b = WHOLE.reserve(cold, grants + [loc(u) for u in traps])
        stages = []
        for group in groups:
            start = snap(b)
            WHOLE.advance_reserved(b, [loc(donors[i]) for i in group])
            assert b.settled and b.stock[b.a.sink] == 0
            stages.append(pages(b, start))
        start = snap(b)
        WHOLE.advance_reserved(b, [loc(u) for u in traps], limit=0)
        # The traps are all on the even lane. Read their local first opportunity
        # and its counterparty receipts, before any of those payees can issue.
        assert all(loc(u) % 2 == 0 for u in traps)
        b.advance(limit=1 + int(b.progress[0] % 2))
        rows[name] = dict(stages=stages, challenge=pages(b, start))
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced ten enrollments and three simultaneous one-grant catcher probes on each."
    )
