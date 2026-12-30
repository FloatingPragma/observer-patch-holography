"""Let the same 1940 source fill either initially vacant trap and buy W's restored job."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "capture.py"))
A, N, X, B, M, W, K, P = (SOURCE[k] for k in ("A", "N", "X", "B", "M", "W", "K", "PILOT"))
LAB, travel, capacity, assay = (SOURCE[k] for k in ("LAB", "travel", "capacity", "assay"))


def study(width, sense, source):
    captures, starts, origins, original = {}, {}, {}, {}
    for name, dest in (("X", X), ("N", N)):
        old, ids, receipt = SOURCE["mounted"](width, sense, source, dest)
        stocks = old.opening_stock.copy()
        stocks[ids[N]] = 0
        cold = LAB["SP"]["Settlement"](replace(old.a, stock=stocks)).advance()
        assert not LAB["book"](cold)
        bank, science = travel(cold, ids, [receipt["start"]])
        assert science == LAB["book"](old) and bank.settled
        assert bank.stock[ids[dest]] == 1 and bank.stock[ids[X if name == "N" else N]] == 0
        captures[name], starts[name], origins[name], original[name] = bank, cold, receipt, old

    # The science preparations differ only in A's initial cyclic door.
    assert np.array_equal(starts["X"].stock, starts["N"].stock)
    assert list(np.flatnonzero(starts["X"].hand != starts["N"].hand)) == [ids[A]]
    aligned = {}
    lead = {}
    for name, h in (("N", A), ("X", N)):
        aligned[name], lead[name] = travel(captures[name], ids, [h])
    ideal = original["X"]
    assert capacity(aligned["X"]) == capacity(aligned["N"]) == capacity(ideal)
    exposure = {}

    def changed(bank, u, n):
        # A physically distinct prepared opening, with the acquired ready doors.
        stocks = bank.stock.copy()
        stocks[ids[u]] = n
        fresh = LAB["SP"]["Settlement"](replace(bank.a, stock=stocks, hand=bank.hand.copy())).advance()
        assert fresh.settled and not LAB["book"](fresh)
        return fresh

    # A common blank, one direct deposit at either site, and a direct pair
    # start on the calibrated bench's same doors, prior to the assay.
    blank = changed(changed(ideal, X, 0), N, 0)
    controls = {"blank": ([], [X, N]), "localN": ([N], [X]),
                "localX": ([X], [N]), "both": ([X, N], [])}
    ready = {}
    for name, (before, extra) in controls.items():
        b, setup = travel(blank, ids, before)
        assert not setup
        ready[name], checkout = travel(b, ids, extra)
        assert not checkout
    ready.update(aligned)
    full = None
    for name, b in ready.items():
        assert np.array_equal(b.stock, ideal.stock) and np.array_equal(b.hand, ideal.hand)
        end, sales = assay(b, ids, 1, 1, True)
        assert end.settled and end.stock[-1] == 0
        if full is None:
            full = capacity(end)
        assert capacity(end) == full
        exposure[name] = sales
    canonical, sales = assay(ideal, ids, 1, 1, True)
    assert canonical.settled and capacity(canonical) == full and exposure["N"] == sales

    # Ask N itself to fund the old M→W job. Keep A and X out of this
    # purchase. The matched blank differs from the catch only at N.
    ncatch = captures["N"]
    nblank = changed(ncatch, N, 0)
    direct, deposit = travel(nblank, ids, [N])
    assert not deposit
    separate, nend = {}, None
    for name, b, bid in (("capture", ncatch, 1), ("vacant", nblank, 2),
                          ("direct", direct, 1), ("sourceOff", starts["N"], 2)):
        separate[name] = {}
        for trial in (bid - 1, bid):
            trials = [[N] * trial, [P], [M], [K], [B, M]]
            bank = b
            tickets = []
            for funds in trials:
                bank, book = travel(bank, ids, funds)
                tickets.append(book)
            assert bank.settled and not bank.stock[-1]
            separate[name][str(trial)] = tickets
            if trial == bid and name != "sourceOff":
                if nend is None:
                    nend = capacity(bank)
                assert capacity(bank) == nend

    # Retain local rosters and openings so an archive-only reader can match
    # payers and independently integrate every funded stage through its end.
    seen = {A, N, X, B, M, W, K, P}
    for rows in [*exposure.values(), *(r for arm in separate.values() for r in arm.values())]:
        for book in rows:
            seen.update(book)
    def opening(bank):
        return {u: [int(bank.stock[ids[u]]), int(bank.hand[ids[u]])] for u in seen}
    roster = {u: [LAB["peers"](u), [2*bank.a.names[int(i)//2] + int(i)%2
                                     for i in bank.a.priority[ids[u]] if i >= 0]] for u in seen}
    return dict(origin=origins, lead=lead, roster=roster, matchedOpening=opening(blank),
                neutralOpening=opening(nblank), sourceOffOpening=opening(starts["N"]),
                lanes={u: int(b.progress[0]) % 2 for u, b in (
                    ("joined", blank), ("capture", ncatch), ("vacant", nblank),
                    ("direct", direct), ("sourceOff", starts["N"]))},
                setup=controls, joint=exposure, atN=separate)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for sense in (-1, 1):
        for source in ("flight", "last"):
            row = study(3, sense, source)
            assert row == study(4, sense, source)
            data[f"{sense}/{source}"] = row
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Both free captures, their common restored bill and N's own funded task agree on two collars.")
