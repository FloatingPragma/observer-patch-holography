"""Buy a full turn a payment at a time on four copies. Never alter the main stream."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys
import json
import ctypes
import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "acquire.py"))
D, A, IDS = (R[k] for k in ("D", "A", "IDS"))
M = R["K"]["S"]["M"]
OUT = HERE / "sales.json.gz"


def sale(bank, idx, u):
    ids = {v: int(idx[v]) for v in IDS}
    buyer = ids[u]
    b = M["clone"](bank, ids, space=16, roster=IDS)
    b.front = np.pad(b.front, ((0, 0), (0, 16)))
    lab = M["Lab"](b, ids)
    before = b.debit + b.credit
    ask = np.array([buyer], dtype=np.int32)
    prices = []
    for _ in range(3):
        rc = lab.engine.mounted(
            ctypes.byref(lab.view),
            b.a.sink,
            b.a.bea,
            b.front.shape[1],
            ask.ctypes.data,
            1,
        )
        assert rc in (0, 8)
        prices.append(int(rc == 8))
        if rc:
            lab.funds(u, 1)
            lab.command([buyer])
    assert np.array_equal(b.hand, bank.hand) and b.stock[buyer] == 1
    return [int(before[buyer]), prices, lab.pages(before)]


def paid(args, rev):
    bills = []

    def measure(r, idx, pair, first, i, amount, at, end, reverse):
        _, _, relay, _, _, p = D["outside"](pair)
        # Stop immediately after the sponsor pays. Check the cut by its local receipt.
        v = int(idx[relay])
        incoming = 3 + list(r.a.priority[v]).index(idx[p])
        due = {i: amount}
        for k in range(121, 125):
            stop = 2 * k - int(first == p)
            assert stop > at
            if due:
                A["FUND"](r, due, limit=stop - at, reverse=reverse)
            else:
                r.advance(limit=stop - at, reverse=reverse)
            due = {}
            at = stop
            w = r.words(v).tolist()
            assert w.count(incoming) == k and w[-1] >= 3
            bills.append(sale(r, idx, relay))
        r.advance(limit=end - at, reverse=reverse)

    return [*R["run"](*args, rev, meter=measure), bills]


def panel():
    for pr, pair, h, first in D["singles"]():
        b, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
        for u in pair:
            for m in (70, 72, 74, 76):
                args = b, idx, h, pair, first, u, 5, m
                row = paid(args, False)
                assert paid(args, True) == row
                yield [pr, pair, h, first, u, 5, m, *row]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = list(panel())
    assert len(rows) == 160
    content = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(content).hexdigest(), rows[0][-1], flush=True)
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(content, mtime=0))
    assert content == decompress(OUT.read_bytes())
