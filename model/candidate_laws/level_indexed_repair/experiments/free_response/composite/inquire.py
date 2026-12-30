"""One funded question triggered by two positive first receipts."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE / "capture.py"))
design, native, whole = (lab[key] for key in ("design", "native", "whole"))
PAIRS = ((32674364, 32674364), (32674360, 32674364), (32674364, 32674367))


def trial(cold, ids, names, donors, roster, timing):
    w = ids[names[32674362]]
    v, q = (ids[names[i]] for i in (32674355, 32676940))
    grants = [ids[names[u]] for u in donors]
    bank = whole.reserve(cold, grants + [w])
    whole.advance_reserved(bank, grants, limit=0)
    if timing == "late":
        whole.advance_reserved(bank)
        assert bank.settled
    elif timing == "ask":
        while not (bank.words(v).size and bank.words(q).size):
            assert not bank.settled
            whole.advance_reserved(bank, limit=1)
        for i, payer in ((v, 32674364), (q, 32674355)):
            word = int(bank.words(i)[0])
            assert 3 <= word < 6 and bank.priority[i, word - 3] == ids[names[payer]]
    versions = bank.credit + bank.debit
    whole.advance_reserved(bank, [w])
    assert bank.settled
    reverse = {i: u for u, i in ids.items()}
    books = {}
    for i in map(int, np.flatnonzero(bank.credit + bank.debit)):
        u = reverse[i]
        doors = whole.chart(u)
        payers = tuple(reverse[int(j)] for j in bank.priority[i] if j >= 0)
        assert roster.setdefault(u, (doors, payers)) == (doors, payers)
        books[str(u)] = [int(versions[i]), bank.words(i).tobytes().hex()]
    return books


def run(width):
    data = {}
    rosters = [{}, {}]
    for priority, roster in enumerate(rosters):
        mesh, ids, _ = native["assemble"](width, priority, False)
        for key, names, edges in design["mounts"]():
            stock = np.zeros_like(mesh.stock)
            hand = np.zeros_like(mesh.hand)
            for u, v in edges.items():
                stock[ids[u]] = 1
                hand[ids[u]] = whole.chart(u).index(v)
            cold = whole.Settlement(replace(mesh, stock=stock, hand=hand,
                                            mask=np.zeros_like(mesh.mask), sources=[])).advance()
            data[f"{key}/{priority}"] = [
                {timing: trial(cold, ids, names, pair, roster, timing)
                 for timing in ("ask", "late", "early")}
                for pair in PAIRS
            ]
    return dict(data=data, rosters=rosters)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    path = HERE / "inquiry.json.gz"
    data = run(4)
    assert len(data["data"]) == 24 and data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("216 funded questions reproduced at both widths")
