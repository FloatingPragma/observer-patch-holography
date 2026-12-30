"""Ask an unused receiver what X sent on one ordinary transfer after optical capture."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ASSAY = run_path(str(HERE.parent / "acquire.py"))
FORK = ASSAY["NATIVE"]["fork"]
X, L, W, JOB = ASSAY["X"], 32676876, 32674310, 32674305
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)


def survey(bank, ids, names, sites):
    out = {}
    for u in sites:
        i = ids[u]
        book = {}
        for pair, stamp in zip(PAIRS, bank.page[i], strict=True):
            if stamp:
                credit, writer = divmod(int(stamp), 1 << 32)
                book[str(pair)] = [names[writer - 1], credit]
        out[str(u)] = dict(mask=int(bank.mask[i]), credit=int(bank.credit[i]),
                           debit=int(bank.debit[i]), stock=int(bank.stock[i]),
                           hand=int(bank.hand[i]), pages=book)
    return out


def vacant(mesh, ids):
    stock = mesh.stock.copy()
    assert stock[ids[L]] == 1
    stock[ids[L]] = 0
    return replace(mesh, stock=stock)


def capture(width, sense, source):
    bank, ids, names = ASSAY["caught"](width, sense, source, 3, 12)
    head = ASSAY["delta"](bank, np.zeros_like(bank.credit), names)
    ink = {str(names[int(i)]): int(bank.a.mask[i]) for i in np.flatnonzero(bank.a.mask)}
    readers = (1943, 32677792, 32677819, X, L, W, JOB, 32676891)
    caught = survey(bank, ids, names, readers)
    stages = ASSAY["meter"](bank, ids, names, (1, 1))
    old = ASSAY["reference_books"]()[f"{sense}/{source}"]["rows"]["3/12"]
    assert stages == old["work"]
    paid = survey(bank, ids, names, readers)

    empty, ids, names = ASSAY["caught"](width, sense, source, 3, 12, instrument=vacant)
    assert ASSAY["delta"](empty, np.zeros_like(empty.credit), names) == head
    before = survey(empty, ids, names, (X, L))
    assert before[str(L)]["credit"] == before[str(L)]["debit"] == 0
    arms = {}
    for arm, funding in (("release", [X]), ("local", [L]), ("noTrigger", [])):
        b = FORK(empty)
        mark = b.credit + b.debit
        ASSAY["service"](b, ids, funding)
        new = ASSAY["delta"](b, mark, names)
        assert int(b.stock[b.a.sink]) == 0
        if arm == "release":
            assert set(new) == {str(X), str(L)} and all(len(bytes.fromhex(v)) == 1 for v in new.values())
        else:
            assert new == {}
        arms[arm] = dict(words=new, end=survey(b, ids, names, (X, L)))
    return dict(ink=ink, head=head, caught=caught, paid=paid, before=before, arms=arms)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    rows = {}
    for sense in (-1, 1):
        for source in (1, 13, 14):
            small = capture(3, sense, source)
            assert capture(4, sense, source) == small
            rows[f"{sense}/{source}"] = small
            print(f"Widths 3 and 4 agree, turn {sense}, source {source}.", flush=True)
    raw = json.dumps(rows, separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
