"""Acquire timing, grant purchases and separate one-redemption copies at Y."""

from ctypes import byref
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "routes.py"))
COURSE = run_path(str(HERE.parent / "single_redemption/acquire.py"))
A = COURSE["OLD"]
X, P, Y, T, U, E, V, GUIDE, CLOCK, ROSTER = (
    R[k] for k in ("X", "P", "Y", "T", "U", "E", "V", "GUIDE", "CLOCK", "ROSTER")
)


# Paid door turns can briefly visit a neighbour outside both routes.
SPACE = ROSTER | {v for u in ROSTER for v in R["PEERS"](u)}


def copy_bank(lab):
    return A["Lab"](A["clone"](lab.b, lab.ids, space=64, roster=SPACE), lab.ids)


def settle(lab, reverse, limit=-1):
    b = lab.b
    total = int(b.stock.sum())
    rc = lab.engine.advance(byref(lab.view), b.a.sink, b.a.bea,
                            b.front.shape[1], reverse, limit)
    assert rc == 0 and int(b.stock.sum()) == total and b.stock.min() >= 0
    assert limit == 1 or b.settled


def source(width, sense):
    bank, ids, receipt = A["TRAP"]["mounted"](width, sense, "flight", X)
    lab = A["Lab"](A["clone"](bank, ids, space=64, roster=SPACE), ids)
    assert not bank.mask.any()
    chart = {}
    for u in sorted(ROSTER):
        out, inc = [[lab.names.get(int(j)) for j in a[ids[u]]]
                    for a in (bank.near, bank.priority)]
        assert tuple(out) == R["PEERS"](u) and sorted(out) == sorted(inc)
        chart[str(u)] = [out, inc]
    original = lab.price_state(A["G"]["WORKERS"])
    assert A["G"]["CHARGE"]["check"](original) == -3
    return lab, dict(source=receipt, original=original, chart=chart)


def commission(parent, setting):
    lab = copy_bank(parent)
    old = lab.b.debit + lab.b.credit
    jobs = []
    first = {X: CLOCK[1], T: U, E: V}
    for path in R["routes"](setting):
        for u, v in zip(path[1:], path[2:]):
            first.setdefault(u, v)
    for u, v in first.items():
        lab.face(u, v, jobs)
    for u in (U, E, V):
        if lab.b.stock[lab.ids[u]]:
            lab.park(u)
            jobs.append(["park", u])
    return lab, dict(jobs=jobs, records=lab.pages(old),
                     opening=lab.price_state(sorted(ROSTER)))


def prepare(parent, mode):
    lab = copy_bank(parent)
    if mode == "reverse":
        b = lab.b
        b.priority = b.priority.copy()
        idx = lab.ids[T]
        b.priority[idx] = b.priority[idx, ::-1].copy()
        lab = A["Lab"](b, lab.ids)
    if mode in ("vacant", "fresh"):
        lab.park(X)
        if mode == "fresh":
            lab.funds(X, 1)
    if mode != "plain":
        for bit, v in enumerate((GUIDE[1], CLOCK[1])):
            lab.b.mask[lab.ids[v]] = 1 << bit
    lab.funds(X, 2)
    assert np.flatnonzero(lab.b.stock[:-1] > 1).tolist() == [lab.ids[X]]
    lab.b.progress[1] = 0
    return lab


def experiment(parent, mode, reverse):
    lab = prepare(parent, mode)
    b = lab.b
    old, sink = b.debit + b.credit, int(b.stock[-1])
    settle(lab, reverse)
    assert b.stock[-1] == sink
    books = lab.pages(old)
    price = []
    for _ in range(2):
        cut = b.credit + b.debit
        lab.funds(E, 1)
        b.progress[1] = 0
        settle(lab, reverse)
        price.append(lab.pages(cut))
        if price[-1]:
            break
    return dict(books=books, price=price)


def assay(parent, reverse):
    lab = prepare(parent, "plain")
    b = lab.b
    start = b.debit + b.credit
    while not b.settled:
        settle(lab, reverse, limit=1)
        if b.credit[lab.ids[Y]] + b.debit[lab.ids[Y]] > start[lab.ids[Y]]:
            break
    assert b.stock[lab.ids[Y]] == 2
    prefix = lab.pages(start)
    # Isolate the signed measurement on this copy. A pending clock pulse
    # at a pilot would otherwise power its first closure.
    held = []
    for u in sorted(set(COURSE["PILOTS"].values())):
        if b.stock[lab.ids[u]] > 1:
            lab.park(u)
            held.append(u)
    return dict(prefix=prefix, held=held, course=COURSE["course"](lab, Y))


def collect(width, sense):
    initial, result = source(width, sense)
    reverse = width == 6
    trials = {}
    for i in range(64):
        lab, row = commission(initial, i)
        for mode in ("real", "reverse", "plain", "vacant", "fresh"):
            row[mode] = experiment(lab, mode, reverse)
        if i in R["ASSAYS"]:
            row["signed"] = assay(lab, reverse)
        trials[str(i)] = row
    result["trials"] = trials
    return result


def main():
    data = {}
    for sense in (1, -1):
        for width in (5, 6):
            row = collect(width, sense)
            data[f"{width}/{sense}"] = row
            print(sense, width, len(row["trials"]), flush=True)
        # The fifth collar changes a pilot slot. Demand byte agreement
        # between the sixth and a wider replica using the other scan.
        assert collect(7, sense) == data[f"6/{sense}"]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
