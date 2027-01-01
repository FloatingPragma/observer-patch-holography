"""Probe one station. On separate copies spend until the next job fails."""

import argparse
import ctypes
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
TERM = run_path(str(HERE.parent / "terminal/acquire.py"))
A, M = TERM["A"], TERM["M"]


def work(bank, ids, worker):
    workers = dict(enumerate(ids))
    space = 1030 if worker == 1 else 10
    cp = M["clone"](bank, workers, space=space, roster=workers)
    cp.front = np.pad(cp.front, ((0, 0), (0, space)))
    lab = M["Lab"](cp, workers)
    before = cp.credit + cp.debit
    # Only this worker can issue. Ask for more jobs than it can fund.
    instructions = np.full(space, ids[worker], dtype=np.int32)
    code = lab.engine.mounted(
        ctypes.byref(lab.view),
        cp.a.sink,
        cp.a.bea,
        cp.front.shape[1],
        instructions.ctypes.data,
        len(instructions),
    )
    assert code == 8 and cp.stock[ids[worker]] == 1
    return lab.pages(before)


def trial(app, ids, n, site, late, mode, backward):
    p, h = ids[:2]
    first = ids[site]
    extra = {"blank": None, "near": 6, "middle": 7, "delay": 6}[mode]
    b = A["reserve"](
        A["Settlement"](app), [first] + ([] if extra is None else [ids[extra]])
    )

    def cut(j):
        assert b.debit[h] == 3 * j
        for u, v in ((p, h), (h, p), (ids[6], h)):
            slot = 3 + app.priority[u].tolist().index(v)
            assert b.words(u).tolist().count(slot) == j

    b.advance(limit=2 * (n + late), reverse=backward)
    cut(n + late)
    A["advance_reserved"](b, {first: 1}, limit=0)
    if not late:
        b.advance(limit=2, reverse=backward)
    cut(n + 1)
    direct = app.bea == h
    prices = []
    if direct and mode == "blank":
        prices.append(work(b, ids, 6))
    if extra is not None:
        if mode == "delay":
            b.advance(limit=2, reverse=backward)
            cut(n + 2)
        A["advance_reserved"](b, {ids[extra]: 1}, limit=0)
    if direct and mode == "near":
        for count in (1, 2):
            b.advance(limit=count, reverse=backward)
            assert b.debit[h] == 3 * (n + len(prices) + 1)
            prices.append(work(b, ids, 1))
    b.advance(reverse=backward)
    assert b.settled and b.stock[app.sink] == 2049 + int(extra is not None)
    assert (b.stock[ids] == 1).all() and not b.remaining
    words = [b.words(u).tobytes().hex() for u in ids]
    marks = [b.front[i, : b.credit[u]].tolist() for i, u in enumerate((p, app.bea))]
    return words, marks, prices


def acquire(lab, n):
    app = TERM["BASE"]["opening"](lab)
    ids = lab["ids"]
    pairs = [i for i, u in enumerate(ids) if u % 2 == 1]
    assert pairs == [1, 2, 4, 7, 9]
    rows = {}
    for site, late, mode in product(
        (7, 10), (0, 1), ("blank", "near", "middle", "delay")
    ):
        ordinary = None
        record = {}
        for peer in pairs if mode == "blank" else [1]:
            args = (replace(app, bea=ids[peer]), ids, n, site, late, mode)
            words, marks, prices = trial(*args, False)
            assert trial(*args, True) == (words, marks, prices)
            if peer == 1:
                ordinary = words
                record["work"] = prices
                record["words"] = words
            assert ordinary == words
            record[str(peer)] = marks
        rows[f"{site}/{late}/{mode}"] = record
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions.")
    options = argparse.ArgumentParser(description=__doc__)
    options.add_argument("--record", action="store_true", help="Create a missing file")
    options.add_argument("--later", action="store_true", help="Third comparison at 107")
    args = options.parse_args()
    cuts = (106,) if args.later else (64, 85)
    path = HERE / ("later.json.gz" if args.later else "timing.json.gz")
    raw = decompress((HERE.parent / "free.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(HERE.parent / "check.py"))["HASH"]
    records = []
    for i, lab in enumerate(json.loads(raw)):
        records.append([acquire(lab, n) for n in cuts])
        print(i + 1, lab["level"], flush=True)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
