"""Read the late passive mark on native direct Z releases, with no adaptive commands."""

from pathlib import Path
import ctypes
from runpy import run_path
from hashlib import sha256
from gzip import decompress, compress
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "disclosure.py"))["SOURCE"].resolve()
G = run_path(str(SOURCE / "after" / "request" / "register.py"))
Q = run_path(str(SOURCE / "acquire.py"))
LAB = Q["LAB"]


def start(lab, t):
    a, ids, cells, _, _, j = Q["L"]["layout"](*lab["mount"])
    e = cells[t]["e" + str(1 - t)]
    g = cells[t]["g"]
    u, r = cells[t]["u"], cells[t]["x"]
    a, ids = G["register"](a, ids, readers=(e, r))
    quiet = Q["A"]["Settlement"](a).advance()
    return quiet, ids, cells, e, g, u, r, j


def release(trial, ids, pay, rev):
    b = LAB["DRV"]["fork"](trial)
    app = LAB["Lab"](b, ids)
    for v, n in pay.items():
        if n:
            app.funds(v, n)
    b.progress[1] = 0
    assert (
        app.engine.advance(
            ctypes.byref(app.view), b.a.sink, b.a.bea, b.front.shape[1], rev, -1
        )
        == 0
    )
    assert b.settled and b.stock[:-1].max() <= 1 and b.stock.min() >= 0
    assert b.stock.sum() == trial.stock.sum() + sum(pay.values())
    assert b.credit.sum() == b.debit.sum()
    return b


def readings(ids, bank, e, r, j):
    result = {}
    for label, name, pos in [("e", e, 0), ("r", r, 1)]:
        i = ids[name]
        result[label] = bank.words(i).tobytes().hex()
        result[label + "marks"] = bank.front[pos, : bank.credit[i]].tolist()
    result["j"] = bank.words(ids[j]).tobytes().hex()
    return result


def panel(base, t):
    quiet, ids, cells, e, g, u, r, j = start(base, t)
    v = cells[t]["v"]
    assert ids[e] == 0 and ids[r] == quiet.a.bea
    seen = {}
    extra = {}
    physical = {index: label for label, index in ids.items()}
    for tag, cfg, turn in Q["Q"]["programs"]():
        if t != turn:
            continue
        prep = Q["prepare"](quiet, ids, cells, cfg, t)
        for rev in (False, True):
            trial = Q["release"](prep, ids, cells, (0, 0, 0), -1 if rev else 1)
            original = base["records"][tag + "0"]
            assert all(
                trial.words(ids[int(key)]).tobytes().hex() == word
                for key, word in original.items()
            )
            record = {"direct": readings(ids, trial, e, r, j)}
            before = trial.credit + trial.debit
            # A single fixed purchase for the entire census. Additional controls
            # on the matched zero-orientation pair differing only in split.
            controls = tag[1] == "0" and int(tag[0]) in (0, 1 << t)
            doses = [(3, 1, 1)]
            if controls:
                doses.extend(((2, 2, 1), (4, 0, 1), (2, 1, 1), (3, 0, 1), (3, 1, 0)))
            for dose in doses:
                pay = dict(zip((g, v, cells[t]["u"]), dose, strict=True))
                b = release(trial, ids, pay, rev)
                label = "".join(map(str, dose))
                record[label] = readings(ids, b, e, r, j)
                changes = {
                    str(physical[i]): b.words(i)[before[i] :].tobytes().hex()
                    for i in np.flatnonzero(b.credit + b.debit - before)
                }
                assert extra.setdefault(label, changes) == changes
            assert seen.setdefault(tag, record) == record
        if len(seen) % 32 == 0:
            print(base["mount"], t, len(seen), flush=True)
    return dict(
        mount=base["mount"],
        turn=t,
        sites=[e, g, v, cells[t]["u"], r, j],
        trials=seen,
        changes=extra,
    )


def main():
    data = json.loads(decompress((SOURCE / "books.json.gz").read_bytes()))
    raw = json.dumps(
        [panel(lab, t) for lab in data for t in (0, 1)],
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. --record is for the first acquisition only."
        )
    main()
