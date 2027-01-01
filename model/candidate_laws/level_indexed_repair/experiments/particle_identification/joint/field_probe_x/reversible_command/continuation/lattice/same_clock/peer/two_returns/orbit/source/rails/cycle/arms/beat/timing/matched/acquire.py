"""Match spendable work at all eleven workers before a two-grant challenge."""

import ctypes
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "acquire.py"))
A, M = T["A"], T["M"]
MODES = {"none": (), "one": (10,), "split": (7, 10), "delay": (10, 10), "two": (10, 10)}


def work(bank, ids, worker):
    workers = dict(enumerate(ids))
    space = 1030 if worker in (0, 1) else 10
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


def trial(app, ids, j, late, mode, reverse):
    p, h = ids[:2]
    leaf = ids[10]
    load = [ids[v] for v in MODES[mode]]
    b = A["reserve"](A["Settlement"](app), [leaf] + load)
    cuts = []
    for i in (j - 1, j):
        b.advance(limit=2 * (i if i == j - 1 else 1), reverse=reverse)
        assert b.debit[h] == b.debit[p] == 3 * i
        for u, v in ((p, h), (h, p), (ids[6], h)):
            slot = 3 + app.priority[u].tolist().index(v)
            assert b.words(u).tolist().count(slot) == i
        if i == j - 1 + late:
            A["advance_reserved"](b, {leaf: 1}, limit=0)
    if app.bea == h and mode == "none":
        cuts = [work(b, ids, u) for u in range(11)]
    if mode == "delay":
        b.advance(limit=2, reverse=reverse)
        assert b.debit[h] == 3 * (j + 1)
    if load:
        A["advance_reserved"](b, load, limit=0)
    version = 18 + 6 * (j > 80)
    assert b.funding_log[leaf, version][0] == 1
    if (mode, late) in (("two", 0), ("delay", 1)):
        # Independently verify the test specified by C3's own record.
        assert b.funding_log == {(leaf, version): (1,), (leaf, version + 2): (2,)}
        assert b.credit[leaf] + b.debit[leaf] == version + 2
        issue, receipt = b.words(leaf)[-2:].tolist()
        assert issue < 3 and app.near[leaf, issue] == ids[7]
        assert receipt >= 3 and app.priority[leaf, receipt - 3] == ids[7]
    if mode == "two":
        for count in (3, 2):
            b.advance(limit=count, reverse=reverse)
            assert b.debit[h] == 3 * (j + 1 + len(cuts))
            cuts.append(work(b, ids, 1))
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining and b.stock[app.sink] == 2049 + len(load)
    assert (b.stock[ids] == 1).all()
    words = [b.words(u).tobytes().hex() for u in ids]
    marks = [b.front[k, : b.credit[u]].tolist() for k, u in enumerate((p, app.bea))]
    return words, marks, cuts


def acquire(lab, j):
    a = T["TERM"]["BASE"]["opening"](lab)
    ids = lab["ids"]
    results = {}
    for mode in MODES:
        for late in (0, 1):
            entry = {}
            for peer in (1, 2, 4, 7, 9) if mode != "two" else (1,):
                args = (replace(a, bea=ids[peer]), ids, j, late, mode)
                words, marks, cuts = trial(*args, False)
                assert (words, marks, cuts) == trial(*args, True)
                if peer == 1:
                    entry.update(words=words, work=cuts)
                assert words == entry["words"]
                entry[str(peer)] = marks
            results[mode + str(late)] = entry
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions. --record creates a missing archive.")
    raw = decompress((HERE.parents[1] / "free.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest() == run_path(str(HERE.parents[1] / "check.py"))["HASH"]
    )
    data = []
    for lab in json.loads(raw):
        if lab["side"] == lab["extension"]:
            j = 64 + 3 * lab["side"]
            data.append([acquire(lab, k) for k in (j, j + 21)])
            print(len(data), lab["level"], j, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "matched.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
