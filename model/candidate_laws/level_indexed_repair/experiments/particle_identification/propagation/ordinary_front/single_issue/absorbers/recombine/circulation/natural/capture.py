"""Freeze the ordinary opening at named receipts and challenge only disposable copies."""

from pathlib import Path
from runpy import run_path
from itertools import pairwise
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[6]
CAL = run_path(str(HERE.parent / "capture.py"))
C = CAL["C"]
BASE = C["BASE"]


def load(f):
    return json.loads(gzip.decompress(f.read_bytes()))


OLD = PI / "joint/pair_line/return_scan/natural/books.json.gz"
ENSEMBLE = HERE.parents[3] / "unprepared/seeds202.json.gz"


def take(seed):
    if seed == 1477:
        reference = load(OLD)["202"]
        start = 10
        checkpoints = (1, 3, 4, 8, 10, 16, 17, 24, 25, 27, 29, 30)
    else:
        reference = load(ENSEMBLE)[str(seed)]
        start = 8
        checkpoints = (8, 14, 15)
    w = reference["lastWalk"]
    ring = tuple(int(t[0]) for t in w[start : start + 6])
    faces = [ring] + [CAL["surrounding"](v, u) for u, v in pairwise((*ring, ring[0]))]
    panel = sorted(set().union(*faces))
    held = [] if seed == 1477 else sorted(int(t[0]) for t in w[776:782])
    targets = [] if seed == 1477 else [int(w[i][0]) for i in (331, 349)]
    op = BASE["prepare"](202, seed=seed)
    ids = {2 * h + i: 2 * j + i for j, h in enumerate(op.names) for i in (0, 1)}
    names = {j: str(k) for k, j in ids.items()}
    if seed == 1480:
        assert [ids[n] for n in targets] == [1582, 3432]
        assert [ids[int(t[0])] for t in w[776:782]] == [639, 720, 807, 718, 637, 560]
    else:
        assert [ids[int(w[i][0])] for i in (10, 24, 25)] == [1209, 651, 572]
    roi = set(panel + targets + held)
    assert len(panel) == 24 and all(op.active[ids[u]] for u in roi)
    nearby = roi | {int(names[v]) for u in roi for v in op.near[ids[u]] if v != op.sink}
    sites = sorted(nearby)
    chart = {
        u: [
            list(map(names.get, op.near[ids[u]])),
            list(map(names.get, op.priority[ids[u]])),
        ]
        for u in sites
    }
    bank = BASE["Settlement"](op)
    bank.advance(limit=48)
    if seed == 1477:
        early = load(PI / "propagation/ordinary_front/books.json.gz")["marked"]
        assert all(
            bank.words(ids[int(u)]).tobytes().hex() == word for u, word in early.items()
        )
    goal = int(op.stock.sum() - op.active.sum())
    max_drains = int(np.count_nonzero((op.near == op.sink) & op.active[:, None]))
    while goal - int(bank.stock[-1]) > 1:
        bank.advance(limit=max(1, (goal - int(bank.stock[-1]) - 2) // max_drains))
    assert goal - int(bank.stock[-1]) == 1
    prior = {u: bank.words(ids[u]).tobytes().hex() for u in sites}
    cuts = {}
    for ix, old in enumerate(w):
        u = ids[int(old[0])]
        assert bank.stock[u] == 2 and np.count_nonzero(bank.stock[:-1] > 1) == 1
        if ix in checkpoints or (seed == 1480 and ix in (331, 349, 776, 782)):
            # Only a new, committed local receipt is an enrollment gate.
            assert old[0] == w[ix - 1][1] and bank.credit[u] == w[ix - 1][5]
            assert int(bank.words(u)[-1]) == w[ix - 1][3]
            item = dict(receipt=w[ix - 1])
            if ix in checkpoints or ix in (776, 782):
                selected = panel if ix in checkpoints else held
                funds = [ids[n] for n in selected for _ in range(2)]
                child = C["reserve"](bank, funds)
                C["admit"](child, funds, limit=0)
                item["doors"] = [BASE["pay"](child, ids[n]) for n in selected]
                assert all(item["doors"])
                item["confirm"] = [
                    BASE["pay"](child, ids[n])
                    for n, t in zip(selected, item["doors"])
                    if t[1] is None
                ]
                assert all(t and t[1] is not None for t in item["confirm"])
            if seed == 1480 and ix in (331, 349):
                jobs = {}
                for target in targets:
                    jobs[target] = []
                    for bid in (0, 1):
                        # Reserve one extra slot even for the unfunded assay.
                        child = C["reserve"](bank, [ids[target]])
                        C["admit"](child, [ids[target]] * bid, limit=0)
                        jobs[target].append(BASE["pay"](child, ids[target]))
                item["jobs"] = jobs
            cuts[ix] = item
        old_debit = int(bank.debit[u])
        while bank.debit[u] == old_debit:
            bank.advance(limit=1)
        word = int(bank.words(u)[-1])
        v = op.near[u, word % 8]
        actual = [
            names[u],
            names.get(v),
            word,
            None if v == op.sink else int(bank.words(v)[-1]),
            int(bank.debit[u]),
            None if v == op.sink else int(bank.credit[v]),
        ]
        assert actual == old
    bank.advance()
    assert (
        bank.debit.sum() == reference["issues"]
        and bank.credit.sum() == reference["workingReceipts"]
        and bank.stock[-1] == goal
    )
    return dict(
        cuts=cuts, prior=prior, charts=chart, sources=[names[n] for n in op.sources]
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for seed in (1477, 1480):
        data[seed] = take(seed)
        print(seed, "unchanged full walk and paid probes matched", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    f = HERE / "books.json.gz"
    if sys.argv[1:] and not f.exists():
        with f.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(f.read_bytes())
