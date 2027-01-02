"""One sign is delivered before the command. Rerun each mounted experiment."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE.parent / "acquire.py"))
A, D, LAB = Q["A"], Q["P"]["D"], Q["LAB"]
PLAN = "8e9bdfc8a33afa6bcc239aaadab6278c860455b28f943396a896a2fd7edf7f3d"


def run(width, sense):
    opening, ids, cells, chart, _, root = Q["P"]["L"]["layout"](width, sense)
    quiet = A["Settlement"](opening).advance()
    assert quiet.settled and not quiet.credit.any()
    sites = {u: ids[int(u)] for u in chart}
    j = ids[root]
    physical = {i: u for u, i in ids.items()}

    def gate(lab, c, cfg, setting):
        lab.command([ids[c[key]] for key in D["schedule"](cfg, setting)[1]])
        for k in ("r0", "r1", "g", "g"):
            lab.park(c[k])

    def deliver(b, which, side, reverse, n):
        lab = LAB["Lab"](b, ids)
        lab.funds(cells[which]["uv"[side]], 2)
        b.progress[1] = 0
        held = int(b.stock[-1])
        assert (
            lab.engine.advance(
                ctypes.byref(lab.view), b.a.sink, b.a.bea, b.front.shape[1], reverse, -1
            )
            == 0
        )
        assert b.settled and b.stock[-1] == held and b.credit.sum() == b.debit.sum()
        assert b.credit[j] == n and b.debit[j] == n - 1
        return [Q["snapshot"](b, sites), Q["page"](b, j, physical)]

    def prepare(config, reverse):
        b = LAB["DRV"]["fork"](quiet)
        lab = LAB["Lab"](b, ids)
        for i, c in enumerate(cells):
            for k in D["SUPPLY"]:
                if i == 1 or k not in ("k0", "k1"):
                    lab.funds(c[k], 1)
            lab.command([ids[c[k]] for k in D["schedule"](config[i], 0)[0]])
            for k in ("eu", "eu", "e0", "e1"):
                lab.park(c[k])
            if i == 1:
                gate(lab, c, config[i], 0)
            else:
                for k in ("r0", "r1"):
                    lab.park(c[k])
        assert b.stock[:-1].max() == 1 and not b.page.any() and b.debit.sum() == 23
        first = deliver(b, 1, 0, reverse, 1)
        return b, first

    trials = {}
    for name, config, turn in Q["Q"]["programs"]():
        if turn:
            continue
        for reverse in (False, True):
            parent, first = prepare(config, reverse)
            one = int(parent.words(j)[0]) // 8
            assert one in (3, 7)
            for setting in (0, 1):
                b = LAB["DRV"]["fork"](parent)
                lab = LAB["Lab"](b, ids)
                for i in (0, 2):
                    c = cells[i]
                    for k in ("r0", "r1", "k0", "k1"):
                        lab.funds(c[k], 1)
                    gate(lab, c, config[i], setting)
                assert b.stock[:-1].max() == 1 and b.stock[-1] == 28
                second = deliver(b, 0, int(one == 7), reverse, 2)
                two = int(b.words(j)[1]) // 8
                assert two in (3, 5, 7)
                for control in (False, True):
                    shot = LAB["DRV"]["fork"](b)
                    v = int(not control and one == 3 and two == 7)
                    third = deliver(shot, 2, v, reverse, 3)
                    key = name[:2] + str(setting) + str(int(control))
                    record = [first, second, third]
                    assert trials.setdefault(key, record) == record
    print(width, sense, root, len(trials), flush=True)
    return {"mount": [width, sense], "trials": trials}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use python3 -IBu acquire.py [--record]")
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    raw = json.dumps(
        [run(*m) for m in A["MOUNTS"]], sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
