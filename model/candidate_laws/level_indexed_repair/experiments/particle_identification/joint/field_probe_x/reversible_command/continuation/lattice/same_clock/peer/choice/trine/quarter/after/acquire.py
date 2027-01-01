"""A paid exchange inside the third pair, followed by a free detector choice."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
A, Q, LAB = P["A"], P["Q"], P["LAB"]


def settle(lab, reverse, *grants):
    for who, n in grants:
        lab.funds(who, n)
    b = lab.b
    b.progress[1] = 0
    assert (
        lab.engine.advance(
            ctypes.byref(lab.view), b.a.sink, b.a.bea, b.front.shape[1], reverse, -1
        )
        == 0
    )
    assert b.settled and b.credit.sum() == b.debit.sum()


def acquire(width, sense):
    a, ids, cells, _, _, root = P["L"]["layout"](width, sense)
    quiet = A["Settlement"](a).advance()
    assert quiet.settled and not quiet.credit.any()
    u, v, x, y = (cells[2][k] for k in "uvxy")
    roles = dict(u=u, v=v, x=x, y=y, j=root)

    def book(b, who):
        return b.words(ids[who]).tobytes().hex()

    def frame(b):
        return {k: book(b, who) for k, who in roles.items()}

    def prefix(b):
        return {
            i: b.words(i).tobytes()
            for i in np.flatnonzero(b.credit + b.debit)
            if i not in (ids[u], ids[v])
        }

    trials = {}
    for name, config, turn in Q["programs"]():
        for reverse in (False, True):
            witness = {}
            before = None
            for exchange in (False, True):
                b = P["prepare"](quiet, ids, cells, config, turn)
                lab = LAB["Lab"](b, ids)
                if exchange:
                    lab.funds(u, 1)
                    lab.command([ids[u], ids[v]])
                    assert b.stock[ids[u]] == 2
                    lab.park(u)
                    assert b.stock[-1] == 25
                    assert b.credit.sum() == b.debit.sum() == 35
                settle(lab, reverse, *[(c["u"], 2) for c in cells[:2]])
                assert b.credit[ids[root]] == 2 and b.debit[ids[root]] == 1
                assert not book(b, x) and not book(b, y)
                if exchange:
                    assert prefix(b) == before
                else:
                    before = prefix(b)
                mode = "exchange" if exchange else "direct"
                witness[mode] = frame(b)
                for setting, who in (("Z", u), ("M", v)):
                    probe = LAB["Lab"](LAB["DRV"]["fork"](b), ids)
                    settle(probe, reverse, (who, 2))
                    witness[mode + setting] = frame(probe.b)
                if not exchange:
                    for action, n in (("blank", 1), ("mark", 2)):
                        probe = LAB["Lab"](LAB["DRV"]["fork"](b), ids)
                        settle(probe, reverse, (u, n))
                        assert not book(probe.b, y)
                        witness[action] = frame(probe.b)
                        settle(probe, reverse, (v, 2))
                        witness[action + "M"] = frame(probe.b)
            assert trials.setdefault(name, witness) == witness
    print(width, sense, roles, len(trials), flush=True)
    return dict(mount=[width, sense], roles=roles, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    raw = json.dumps(
        [acquire(*m) for m in A["MOUNTS"]], sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
