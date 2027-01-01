"""Continue one settlement or ask a local question on the original two registers."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SET = run_path(str(HERE.parent / "dispatch_acquire.py"))["SET"]
BUYERS = SET["BUYERS"]
OUT = HERE / "questions.json.gz"


def apparatus(reverse, peer=170, flip=False, *, odd=131):
    from dataclasses import replace
    import numpy as np

    setup = SET
    readers = (peer, odd)
    lab = setup["LAB"]
    g = lab["prepare"](202, seed=1477)
    if flip:
        g.priority[131] = g.priority[131, ::-1].copy()
    stock = np.zeros_like(g.stock)
    stock[list(lab["layers"](g))] = 1
    mesh, ix = setup["NATIVE"]["swap"](
        replace(g, stock=stock, mask=np.zeros_like(g.mask)), *readers
    )
    assert (ix[readers[0]], ix[readers[1]]) == (0, mesh.bea)

    def ids(funds):
        return {int(ix[u]): n for u, n in funds.items() if n}

    def clear(old, funds):
        run = lab["reserve"](old, ids(funds))
        lab["advance_reserved"](run, ids(funds), reverse=reverse)
        assert run.settled and not run.remaining
        return run

    bank = clear(lab["Settlement"](mesh).advance(), {5: 97})
    bank = lab["reserve"](bank, ids({9: 1, 18: 1}))
    lab["advance_reserved"](bank, ids({9: 1}), limit=0)
    assert bank.credit[ix[18]] == 47
    while bank.credit[ix[18]] == 47:
        assert bank.progress[1] < 2
        bank.advance(limit=1, reverse=reverse)
    assert bank.credit[ix[18]] == 48
    lab["advance_reserved"](bank, ids({18: 1}), reverse=reverse)
    arm = setup["SOURCE"]["B"]
    start = clear(
        clear(
            clear(bank, {0: 1}),
            dict(zip((5, 12, 25, 35, 27), map(int, arm.split(",")), strict=True)),
        ),
        {7: 1},
    )
    assert start.credit[ix[18]] == 57
    for name, entry in setup["NATIVE"]["SOURCE"][arm]["start"].items():
        u = ix[int(name)]
        assert [start.credit[u], start.debit[u], start.stock[u], start.hand[u]] == entry
    pos = start.credit + start.debit

    def take(buyers, u, stop, amount):
        base = dict.fromkeys(BUYERS, 14 if buyers else 13)
        base[46] -= 1
        base[14] += 1
        if buyers:
            base[135] = 2
            for v in buyers:
                base[v] += 1
        else:
            base[71] += 1
        funds = base.copy()
        funds[u] = funds.get(u, 0) + amount
        bank = lab["reserve"](start, ids(funds))
        addr = ix[u]
        lab["advance_reserved"](
            bank, ids(base), limit=0 if stop else -1, reverse=reverse
        )
        if stop:

            def triggered():
                if stop == "close117":
                    return bank.credit[addr] >= 117
                if stop == "A28":
                    # First intake containing the 28th direct receipt from 170.
                    assert u == 131
                    slot = 3 + g.priority[u].tolist().index(170)
                    return (
                        bank.words(addr)[pos[addr] :].tobytes().count(bytes((slot,)))
                        >= 28
                    )
                return bank.credit[addr] >= stop

            while not triggered():
                assert bank.progress[1] < 2
                bank.advance(limit=1, reverse=reverse)
            if isinstance(stop, int):
                assert bank.credit[addr] == stop
        trigger = [
            int(bank.credit[addr]),
            int(bank.credit[addr] + bank.debit[addr] - pos[addr]),
        ]
        if amount:
            lab["advance_reserved"](bank, ids({u: amount}), reverse=reverse)
        assert bank.settled and not bank.remaining
        words = {
            int(ix[a]): bank.words(a)[pos[a] :].tobytes().hex()
            for a in np.flatnonzero(pos != bank.credit + bank.debit)
        }
        marks = {
            x: bank.front[i, start.credit[ix[x]] : bank.credit[ix[x]]].tolist()
            for i, x in enumerate(readers)
        }
        return words, marks, trigger

    return take, g, start, ix


def menu():
    yield from (
        (f"count-{amount}", (), 100, 182, amount)
        for amount in (1, 2, 3, 4, 5, 6, 7, 12, 15)
    )
    for u, t, n in [(50, 236, 32), (174, 88, 12), (135, 119, 9)]:
        yield (f"station-{u}", (), u, t, n)
    for u in (27, 31):
        yield f"early-{u}", (u,), 131, 117, 1
        yield f"late-{u}", (u,), 131, 121, 1
        yield f"quiet-{u}", (u,), 131, 0, 0
    for u in BUYERS:
        yield f"one-{u}", (u,), 131, "A28", 1
    for u, v in combinations_with_replacement(BUYERS, 2):
        yield f"two-{u}-{v}", (u, v), 131, "A28", 1


def acquire():
    out = {"roster": {}, "cases": {}}
    for flip, peer in ((False, 170), (True, 170), (False, 96), (False, 168)):
        for reverse in (False, True):
            take, g, start, ix = apparatus(reverse, peer, flip)
            assert out.setdefault("sink", g.sink) == g.sink
            for key, buyers, u, stop, amount in menu():
                if flip and not key.startswith("one-"):
                    continue
                if peer != 170 and not key.startswith(("quiet-", "early-", "late-")):
                    continue
                if flip:
                    key = "flip-" + key
                words, marks, trigger = take(buyers, u, stop, amount)
                for v in words:
                    near, inc = g.near[v].tolist(), g.priority[v].tolist()
                    if flip and v == 131:
                        inc.reverse()
                    row = [near, inc, int(start.credit[ix[v]])]
                    assert out["roster"].setdefault(v, row) == row
                panel = out["cases"].setdefault(
                    key, {"words": words, "marks": {}, "trigger": trigger}
                )
                assert panel["words"] == words and panel["trigger"] == trigger
                assert panel["marks"].setdefault(peer, marks) == marks
            print(flip, peer, reverse, len(out["cases"]), flush=True)
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    if not OUT.exists():
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Use python -IB acquire.py with assertions enabled.")
    acquire()
