"""Replay each original cut and issue the longer orders on independent copies."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
Q = LAB["Q"]
FILE = HERE / "orders.json.gz"
LOADS = 19, 20, 21


def originals():
    assert (
        sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
        == "ca61bf462f149d052b895546bc598860816a5d06b9230feb65a3e7e88511d8c8"
    )
    raw = decompress((HERE.parent / "jobs.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "87590b19fa711ab90c446b2d58aa548eba7993b1a9c4c394210dd57465600c16"
    )
    return json.loads(raw)


def purchase(kernel, parent, nodes, roles, p, *, pair_only=False):
    import numpy as np

    bank = kernel["fork"](parent)
    view = kernel["View"](*(getattr(bank, k).ctypes.data for k in kernel["FIELDS"]))
    native = kernel["native"]()
    start = bank.debit + bank.credit
    a, b, w = roles
    log = []

    def act(worker, grant=False):
        i = nodes[worker]
        command = np.asarray([-i - 1, 1] if grant else [i], dtype=np.int32)
        code = native.mounted(
            ctypes.byref(view),
            bank.a.sink,
            bank.a.bea,
            bank.front.shape[1],
            command.ctypes.data,
            len(command),
        )
        assert code in (0, 8)
        log.append([worker, int(grant), int(code)])
        return code

    def buy(worker):
        if act(worker):
            assert not act(worker, True) and not act(worker)

    if pair_only:
        assert not act(b)
        count = 1 + int(act(b) == 0)
    else:
        for v in (a,) * (p - 2) + (b,) + (w,) * 6 + (a, a, b, b, w):
            buy(v)
        pending = act(w)
        buy(b)
        if pending:
            assert not act(w)
        count = p + 12
    edits = {
        int(2 * bank.a.names[i // 2] + i % 2): bank.words(i)[start[i] :].tobytes().hex()
        for i in np.flatnonzero(start != bank.debit + bank.credit)
    }
    assert sum(len(bytes.fromhex(s)) for s in edits.values()) == 2 * count
    return log, edits


def run():
    src = run_path(str(LAB["LAB"] / "acquire.py"))
    free = Q["load"]()
    layouts = {level: Q["LAB"]["layout"](level) for level in (202, 5)}
    orders = []
    for level, rev, setting, initial, marks in originals():
        _, readers, circuits, chart, sites = layouts[level]
        roles = LAB["appointments"](readers, circuits)
        bank, nodes, early = src["prepare"](
            level, bool(rev), chart, sites, circuits, setting, src["SP"]["RIG"]["TABLE"]
        )
        archived = free[f"{level}/{rev}"][setting]
        books, _ = Q["validate_release"](chart, circuits, setting, archived)
        assert early == archived[0]
        keys = sorted(chart)
        assert initial == [
            [int(bank.stock[nodes[v]]), int(bank.hand[nodes[v]])] for v in keys
        ]
        start = bank.credit + bank.debit

        def page(v):
            return bank.words(nodes[v])[start[nodes[v]] :].tobytes()

        u, _, primary, _ = readers[1]
        slot = 3 + chart[u][1].index(primary)
        for k, (lengths, _) in enumerate(marks, 1):
            while sum(x % 8 == slot for x in page(u)) < k:
                assert not bank.settled
                bank.advance(limit=1, reverse=bool(rev))
            assert [len(page(v)) for v in keys] == lengths
            assert all(books[v].startswith(page(v)) for v in keys)
            for j, workers in enumerate(roles):
                orders.append(
                    [
                        level,
                        rev,
                        setting,
                        k,
                        j,
                        [
                            purchase(src["PRICE"]["K"], bank, nodes, workers, p)
                            for p in LOADS
                        ],
                    ]
                )
        bank.advance(reverse=bool(rev))
        assert bank.settled and all(page(v) == books[v] for v in keys)
        if setting == "ooo":
            print("Level", level, "scan", rev, "appointments", len(orders), flush=True)
    assert len(orders) == 320
    return json.dumps(orders, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once for an absent archive.")
    data = run()
    if sys.argv[1:]:
        with FILE.open("xb") as target:
            target.write(compress(data, mtime=0))
    assert decompress(FILE.read_bytes()) == data
    print(sha256(data).hexdigest())
