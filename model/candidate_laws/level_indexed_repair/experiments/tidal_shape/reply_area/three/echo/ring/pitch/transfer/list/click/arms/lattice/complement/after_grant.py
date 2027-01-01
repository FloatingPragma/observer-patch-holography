"""Hold the later copies. Exhaust, try one unit at 23, exhaust, repeat the original probe."""

import ctypes
import numpy as np
from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "stop.py"))
G, V, M, N, P, swap = (R[k] for k in ("G", "V", "M", "N", "P", "swap"))
OUT = Path(__file__).with_name("after_grant.json.gz")


meter, IDS = R["meter"], R["IDS"]


def probe(bank, idx, reverse):
    ids = {v: int(idx[v]) for v in P["IDS"]}
    b = meter["clone"](bank, ids, space=80, roster=P["IDS"])
    b.front = np.pad(b.front, ((0, 0), (0, 80)))
    lab = meter["Lab"](b, ids)
    ask = np.zeros(1, dtype=np.int32)
    order = IDS[::-1] if reverse else IDS
    bills = []
    for grant in ((), (23,), (8, 23)):
        before = b.debit + b.credit
        for v in grant:
            lab.funds(v, 1)
        for _ in range(80):
            paid = False
            for v in order:
                ask[0] = ids[v]
                rc = lab.engine.mounted(
                    ctypes.byref(lab.view),
                    b.a.sink,
                    b.a.bea,
                    b.front.shape[1],
                    ask.ctypes.data,
                    1,
                )
                assert rc in (0, 8)
                paid |= rc == 0
            if not paid:
                break
        else:
            raise AssertionError("no clean stop")
        assert all(b.stock[ids[v]] == 1 for v in IDS)
        pages = lab.pages(before)
        bills.append({u: sorted(bytes.fromhex(w)) for u, w in pages.items()})
    return bills


def run(app, plan, pr, words, m, reverse):
    stock = app.stock.copy()
    for v in plan:
        stock[v] += 1
    reg, idx = swap(replace(app, stock=stock), 40, 19)
    bank = N["reserve"](
        N["Settlement"](reg), Counter(int(idx[v]) for g in V["PULSES"] for v in g)
    )

    def at(t):
        bank.advance(limit=2 * t - int(bank.progress[0]), reverse=reverse)
        assert int(bank.progress[0]) == 2 * t
        w = bank.words(int(idx[8])).tolist()
        assert w.count(3 + P["slots"](pr)[8].index(19)) == t and w[-1] >= 3

    at(m)
    N["advance_reserved"](bank, [int(idx[8])], limit=0, reverse=reverse)
    records = []
    for t in range(m + 24, m + 28):
        at(t)
        cuts = []
        for v, a in zip(P["IDS"], words, strict=True):
            word = bank.words(int(idx[v])).tobytes()
            assert a.startswith(word)
            cuts.append(len(word))
        pages = probe(bank, idx, reverse)
        initial, control = R["probe"](bank, idx, reverse)
        assert initial == pages[0]
        records.append([cuts, pages, control])
    return records


def panel(m):
    size = V["tune"](m)
    M["A"]["P"].update(TURNS=size, BUDGET=3 * size + 3)
    apps = {pr: M["A"]["apparatus"](pr) for pr in (False, True)}
    raw = decompress((HERE / f"shift{m}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == G["DIGEST"][m]
    for pr, plan, _, r, _ in json.loads(raw):
        args = apps[pr], plan, pr, tuple(map(bytes.fromhex, r)), m
        records = run(*args, False)
        assert records == run(*args, True)
        yield [m, pr, plan, records]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = []
    for m in (59, 83):
        rows.extend(panel(m))
        print(m, len(rows), flush=True)
    raw = json.dumps(rows, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest())
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw
