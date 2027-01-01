"""Read one price at F or six jobs at the earlier decision."""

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
C = run_path(str(HERE / "acquire.py"))
D, A, N, IDS = (C[k] for k in ("D", "A", "N", "IDS"))
M = run_path(str(HERE / "mixed.py"))


def device():
    a = A["R"]["A"]["apparatus"](False)
    assert 0 not in IDS and a.bea not in IDS
    priority = a.priority.copy()
    for u, row in M["slots"](D).items():
        priority[u, :len(row)] = row
        assert tuple(v for v in priority[u] if v >= 0) == row
    return replace(a, priority=priority)


def spend(r, ids, v, size):
    lab = C["M"]["Lab"](r, ids)
    ask = np.array([v], dtype=np.int32)
    prices = []
    for _ in range(size):
        rc = lab.engine.mounted(
            ctypes.byref(lab.view), r.a.sink, r.a.bea,
            r.front.shape[1], ask.ctypes.data, 1,
        )
        assert rc in (0, 8)
        prices.append(int(rc == 8))
        if rc:
            A["FUND"](r, {v: 1}, limit=0)
            lab.command([v])
    return prices


def jobs(r, pair):
    # The first three cannot pay one another. Every remaining customer
    # receives twice from them before being asked to make a payment.
    _, near, relay, other, side, _ = D["outside"](pair)
    workers = (near, pair[1], other, pair[0], relay, side)
    return [spend(r, {u: u for u in IDS}, u, 3) for u in workers]


def trial(a, pair, hand, first, prep, amount, rev, initial=357):
    h, s = a.hand.copy(), a.stock.copy()
    for u, d in zip(IDS, hand, strict=True):
        h[u] = d
        s[u] = int(u not in pair)
    dep = D["deposits"](pair)[prep]
    home, _, _, _, _, sponsor = D["outside"](pair)
    x, y = first, 59-first
    v, w = sponsor, pair[1]
    funds = {home: 600, v: initial}
    budget = {**funds, v: initial+18+15, w: amount}
    if amount == 0:
        budget.update({u: 3 for u in IDS if u not in (home, v)})
    for u in dep:
        budget[u] = budget.get(u, 0)+1
    r = N["reserve"](N["Settlement"](replace(a, stock=s, hand=h)), budget)
    for u in dep:
        # The opening deposit is a resident, so no service can take place yet.
        A["FUND"](r, {u: 1}, limit=0, reverse=rev)
    assert not r.debit.any() and not r.credit.any()
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: funds[x]}, limit=1 + offset, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y]
    A["FUND"](r, {y: funds[y]}, limit=1, reverse=rev)

    def reach(u, n):
        while r.credit[u] < n:
            r.advance(limit=1, reverse=rev)
            assert not r.settled and r.debit[home] < 480
        assert r.words(u)[-1] >= 3
        return int(r.debit[u])

    at = reach(w, 51) + int(r.credit[w])
    if amount == 0:
        charges = jobs(r, pair)
        assert int(r.stock.sum()) + r.remaining.total() == int(r.a.stock.sum())
        return [at, charges, [r.words(u).tobytes().hex() for u in IDS]]
    A["FUND"](r, {w: amount}, limit=1, reverse=rev)
    assert r.funding_log[w, at] == (amount,)
    count = reach(v, 70)
    assert r.credit[v] == 70
    if initial == 356:
        return [at, count, [r.words(u).tobytes().hex() for u in IDS]]
    refill = count - 408
    assert refill in range(0, 19, 3)
    A["FUND"](r, {v: refill}, limit=0, reverse=rev)
    stop = reach(v, 71)
    assert r.credit[v] == 71
    prices = spend(r, {u: u for u in IDS}, v, 15)
    assert r.debit[v] == stop + 15 and r.credit[v] == 71
    assert int(r.stock.sum()) + r.remaining.total() == int(r.a.stock.sum())
    return [at, refill, prices, [r.words(u).tobytes().hex() for u in IDS]]


def save(name, contents):
    raw = json.dumps(contents, separators=(",", ":")).encode()
    print(name, len(raw), sha256(raw).hexdigest(), flush=True)
    path = HERE / (name + ".json.gz")
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())


def record():
    a = device()
    audits = []
    for key in M["menu"](D):
        direct = trial(a, *key, 0, False)
        assert direct == trial(a, *key, 0, True)
        audits.append([*key, *direct])
    assert len(audits) == 648
    save("jobs", audits)
    data = []
    short = None
    for key in M["menu"](D):
        for amount in (1, 5, 9):
            direct = trial(a, *key, amount, False)
            assert direct == trial(a, *key, amount, True)
            data.append([*key, amount, *direct])
            if direct[1] == 18 and short is None:
                short = trial(a, *key, amount, False, 356)
                assert short == trial(a, *key, amount, True, 356)
                short = [len(data)-1, *short]
        if len(data) % 243 == 0:
            print(len(data), flush=True)
    assert len(data) == 1944 and short is not None
    save("spend", [data, short])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    record()
