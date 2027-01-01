"""Acquire grant prices at two independent customers of one relay."""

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
EX = HERE.parents[1] / (
    "experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/"
    "list/click/arms/twins/exchange"
)
R = run_path(str(EX / "acquire.py"))
D, A, N, IDS = (R[k] for k in ("K", "A", "N", "IDS"))
M = R["S"]["M"]
SIZES = (3, 9)


def buy(r, ids, relay, count, customer, size):
    # Each branch is a new copy. A failed issue is paid for only after refusal.
    b = M["clone"](r, ids, space=16, roster=IDS)
    b.front = np.pad(b.front, ((0, 0), (0, 16)))
    lab = M["Lab"](b, ids)
    before = b.debit + b.credit
    prices = []
    for u in [relay] * count + [customer] * size:
        ask = np.array([ids[u]], dtype=np.int32)
        rc = lab.engine.mounted(
            ctypes.byref(lab.view), b.a.sink, b.a.bea,
            b.front.shape[1], ask.ctypes.data, 1,
        )
        assert rc in (0, 8)
        prices.append(int(rc == 8))
        if rc:
            lab.funds(u, 1)
            lab.command([ids[u]])
    assert b.hand[ids[customer]] == r.hand[ids[customer]]
    receipt = [prices, lab.pages(before)]
    if size == 9:
        receipt.append(int(before[ids[customer]]))
    return receipt


def run(a, ids, pair, hand, first, prep, m, size, rev, reporters=(40, 19), amount=5):
    h, s = a.hand.copy(), a.stock.copy()
    for u, d in zip(IDS, hand, strict=True):
        h[ids[u]] = d
        s[ids[u]] = int(u not in pair)
    dep = [ids[u] for u in D["deposits"](pair)[prep]]
    b = N["reserve"](N["Settlement"](replace(a, stock=s, hand=h)), dep)
    for v in dep:
        A["FUND"](b, [v], reverse=rev)
    if not dep:
        b.advance(reverse=rev)
    assert b.settled and not b.remaining and not b.debit.any() and not b.credit.any()
    _, _, relay, other, _, sponsor = D["outside"](pair)
    v = ids[relay]
    x, y = ids[first], ids[59 - first]
    n = D["C"]["T"]["BUDGET"]
    budget = {x: n, y: n}
    source = ids[pair[1]]
    if m:
        budget[source] = amount
    r = N["reserve"](b, budget)
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: n}, limit=1 + offset, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y]
    A["FUND"](r, {y: n}, limit=1, reverse=rev)
    stops = {2*k - int(first == sponsor): k for k in range(121, 125)}
    incoming = 3 + list(r.a.priority[v]).index(ids[sponsor])
    samples = []
    at, fired = 2, 0
    while at < 320:
        if size and at in stops:
            word = r.words(v).tolist()
            assert word.count(incoming) == stops[at] and word[-1] >= 3
            samples.append([len(word), [
                [buy(r, ids, relay, k, u, size) for u in (pair[1], other)]
                for k in range(4)
            ]])
        if m and not fired and r.credit[source] >= m:
            w = r.words(source).tolist()
            assert w[-1] >= 3 and sum(d >= 3 for d in w) == r.credit[source]
            fired = len(w)
            if not size:
                samples.append(buy(r, ids, relay, 0, pair[1], 3))
            A["FUND"](r, {source: amount}, limit=1, reverse=rev)
            assert r.funding_log[source, fired] == (amount,)
            at += 1
        else:
            to = at + 1 if m and not fired else min(i for i in (*stops, 320) if i > at)
            r.advance(limit=to - at, reverse=rev)
            at = to
    assert not r.remaining and not r.settled and r.debit[x] == r.debit[y] == 480
    assert len(samples) == (4 if size else 1) and bool(fired) == bool(m)
    words = [r.words(ids[u]).tobytes().hex() for u in IDS]
    reports = [r.front[k, :int(r.credit[ids[u]])].tolist() for k, u in enumerate(reporters)]
    return [fired, words, reports, samples]


def menu():
    for key in D["singles"]():
        for prep in (1, 2):
            for m in (70, 72, 74, 76, 77, 80, 90, 94):
                yield (*key, prep, m)
    for j, (pr, pair, hand, prep, *_) in enumerate(D["records"]()):
        if j in (3, 168, 13, 138, 20, 160, 15, 155):
            yield (pr, tuple(pair), tuple(hand), 40, prep, 0)


def acquire(size):
    path = HERE / ("customers.json.gz" if size == 3 else "long.json.gz")
    cache = {}
    rows = []
    for i, key in enumerate(menu()):
        pr = key[0]
        if pr not in cache:
            a, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
            cache[pr] = a, {u: int(idx[u]) for u in IDS}
        args = (*cache[pr], *key[1:], size)
        result = run(*args, False)
        assert result == run(*args, True)
        rows.append([*key, *result])
        if not i % 40:
            print(i + 1, flush=True)
    assert len(rows) == 328
    raw = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), len(raw), sha256(raw).hexdigest(), flush=True)
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    for length in SIZES:
        acquire(length)
