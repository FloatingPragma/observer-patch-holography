"""Reproduce both service orders at the same P receipts on two Level 202 mounts."""

from pathlib import Path
from runpy import run_path
from itertools import product
from collections import Counter
from dataclasses import replace
import json
import gzip
from hashlib import sha256
import numpy as np

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
SRC = LAW / (
    "experiments/particle_identification/joint/field_probe_x/reversible_command/"
    "continuation/lattice/same_clock/peer/two_returns/orbit/source"
)
MAIN = run_path(str(SRC / "acquire.py"))
A, F, C = MAIN["APP"], MAIN["F"], MAIN["C"]
TIME = 61


def trial(a, ids, sites, q, reverse, mode):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h, d) else 1
    stock[ids[f]] += q
    opening = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    b = C["reserve"](F["Settlement"](opening), {ids[f]: 4, ids[y]: 4})

    def code(i, j):
        return 3 + list(a.priority[ids[i]]).index(ids[j])

    def read(t):
        groups = bytes(b.words(ids[p]).tolist()).split(bytes(range(3)))[1:]
        assert len(groups) == t + 5
        for u, v in ((p, h), (f, p), (h, p)):
            assert b.words(ids[u]).tolist().count(code(u, v)) == t + 5
        assert all(code(p, h) in w for w in groups)
        stream = [int(code(p, f) in w) for w in groups]
        bit = stream[t - 1]
        r = stream[t - 1 : t + 3].index(0)
        a_count = sum(stream[: t - 1])

        x = stream[t - 25 : t - 21]
        assert x.count(0) == 1
        old = x.index(0)
        k = r or old or (1 + (sum(stream[:36]) // 3) % 3)
        # Doses preserve total 4: Y gets 3,0/4,1 for g=1,2,3 respectively.
        m = 4 - k if not bit else k
        take = {1: 3, 2: 0 if bit else 4, 3: 1}[m]
        return (r, k, old, a_count, take)

    def dose(y_share):
        grants = {ids[u]: amt for u, amt in ((f, 4 - y_share), (y, y_share)) if amt}
        C["advance_reserved"](b, grants, limit=0)

    readings = []
    for j in range(3):
        t = TIME + 24 * j
        b.advance(limit=(2 * (TIME + 5) if not j else 48), reverse=reverse)
        readings.append(read(t))
        r, k, old, n0, take = readings[-1]
        if j == 0:
            assert old == r, (q, mode, readings)
            first = take if mode == "on" else 2
            dose(first)
        if j == 1:
            choice = take if mode == "on" else 2
            assert choice + first == 4
            dose(choice)
    assert readings[0][:2] == readings[2][:2], (q, mode, readings)
    if mode == "on":
        assert readings[1][:2] == (
            (0 if readings[0][0] else readings[0][1]),
            readings[0][1],
        )
    else:
        assert readings[1][:2] == readings[0][:2]
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for v, w in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(v, w)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[i, : b.credit[j]].tolist() for i, j in enumerate((0, b.a.bea))]
    return chart, dict(words=words, loss=loss, marks=marks), readings


def acquire():
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    out = []
    for sites in A["SITES"]:
        p, h, d, s, x, f, y = sites
        a, lookup = F["REG"]["register"](base, ids, readers=(y, h))
        result = dict(sites=sites, chart={}, runs={})
        counters = Counter()
        for q, mode, reverse in product(range(24), ("on", "idle"), (False, True)):
            chart, run, terms = trial(a, lookup, sites, q, reverse, mode)
            for u, v in chart.items():
                assert result["chart"].setdefault(u, v) == v
            assert result["runs"].setdefault(f"{q}.{mode}", run) == run
            code = 3 + list(a.priority[lookup[h]]).index(lookup[p])
            Y = [
                n
                for n, u in zip(
                    run["marks"][1],
                    (u for u in bytes.fromhex(run["words"][str(h)]) if u >= 3),
                    strict=True,
                )
                if u == code
            ]
            flags = [Y[t - 1] == Y[t - 2] for t in (TIME, TIME + 24, TIME + 48)]
            if not reverse:
                print(p, q, mode, terms, flags, flush=True)
                for i, (r, k, old, n0, take) in enumerate(terms):
                    counters[mode, i, r > 0, flags[i]] += 1
            assert flags[0] == flags[2]
        print(p, counters)
        out.append(result)
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    assert gzip.decompress((HERE / "fixed-books.json.gz").read_bytes()) == raw
