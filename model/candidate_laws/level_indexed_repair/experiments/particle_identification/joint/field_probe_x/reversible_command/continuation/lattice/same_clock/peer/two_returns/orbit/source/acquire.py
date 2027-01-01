"""Native F schedules. Dispose of each D purchase copy before continuing."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
APP = run_path(str(HERE.parents[1] / "acquire.py"))
M = run_path(str(HERE / "meter.py"))
F, C = APP["F"], APP["C"]


def release(a, ids, sites, q, z, setting, reverse):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h, d) else 1
    stock[ids[f]] += q
    stock[ids[y]] += 3 * z
    opening = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    slow = setting.startswith("slow")
    leaf = M["SETTINGS"]["four" if slow else setting][1]
    reserve = {ids[f]: 9 - leaf}
    if leaf:
        reserve[ids[y]] = leaf
    extra = {}
    if slow:
        k = int(setting[-1])
        extra = {ids[u]: v for u, v in ((s, k), (x, 3 - k)) if v}
        reserve.update(extra)
    b = C["reserve"](F["Settlement"](opening), reserve)
    last = 0

    def reach(t):
        nonlocal last
        b.advance(limit=2 * (t - last), reverse=reverse)
        for u, v in ((f, p), (h, p), (p, h)):
            code = 3 + list(a.priority[ids[u]]).index(ids[v])
            assert b.words(ids[u]).tolist().count(code) == t
        assert b.words(ids[f])[-1] < 3
        last = t

    reach(22)
    r = M["read"](b.words(ids[f]).tolist(), list(b.near[ids[f]]), ids[y])[0]
    plan = M["grants"](f, y, r, "four" if slow else setting)
    bills = {}
    for t in sorted(set(plan) | set(range(44, 49)) | {104}):
        if t > last:
            reach(t)
        if t in plan:
            target, n = plan[t]
            give = {ids[target]: n}
            if t == 22:
                give.update(extra)
            C["advance_reserved"](b, give, limit=0)
        if 44 <= t <= 48:
            bills[str(t)] = APP["purchase"](b, ids, (p, d) if slow else (d,))
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for v, w in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(v, w)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return chart, dict(words=words, loss=loss, marks=marks, bills=bills)


def acquire(slow):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for sites in APP["SITES"]:
        a, lookup = F["REG"]["register"](
            base, ids, readers=(sites[4 if slow else 6], sites[1])
        )
        lab = dict(sites=sites, chart={}, runs={})
        for z, q, setting in product(
            range(2),
            (0, 7) if slow else range(8),
            [f"slow{k}" for k in range(4)] if slow else M["SETTINGS"],
        ):
            key = f"{z}{q}{setting}"
            for reverse in (False, True):
                chart, run = release(a, lookup, sites, q, z, setting, reverse)
                for u, v in chart.items():
                    assert lab["chart"].setdefault(u, v) == v
                assert lab["runs"].setdefault(key, run) == run
            if setting in ("free", "slow3"):
                print(sites[5], key, flush=True)
        yield lab


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--slow"],
        ["--slow", "--record"],
    ):
        raise SystemExit("Enable assertions. Use [--slow] [--record].")
    slow = "--slow" in sys.argv
    raw = json.dumps(
        list(acquire(slow)), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / ("slow.json.gz" if slow else "books.json.gz")
    if "--record" in sys.argv:
        with path.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
