"""Acquire P's mounted bursts with grants triggered by ordinary H receipts."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
APP = run_path(str(HERE.parents[3] / "acquire.py"))
PROTOCOL = run_path(str(HERE.parents[1] / "disturbed" / "protocol.py"))
F, C = APP["F"], APP["C"]
NAMES = ("U30", "W43", *(f"A{n}{k}" for n in (3, 4) for k in range(4)))


def release(a, ids, sites, name, size, reverse):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h, d) else 1
    opening = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    if name.startswith("B"):
        # Matched totals on the fast branch but different phases at 48.
        plan = (
            {22: {x: 3}, 23: {f: 3, y: 1}}
            if name == "B30"
            else {22: {s: 3, x: 1}, 23: {f: 2, y: 2}}
        )
    else:
        plan = PROTOCOL["grants"](sites, name)
    reserve = Counter()
    for dose in plan.values():
        reserve.update({ids[u]: n for u, n in dose.items()})
    b = C["reserve"](F["Settlement"](opening), dict(reserve))
    mounted = APP["DEVICE"]["Lab"](b, ids)

    def receipts(u, v):
        mark = 3 + list(a.priority[ids[u]]).index(ids[v])
        return b.words(ids[u]).tolist().count(mark)

    def check(t, size):
        assert receipts(p, h) == t
        for v in (f, h, s):
            slot = list(b.near[ids[p]]).index(ids[v])
            assert receipts(v, p) == t + (size + 2 - slot) // 3

    last = extra = 0
    for t in sorted(set(plan) | {48, 104}):
        b.advance(limit=2 * (t - last), reverse=reverse)
        check(t, extra)
        assert b.debit[ids[p]] == 3 * t + extra
        assert b.debit[ids[h]] == b.debit[ids[d]] == 3 * t
        if t in plan:
            C["advance_reserved"](b, {ids[u]: n for u, n in plan[t].items()}, limit=0)
        if t == 48:
            assert b.hand[ids[p]] == 0 and b.near[ids[p]][0] == ids[f]
            before = int(b.stock[ids[p]])
            mounted.command([ids[p]] * size)
            assert b.stock[ids[p]] == before - size and b.hand[ids[p]] == size % 3
            check(t, size)
            extra = size
        last = t
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for actual, target in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(actual, target)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return chart, dict(words=words, marks=marks, loss=loss)


def acquire(panel):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for sites in APP["SITES"]:
        a, lookup = F["REG"]["register"](base, ids, readers=(sites[4], sites[1]))
        lab = dict(sites=sites, chart={}, runs={})
        sizes = (26,) if sites[0] == 662994 else (26, 27)
        for name in ("B30", "B43") if panel == "edge" else NAMES:
            for size in sizes if panel == "offset" else (25, 24):
                key = f"{name}-{size}"
                for reverse in (False, True):
                    chart, run = release(a, lookup, sites, name, size, reverse)
                    for u, v in chart.items():
                        assert lab["chart"].setdefault(u, v) == v
                    assert lab["runs"].setdefault(key, run) == run
                print(sites[0], key, flush=True)
        yield lab


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--edge"],
        ["--edge", "--record"],
        ["--offset"],
        ["--offset", "--record"],
    ):
        raise SystemExit("Enable assertions. Use [--edge | --offset] [--record].")
    panel = next((v[2:] for v in sys.argv[1:] if v != "--record"), "books")
    raw = json.dumps(
        list(acquire(panel)), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / f"{panel}.json.gz"
    if "--record" in sys.argv:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
