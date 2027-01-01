"""Acquire the matched disturbances and discard each P purchase copy."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
APP = run_path(str(HERE.parents[2] / "acquire.py"))
R = run_path(str(HERE / "protocol.py"))
F, C = APP["F"], APP["C"]


def release(a, ids, sites, key, reverse):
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
    plan = R["grants"](sites, key)
    reserve = Counter()
    for amounts in plan.values():
        reserve.update({ids[u]: v for u, v in amounts.items()})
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

    bills = {}
    for t in sorted(set(plan) | set(R["STOPS"]) | {104}):
        reach(t)
        if t in plan:
            C["advance_reserved"](b, {ids[u]: v for u, v in plan[t].items()}, limit=0)
        if t in R["STOPS"]:
            bills[str(t)] = APP["purchase"](b, ids, (p,))
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for v, w in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(v, w)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return chart, dict(words=words, loss=loss, marks=marks, bills=bills)


def acquire(keys):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for sites in APP["SITES"]:
        a, lookup = F["REG"]["register"](base, ids, readers=(sites[4], sites[1]))
        lab = dict(sites=sites, chart={}, runs={})
        for key in keys:
            for reverse in (False, True):
                chart, run = release(a, lookup, sites, key, reverse)
                for u, v in chart.items():
                    assert lab["chart"].setdefault(u, v) == v
                assert lab["runs"].setdefault(key, run) == run
            if key.endswith("3"):
                print(sites[5], key, flush=True)
        yield lab


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--single"],
        ["--single", "--record"],
    ):
        raise SystemExit("Enable assertions. Use [--single] [--record].")
    single = "--single" in sys.argv
    keys = R["CONTROLS" if single else "KEYS"]
    raw = json.dumps(
        list(acquire(keys)), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / ("single.json.gz" if single else "books.json.gz")
    if "--record" in sys.argv:
        with path.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
