"""Four equal budgets. Record the response at H and a one-unit control."""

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
APP = run_path(str(HERE.parents[2] / "acquire.py"))
F, C = APP["F"], APP["C"]


def release(a, ids, sites, n, key, reverse):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (h, d) else (n if u == p else 1)
    hand = np.zeros_like(a.hand)
    hand[ids[p]] = (list(a.near[ids[p]]).index(ids[h]) + 1) % 3
    opening = replace(a, stock=stock, hand=hand, mask=np.zeros_like(a.mask), sources=[])
    pair = (f if key[0] == "F" else y, s if key[1] == "S" else x)
    both = (f, y, s, x)
    visits = {
        22: pair,
        n: (p,) if key.endswith("+") else (),
        n + 1: tuple(u for u in both if u not in pair),
    }
    reserve = {ids[u]: 1 for targets in visits.values() for u in targets}
    b = C["reserve"](F["Settlement"](opening), reserve)
    wait = 0
    tick = 3 + list(a.priority[ids[p]]).index(ids[h])
    for t, targets in visits.items():
        b.advance(limit=2 * (t - wait), reverse=reverse)
        assert b.words(ids[p]).tolist().count(tick) == t
        if targets:
            C["advance_reserved"](b, {ids[u]: 1 for u in targets}, limit=0)
        wait = t
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for var, expected in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(var, expected)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[j, : b.credit[i]].tolist() for j, i in enumerate((0, b.a.bea))]
    return chart, dict(words=words, marks=marks, loss=loss)


def acquire():
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for sites, w, n in zip(APP["SITES"], (662996, 1728350), (29, 30), strict=True):
        a, lookup = F["REG"]["register"](base, ids, readers=(w, sites[1]))
        lab = dict(sites=sites, w=w, n=n, chart={}, runs={})
        for left, right, control in product("FY", "SX", ("", "+")):
            key = left + right + control
            for reverse in (False, True):
                chart, run = release(a, lookup, sites, n, key, reverse)
                for u, doors in chart.items():
                    assert lab["chart"].setdefault(u, doors) == doors
                assert lab["runs"].setdefault(key, run) == run
        yield lab


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    raw = json.dumps(list(acquire()), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as buf:
            buf.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
