"""Choose a detector at P one intake after the possible payment at Y."""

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
T = run_path(str(HERE.parents[3] / "acquire.py"))
APP, F, C = T["APP"], T["F"], T["C"]


def release(a, ids, sites, g, early, n, reverse):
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
    grants = {48 if early else 80: {ids[y]: 1}}
    if g:
        grants[8] = {ids[f]: g}
    budget = {k: v for row in grants.values() for k, v in row.items()}
    b = C["reserve"](F["Settlement"](opening), budget)
    app = T["LAB"](b, ids)
    bills = {}
    size = (0, 1, 4)[n]
    assert b.near[ids[p]][0] == ids[f]
    last = 0
    for t in (8, 48, 49, 54, 55, 68, 80):
        b.advance(limit=2 * (t - last), reverse=reverse)
        for u, v, step in ((p, h, 0), (f, p, n), (h, p, int(n == 2))):
            mark = 3 + list(a.priority[ids[u]]).index(ids[v])
            assert b.words(ids[u]).tolist().count(mark) == t + step * (t > 49)
        assert b.debit[ids[p]] == 3 * t + size * (t > 49)
        if t in grants:
            C["advance_reserved"](b, grants[t], limit=0, reverse=reverse)
        if t in (49, 54, 55, 68) and not reverse:
            bills[str(t)] = APP["purchase"](b, ids, (p, d))
        if t == 49 and size:
            before = int(b.stock[ids[p]])
            app.command([ids[p]] * size)
            assert b.stock[ids[p]] == before - size
        last = t
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for v, w in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(v, w)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[i, : b.credit[u]].tolist() for i, u in enumerate((0, b.a.bea))]
    return chart, dict(words=words, marks=marks, loss=loss), bills


def acquire():
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for sites in APP["SITES"]:
        a, lookup = F["REG"]["register"](base, ids, readers=(sites[6], sites[1]))
        lab = dict(sites=sites, chart={}, runs={})
        for g, early, n in product(range(8), range(2), range(3)):
            args = a, lookup, sites, g, early, n
            chart, run, bills = release(*args, False)
            other, duplicate, _ = release(*args, True)
            assert other == chart and duplicate == run
            for u, row in chart.items():
                assert lab["chart"].setdefault(u, row) == row
            lab["runs"][f"{g}{early}{n}"] = dict(**run, bills=bills)
            if early and n == 2:
                print(sites[0], g, len(lab["runs"]), flush=True)
        yield lab


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for first collection.")
    raw = json.dumps(list(acquire()), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as fp:
            fp.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
