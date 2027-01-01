"""Apply j identical one-unit operations without an intervening payment."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parents[4] / "acquire.py"))
APP, F, C = T["APP"], T["F"], T["C"]


def release(a, ids, sites, g, j, reverse):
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
    b = C["reserve"](F["Settlement"](opening), {ids[f]: g, ids[y]: 24})
    app = T["LAB"](b, ids)

    def admit(units):
        if units == 0:
            return
        u = ids[y]
        key = u, int(b.credit[u] + b.debit[u])
        doses = (units,) if reverse else (1,) * units
        old = int(b.stock[u])
        for amount in doses:
            C["advance_reserved"](b, {u: amount}, limit=0, reverse=reverse)
        assert b.funding_log[key] == doses
        assert int(b.stock[u]) == old + units
        assert key[1] == b.credit[u] + b.debit[u]

    bills = {}
    assert b.near[ids[p]][0] == ids[f]
    last = 0
    for t in (8, 48, 49, 68, 80):
        b.advance(limit=2 * (t - last), reverse=reverse)
        for u, v in ((p, h), (h, p), (f, p)):
            mark = 3 + list(a.priority[ids[u]]).index(ids[v])
            assert b.words(ids[u]).tolist().count(mark) == t + (t > 49 and u == f)
        assert b.debit[ids[p]] == 3 * t + (t > 49)
        if t == 8:
            C["advance_reserved"](b, {ids[f]: g}, limit=0, reverse=reverse)
        if t == 48:
            admit(j)
        if t == 49:
            before = int(b.stock[ids[p]])
            app.command([ids[p]])
            assert b.stock[ids[p]] == before - 1
        if t == 68 and not reverse:
            bills["68"] = APP["purchase"](b, ids, (p, d))
        if t == 80:
            admit(24 - j)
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
        first = 1 if sites[0] == 662994 else 3
        for g, j in [(first + 2 * i, j) for i in (0, 1) for j in range(3 if i else 25)]:
            args = a, lookup, sites, g, j
            chart, run, bills = release(*args, False)
            other, duplicate, _ = release(*args, True)
            assert other == chart and duplicate == run
            for u, row in chart.items():
                assert lab["chart"].setdefault(u, row) == row
            lab["runs"][f"{g}/{j}"] = dict(**run, bills=bills)
            if j % 8 == 0:
                print(sites[0], g, j, len(lab["runs"]), flush=True)
        yield lab


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for first collection.")
    raw = json.dumps(list(acquire()), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as fp:
            fp.write(compress(raw, compresslevel=3, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
