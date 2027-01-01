"""Place one unit at F on either side of an H reply in the mixer."""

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
APP = run_path(str(HERE.parents[1] / "acquire.py"))
F, C = APP["F"], APP["C"]


def release(a, ids, sites, name, q, advance, reverse, double, *, budget=56):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u, n in zip(sites, (28, 321, 321, 1, 1, 1, 1), strict=True):
        stock[ids[u]] = n
    opening = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    plan = {
        8: {f: 1, y: 2} if name == "VS" else {f: 2},
        16: {s: 1},
        28: {p: budget},
        q - advance: {f: 1},
    }
    if double:
        assert q in (66, 98)
        plan.update({q + 3: {f: 7}, q + 15 + advance: {f: 1}})
    reserve = Counter()
    for give in plan.values():
        reserve.update({ids[u]: n for u, n in give.items()})
    b = C["reserve"](F["Settlement"](opening), dict(reserve))
    bills = {}
    last = 0
    bids = {q - 1, q, q + 1}
    if double:
        bids.update((q + 15, q + 16, q + 17))
    for t in sorted(set(plan) | bids | {92}):
        b.advance(limit=2 * (t - last), reverse=reverse)
        for v, u in ((p, h), (h, p), (f, p)):
            code = 3 + list(a.priority[ids[v]]).index(ids[u])
            assert b.words(ids[v]).tolist().count(code) == t
        if t == 28:
            bills["initial"] = APP["purchase"](b, ids, (p,))
            cut = {str(u): len(b.words(ids[u])) for u in sites}
        if t in plan:
            C["advance_reserved"](b, {ids[u]: n for u, n in plan[t].items()}, limit=0)
        if t in bids:
            bills[str(t)] = APP["purchase"](b, ids, (p, d))
        last = t
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for value, expected in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(value, expected)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return chart, dict(words=words, loss=loss, marks=marks, cut=cut, bills=bills)


def acquire(double):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    data = []
    for sites, dates in zip(APP["SITES"], ((65, 66), (66, 68)), strict=True):
        a, lookup = F["REG"]["register"](base, ids, readers=(sites[6], sites[1]))
        result = dict(sites=sites, w=sites[6], chart={}, runs={})
        for pair, q in zip(("FS", "VS"), dates, strict=True):
            if double and q != 66:
                continue
            for early in (1, 0):
                key = pair + ("early" if early else "late")
                for reverse in (False, True):
                    chart, run = release(
                        a, lookup, sites, pair, q, early, reverse, double
                    )
                    for u, v in chart.items():
                        assert result["chart"].setdefault(u, v) == v
                    assert result["runs"].setdefault(key, run) == run
                print(sites[0], key, q, flush=True)
        data.append(result)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    for name in ("double", "books"):
        raw = json.dumps(
            acquire(name == "double"), sort_keys=True, separators=(",", ":")
        ).encode()
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest())
