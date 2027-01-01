"""A two-unit command reads one payer's previous eight exchanges."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parents[2] / "acquire.py"))
APP, F, C = T["APP"], T["F"], T["C"]


def choose(book, out, inc, t):
    blocks = [(s, tuple(g)) for s, g in groupby(map(int, book), lambda op: op < 3)]
    assert len(blocks) == 2 * t
    assert all(s == bool(i % 2) for i, (s, _) in enumerate(blocks))
    assert all(row.count(inc) == 1 for send, row in blocks if not send)
    k = 3 - sum(len(row) * (1 if send else -1) for send, row in blocks[-16:])
    assert k in (1, 2, 3)
    (r,) = ((i + 1) % 4 for i, (_, row) in enumerate(blocks[-7::2]) if out not in row)
    return r or 4 - k


def trial(a, ids, sites, g, k, mode, reverse):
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
    b = F["Settlement"](opening)
    previous = 0
    grants = {}
    bills = {}
    for t in (8, 24, 32, 40, 48, 49, 56, 64):
        b.advance(limit=2 * (t - previous), reverse=reverse)
        for u, v in ((p, h), (h, p), (f, p)):
            mark = 3 + list(a.priority[ids[u]]).index(ids[v])
            assert b.words(ids[u]).tolist().count(mark) == t
        assert b.debit[ids[p]] == b.debit[ids[d]] == b.debit[ids[h]] == 3 * t
        if t in (48, 49, 56, 64) and not reverse:
            bills[str(t)] = APP["purchase"](b, ids, (p, d))
        doses = (0, 0)
        if t == 8:
            doses = (g, 0)
        elif t == 24:
            doses = (3 - k, k - 1)
        elif t in (32, 40) or (mode == "flip" and t in (48, 56)):
            inc = 3 + list(a.priority[ids[f]]).index(ids[p])
            out = list(b.near[ids[f]]).index(ids[p])
            j = choose(b.words(ids[f]), out, inc, t)
            doses = (3 - j, j - 1)
        elif (mode, t) in (("idle", 64), ("together", 48)):
            doses = (2, 2)
        elif mode == "odd" and t in (48, 56):
            doses = (1, 0) if t == 48 else (1, 2)
        if any(doses):
            grants[str(t)] = doses
            dose = {ids[u]: n for u, n in zip((f, y), doses, strict=True) if n}
            b = C["reserve"](b, dose)
            C["advance_reserved"](b, dose, limit=0, reverse=reverse)
        previous = t
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for v, w in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(v, w)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[i, : b.credit[u]].tolist() for i, u in enumerate((0, b.a.bea))]
    return chart, dict(words=words, marks=marks, loss=loss, grants=grants), bills


def acquire():
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for sites in APP["SITES"]:
        a, lookup = F["REG"]["register"](base, ids, readers=(sites[6], sites[1]))
        lab = dict(sites=sites, chart={}, runs={})
        for g, k, mode in product(
            range(8), range(1, 4), ("idle", "together", "flip", "odd")
        ):
            chart, run, prices = trial(a, lookup, sites, g, k, mode, False)
            other, second, _ = trial(a, lookup, sites, g, k, mode, True)
            assert run == second and chart == other
            for u, v in chart.items():
                assert lab["chart"].setdefault(u, v) == v
            lab["runs"][f"{g}{k}{mode}"] = dict(**run, bills=prices)
            if k == 3 and mode == "odd":
                print(sites[0], g, len(lab["runs"]), flush=True)
        yield lab


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. Use --record only for initial acquisition."
        )
    raw = json.dumps(list(acquire()), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as fp:
            fp.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
