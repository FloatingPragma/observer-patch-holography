"""Acquire real bills on disposable copies and ordinary signal trains to settlement."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "acquire.py"))
F, C, APP = L["F"], L["C"], L["DEVICE"]


def assay(b, ids, sites, i, side, dose, price):
    """Leave all other stations inactive. Each admitted unit clears fully."""
    p, h, d = sites[:3]
    pair = sites[i : i + 2]
    copy = APP["clone"](b, ids, space=64, roster=sites)
    copy.front = np.pad(copy.front, ((0, 0), (0, 64)))
    lab = APP["Lab"](copy, ids)

    def drain():
        old = copy.credit + copy.debit
        while any(copy.stock[ids[u]] > 1 for u in pair):
            for u in pair:
                if copy.stock[ids[u]] > 1:
                    lab.command([ids[u]])
        assert all(copy.stock[ids[u]] == 1 for u in pair)
        return lab.pages(old)

    stages = [drain()]
    for _ in range(dose):
        lab.funds(pair[side], 1)
        stages.append(drain())
    row = dict(stages=stages)
    if price:
        row["bill"] = L["purchase"](copy, ids, (p,))
    return row


def run(a, ids, sites, j, dose, reverse):
    p, h, d = sites[:3]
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
    pulse = {ids[sites[j]]: dose} if dose else {}
    if pulse:
        b = C["reserve"](b, pulse)
    hmark = 3 + list(a.priority[ids[p]]).index(ids[h])
    tests = {}
    last = 0
    for t in (16, 32, 33):
        params = dict(limit=2 * (t - last), reverse=reverse)
        if pulse:
            C["advance_reserved"](b, pulse if last == 16 else {}, **params)
        else:
            b.advance(**params)
        assert b.words(ids[p]).tolist().count(hmark) == t
        for i in (3, 5):
            if t == 16 and not pulse:
                for side, n in ((0, 0), (0, 4), (1, 4), (0, 8), (1, 8)):
                    tests[f"{t}.{i}.{side}.{n}"] = assay(
                        b, ids, sites, i, side, n, True
                    )
            if t > 16 and (not pulse or i <= j < i + 2):
                tests[f"{t}.{i}.0.8"] = assay(b, ids, sites, i, 0, 8, False)
        last = t
    b.advance(reverse=reverse)
    assert b.settled
    for var, target in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(var, target)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    return chart, dict(words=words, loss=loss, tests=tests)


def acquire():
    base, names, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    out = []
    for sites in L["SITES"]:
        a, ids = F["REG"]["register"](base, names, readers=(sites[4], sites[1]))
        lab = dict(sites=sites, runs={}, chart={})
        for j, dose in [(0, 0), (5, 2), (6, 2)] + [
            (j, n) for j in range(3, 7) for n in (1, 4)
        ]:
            for rev in (False, True):
                chart, result = run(a, ids, sites, j, dose, rev)
                for name, entry in chart.items():
                    assert lab["chart"].setdefault(name, entry) == entry
                assert lab["runs"].setdefault(str(j) + str(dose), result) == result
            print(sites[0], j, dose, flush=True)
        out.append(lab)
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    path = HERE / "records.json.gz"
    data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(data, mtime=0))
    assert decompress(path.read_bytes()) == data
    print(sha256(data).hexdigest())
