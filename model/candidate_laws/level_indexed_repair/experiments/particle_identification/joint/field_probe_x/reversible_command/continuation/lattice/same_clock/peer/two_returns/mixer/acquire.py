"""Mix two branch phases with ordinary payments at a nearly spent receiver."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
APP = run_path(str(HERE.parent / "acquire.py"))
F, C = APP["F"], APP["C"]


def release(a, ids, sites, order, reverse, budget, *, after_grant=None):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (h, d) else (28 if u == p else 1)
    opening = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    b = F["Settlement"](opening)
    plan = {
        8: {ids[f if order[0] == "F" else y]: 2},
        16: {ids[s if order[1] == "S" else x]: 1},
    }
    if order[0] == "V":
        plan[8] = {ids[f]: 1, ids[y]: 2}
    if order[0] == "W":
        plan[8] = {ids[y]: 1}
    if budget:
        plan[28] = {ids[p]: budget}
    b = C["reserve"](b, {v: n for dose in plan.values() for v, n in dose.items()})
    mark = 3 + list(a.priority[ids[p]]).index(ids[h])
    other = 3 + list(a.priority[ids[h]]).index(ids[p])
    last = 0
    bills = {}
    follow = {21: [*range(29, 37), 52], 56: [*range(60, 69), 84, 92]}
    for t in [8, 16, 28] + follow.get(budget, []):
        b.advance(limit=2 * (t - last), reverse=reverse)
        assert b.words(ids[p]).tolist().count(mark) == t
        assert b.words(ids[h]).tolist().count(other) == t
        if t == 28:
            bills["initial"] = APP["purchase"](b, ids, (p,))
            cut = {str(u): len(b.words(ids[u])) for u in sites}
        if t in plan:
            C["advance_reserved"](b, plan[t], limit=0)
        if t == 28 and after_grant is not None:
            after_grant(b, ids, p)
        if t >= 28 and budget == 21:
            bills[str(t)] = APP["purchase"](b, ids, (p,))
        if budget == 56 and 60 <= t <= 84:
            bills[str(t)] = APP["purchase"](b, ids, (d,))
        last = t
    b.advance(reverse=reverse)
    assert b.settled
    assert not b.remaining
    for var, expected in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(var, expected)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return chart, dict(words=words, loss=loss, bills=bills, cut=cut, marks=marks)


def acquire(name):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    data = []
    for sites, w in zip(APP["SITES"], (662996, 1728350), strict=True):
        second = name == "second"
        if name == "later":
            w = sites[-1]
        a, lookup = F["REG"]["register"](base, ids, readers=(w, sites[1]))
        result = dict(sites=sites, w=w, chart={}, runs={})
        orders = (
            ("VS", "VX", "WS", "WX", "FS", "FX") if second else ("FS", "FX", "YS", "YX")
        )
        if name == "later":
            orders = ("FS", "FX", "YS", "YX", "VS", "VX", "WS", "WX")
        for pair in orders:
            if name == "later":
                budgets = (56,)
            elif not second:
                budgets = (0, 1, 3, 7, 10, 21)
            elif pair[0] == "V":
                budgets = (0, 7, 14, 21)
            elif pair[0] == "W":
                budgets = (0, 7, 21)
            else:
                budgets = (14,)
            for budget in budgets:
                key = pair + str(budget)
                for reverse in (False, True):
                    chart, run = release(a, lookup, sites, pair, reverse, budget)
                    for k, v in chart.items():
                        assert result["chart"].setdefault(k, v) == v
                    assert result["runs"].setdefault(key, run) == run
                print(sites[0], key, flush=True)
        data.append(result)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--later"]):
        raise SystemExit("Enable assertions. --record creates missing archives.")
    for name in (
        ("later",) if sys.argv[1:] == ["--later"] else ("later", "second", "books")
    ):
        raw = json.dumps(acquire(name), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest())
