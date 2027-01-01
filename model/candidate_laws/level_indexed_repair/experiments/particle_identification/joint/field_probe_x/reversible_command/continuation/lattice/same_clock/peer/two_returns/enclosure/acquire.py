"""Pay for whole cycles and measure the displaced marks on two registers."""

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
assay = run_path(str(HERE.parent / "susceptibility/acquire.py"))["assay"]


def release(a, ids, sites, order, reverse, joint):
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
    plan = {}
    reserve = {}
    for source, mode in (
        zip(order[::2], order[1::2], strict=True)
        if order not in ("free", "pilot")
        else ()
    ):
        target = ids[s if source == "S" else f]
        reserve[target] = 16
        if mode == "A":
            plan.update({16: {target: 8}, 96: {target: 8}})
        else:
            plan[48] = {target: 16}
    if order == "pilot":
        reserve = {ids[s]: 16, ids[f]: 16}
        plan = {
            16: {ids[f]: 1},
            32: {ids[s]: 1},
            48: {ids[s]: 7},
            64: {ids[f]: 7},
            80: {ids[f]: 8, ids[s]: 8},
        }
    if plan:
        b = C["reserve"](b, reserve)
    mark = 3 + list(a.priority[ids[p]]).index(ids[h])
    other = 3 + list(a.priority[ids[h]]).index(ids[p])
    last = 0
    bills = {}
    for t in sorted({16, 32, 48, 72, 96, 104, 108}.union(plan)):
        b.advance(limit=2 * (t - last), reverse=reverse)
        assert b.words(ids[p]).tolist().count(mark) == t
        assert b.words(ids[h]).tolist().count(other) == t
        if t in plan:
            C["advance_reserved"](b, plan[t], limit=0)
        if t in (32, 72, 104) or (joint and t == 108):
            bills[str(t)] = APP["purchase"](b, ids, (p, d) if joint else (p,))
        if joint and t == 104:
            bills["clear"] = assay(b, ids, sites, 5, 0, 0, True)
        last = t
    b.advance(reverse=reverse)
    assert b.settled
    if plan:
        assert not b.remaining
        for var, expected in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
            assert np.array_equal(var, expected)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return chart, dict(words=words, loss=loss, bills=bills), marks


def acquire(name_of_archive):
    joint = name_of_archive != "books"
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    data = []
    for sites in APP["SITES"]:
        result = dict(sites=sites, chart={}, runs={}, marks={})
        for name, peer in zip("XY", sites[4::2], strict=True):
            a, lookup = F["REG"]["register"](base, ids, readers=(peer, sites[1]))
            orders = (
                ("free", "FA", "SAFB", "SBFA")
                if joint
                else ("free", "SA", "SB", "FA", "FB")
            )
            if name_of_archive == "pilot":
                orders = ("pilot",)
            for order in orders:
                for reverse in (False, True):
                    chart, run, marks = release(a, lookup, sites, order, reverse, joint)
                    for k, v in chart.items():
                        assert result["chart"].setdefault(k, v) == v
                    assert result["runs"].setdefault(order, run) == run
                    assert result["marks"].setdefault(name + order, marks) == marks
                print(sites[0], name, order, flush=True)
        data.append(result)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    for name in ("pilot", "joint", "books"):
        raw = json.dumps(acquire(name), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest())
