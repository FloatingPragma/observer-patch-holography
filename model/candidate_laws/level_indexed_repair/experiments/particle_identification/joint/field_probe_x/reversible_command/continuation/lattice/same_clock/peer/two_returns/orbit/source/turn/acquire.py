"""P requests three consecutive legal issues on a live copy of the reference law."""

from collections import Counter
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
LAB = APP["DEVICE"]["Lab"]
PULSES = range(32, 128, 12)
CUTS = tuple(t for end in (*PULSES, 128) for t in range(end - 8, end + 1))


def trial(a, ids, sites, key, active, reverse, priced, balance):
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
    pair = {"F": (2, 0), "Y": (0, 2), "V": (1, 2), "W": (0, 1)}[key[0]]
    grants = {
        8: {ids[u]: n for u, n in zip((f, y), pair, strict=True) if n},
        16: {ids[s if key[1] == "S" else x]: 1},
    }
    reserve = Counter()
    for dose in grants.values():
        reserve.update(dose)
    if balance:
        limits = {ids[s]: 1, ids[x]: 1, ids[f]: 2, ids[y]: 2}
        grants[128] = {v: n - reserve[v] for v, n in limits.items() if n > reserve[v]}
        reserve.update(grants[128])
    b = C["reserve"](F["Settlement"](opening), dict(reserve))
    lab = LAB(b, ids)
    bills = {}
    last = extra = 0
    for t in (8, 16, *CUTS):
        b.advance(limit=2 * (t - last), reverse=reverse)
        for u, v, j in (
            (p, h, t),
            (h, p, t + extra),
            (f, p, t + extra),
            (s, p, t + extra),
        ):
            mark = 3 + list(a.priority[ids[u]]).index(ids[v])
            assert b.words(ids[u]).tolist().count(mark) == j
        assert b.debit[ids[p]] == 3 * (t + extra)
        assert b.debit[ids[d]] == b.debit[ids[h]] == 3 * t
        if t in grants:
            C["advance_reserved"](b, grants[t], limit=0)
        if priced and active and t in CUTS:
            bills[str(t)] = APP["purchase"](b, ids, (p, d))
        if active and t in PULSES:
            assert b.hand[ids[p]] == 0
            before = int(b.stock[ids[p]])
            lab.command([ids[p]] * 3)
            assert b.stock[ids[p]] == before - 3 and b.hand[ids[p]] == 0
            extra += 1
        last = t
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for v, w in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(v, w)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return chart, dict(words=words, loss=loss), marks, bills


def acquire(balance):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for sites in APP["SITES"]:
        lab = dict(sites=sites, chart={}, runs={})
        for tag in ("X", "Y"):
            a, lookup = F["REG"]["register"](
                base, ids, readers=(sites[4 if tag == "X" else 6], sites[1])
            )
            for fast, slow, active in product("FVYW", "SX", (False, True)):
                key = fast + slow + str(int(active))
                for reverse in (False, True):
                    priced = not balance and tag == "X" and not reverse
                    chart, run, marks, bills = trial(
                        a, lookup, sites, key, active, reverse, priced, balance
                    )
                    for u, v in chart.items():
                        assert lab["chart"].setdefault(u, v) == v
                    saved = lab["runs"].setdefault(
                        key, {"record": run, "marks": {}, "bills": bills}
                    )
                    assert saved["record"] == run
                    assert saved["marks"].setdefault(tag, marks) == marks
                print(sites[0], tag, key, flush=True)
        yield lab


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--balance"],
        ["--balance", "--record"],
    ):
        raise SystemExit("Enable assertions. Use [--balance] [--record].")
    balance = "--balance" in sys.argv
    raw = json.dumps(
        list(acquire(balance)), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / ("balanced.json.gz" if balance else "books.json.gz")
    if "--record" in sys.argv:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
