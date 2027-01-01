"""Add only the missing purchase records on passive copies of the turn archive."""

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
NATIVE = run_path(str(HERE.parent / "acquire.py"))
F, C, APP = NATIVE["F"], NATIVE["C"], NATIVE["APP"]


def passive(a, lookup, sites, key, previous, reverse):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[lookup[u]] = 321 if u in (p, h, d) else 1
    opening = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    first = {"F": (2, 0), "V": (1, 2), "Y": (0, 2), "W": (0, 1)}[key[0]]
    doses = {
        8: {lookup[u]: n for u, n in zip((f, y), first, strict=True) if n},
        16: {lookup[s if key[1] == "S" else x]: 1},
    }
    grants = Counter()
    for v in doses.values():
        grants.update(v)
    b = C["reserve"](F["Settlement"](opening), dict(grants))
    bills = {}
    last = 0
    marker = 3 + list(a.priority[lookup[p]]).index(lookup[h])
    for t in (8, 16, 24, 32, 128):
        b.advance(limit=2 * (t - last), reverse=reverse)
        assert b.words(lookup[p]).tolist().count(marker) == t
        assert all(b.debit[lookup[u]] == 3 * t for u in (p, d, h))
        if t in doses:
            C["advance_reserved"](b, doses[t], limit=0)
        else:
            bills[str(t)] = APP["purchase"](b, lookup, (p, d))
        last = t
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for observed, expected in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(observed, expected)
    words, _, loss = F["capture"](b, {})
    assert previous["record"] == dict(words=words, loss=loss)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    assert previous["marks"]["X"] == marks
    return bills


def acquire():
    labs = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for lab, sites in zip(labs, APP["SITES"], strict=True):
        assert tuple(lab["sites"]) == sites
        a, lookup = F["REG"]["register"](base, ids, readers=(sites[4], sites[1]))
        out = {}
        for key, previous in lab["runs"].items():
            if key.endswith("0"):
                assert not previous["bills"]
                for reverse in (False, True):
                    bills = passive(a, lookup, sites, key, previous, reverse)
                    assert out.setdefault(key, bills) == bills
                print(sites[0], key, flush=True)
        yield dict(sites=sites, bills=out)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(list(acquire()), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "passive.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
