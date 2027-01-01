"""Take the missing k=2 purchases on disposable copies of the two openings."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
KIT = run_path(str(HERE / "acquire.py"))
APP, F, C = (KIT[key] for key in ("APP", "F", "C"))


def probe(a, ids, sites, reverse, old):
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
    b = C["reserve"](F["Settlement"](opening), {ids[f]: 4})
    hmark = 3 + list(a.priority[ids[p]]).index(ids[h])
    last = 0
    bills = {}
    for t in (2, 5, *range(24, 33)):
        b.advance(limit=2 * (t - last), reverse=reverse)
        assert b.words(ids[p]).tolist().count(hmark) == t
        if t < 24:
            C["advance_reserved"](b, {ids[f]: 2}, limit=0)
        else:
            bills[str(t)] = APP["purchase"](b, ids, (p,))
        last = t
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    words, _, loss = F["capture"](b, {})
    assert {"words": words, "loss": loss} == old
    return bills


def acquire():
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    pulses = json.loads(decompress((HERE / "pulses.json.gz").read_bytes()))
    readings = {}
    for sites, lab in zip(APP["SITES"], pulses, strict=True):
        assert list(sites) == lab["sites"]
        a, lookup = F["REG"]["register"](base, ids, readers=(sites[4], sites[1]))
        for reverse in (False, True):
            bills = probe(a, lookup, sites, reverse, lab["runs"]["2"])
            assert readings.setdefault(str(sites[0]), bills) == bills
        print(sites[0], [v["requests"][0].count("1") for v in bills.values()])
    return readings


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record saves the initial bids.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "second_bids.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest())
