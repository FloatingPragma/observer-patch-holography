"""Two periods from a single saturated payer. Purchase jobs only on disposable copies."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
F = A["F"]
MOUNTS = ((5, 7317592, 7317599, 7317581, 7317571), (7, 167772, 167763, 167749, 167775))


def trial(a, ids, sites, offset, reverse, bids):
    p, h, s, t, x = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h) else 1
    hand = np.zeros_like(a.hand)
    hand[ids[t]] = offset
    b = F["Settlement"](
        replace(a, stock=stock, hand=hand, mask=np.zeros_like(a.mask), sources=[])
    )
    bills = {}
    if bids:
        door = 3 + list(b.priority[ids[p]]).index(ids[h])
        last = 0
        for g in (*range(24, 49), 49, 53, 59, 67, 71, 72, 89, 96):
            b.advance(limit=2 * (g - last), reverse=reverse)
            assert b.words(ids[p]).tolist().count(door) == g
            bills[str(g)] = A["purchase"](b, ids, (p,))
            last = g
    b.advance(reverse=reverse)
    assert b.settled
    for field, want in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(field, want)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return dict(chart=chart, words=words, loss=loss), marks, bills


def acquire(width, p, h, s, t):
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](width, 1, "flight", "V-first")
    rev = {i: u for u, i in ids.items()}

    def others(u):
        return [rev[i] for i in base.near[ids[u]] if i != base.sink and rev[i] != p]

    (x,) = others(s)
    assert not others(t) and others(x) == [s]
    sites = (p, h, s, t, x)
    runs = {}
    for key, pair in (("XH", (x, h)), ("PT", (p, t)), ("PS", (p, s))):
        a, lookup = F["REG"]["register"](base, ids, readers=pair)
        for offset in (0, 1):
            row = runs.setdefault(str(offset), dict(marks={}))
            for reverse in (False, True):
                shot, marks, bills = trial(
                    a, lookup, sites, offset, reverse, key == "XH"
                )
                assert row.setdefault("run", shot) == shot
                assert row["marks"].setdefault(key, marks) == marks
                if bills:
                    assert row.setdefault("bills", bills) == bills
        print(width, sites, key, flush=True)
    return dict(width=width, sites=sites, runs=runs)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    raw = json.dumps(
        [acquire(*m) for m in MOUNTS], sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
