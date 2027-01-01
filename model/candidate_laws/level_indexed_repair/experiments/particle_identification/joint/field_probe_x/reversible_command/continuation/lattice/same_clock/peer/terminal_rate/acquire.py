"""Measure P's reports to H in free service and P's prices on disposable copies."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "two_returns" / "coprime"
A = run_path(str(BASE / "acquire.py"))
F = A["F"]
DEVICE = A["A"]["DEVICE"]


def assay(b, ids, sites, u, dose):
    p, h, s, t, x = sites
    cp = DEVICE["clone"](b, ids, space=128, roster=sites)
    cp.front = np.pad(cp.front, ((0, 0), (0, 128)))
    lab = DEVICE["Lab"](cp, ids)
    active = (t,) if u == t else (s, x)
    assert all(cp.stock[ids[v]] == 1 for v in (s, t, x))
    initial = cp.credit + cp.debit
    lab.funds(u, dose)
    while any(cp.stock[ids[v]] > 1 for v in active):
        for v in active:
            if cp.stock[ids[v]] > 1:
                lab.command([ids[v]])
    assert all(cp.stock[ids[v]] == 1 for v in (s, t, x))
    if dose == 24:
        assert all(cp.hand[ids[v]] == b.hand[ids[v]] for v in active)
    return dict(posts=lab.pages(initial), bill=A["A"]["purchase"](cp, ids, (p,)))


def trial(a, ids, sites, offset, reverse, row):
    p, h, s, t, x = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h) else 1
    hand = np.zeros_like(a.hand)
    hand[ids[t]] = offset
    b = F["Settlement"](
        replace(a, stock=stock, hand=hand, mask=np.zeros_like(a.mask), sources=[])
    )
    b.advance(limit=32, reverse=reverse)
    assert (
        b.words(ids[p]).tolist().count(3 + list(b.priority[ids[p]]).index(ids[h])) == 16
    )
    tests = {
        key: assay(b, ids, sites, u, dose)
        for key, u, dose in (
            ("base", t, 0),
            ("first", t, 1),
            ("second", t, 2),
            ("X", x, 24),
            ("T", t, 24),
            ("S", s, 24),
        )
    }
    b.advance(reverse=reverse)
    assert b.settled
    for field, want in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(field, want)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    assert dict(chart=chart, words=words, loss=loss) == row["run"]
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return dict(marks=marks, tests=tests)


def acquire(lab):
    p, h, s, t, x = lab["sites"]
    base, lookup, _ = F["OPT"]["DRIVE"]["mount"](lab["width"], 1, "flight", "V-first")
    a, ids = F["REG"]["register"](base, lookup, readers=(p, h))
    result = {}
    for offset in (0, 1):
        key = str(offset)
        for reverse in (False, True):
            shot = trial(a, ids, lab["sites"], offset, reverse, lab["runs"][key])
            assert result.setdefault(key, shot) == shot
        print(p, offset, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    labs = json.loads(decompress((BASE / "books.json.gz").read_bytes()))
    raw = json.dumps(
        [acquire(lab) for lab in labs], sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "prices.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
