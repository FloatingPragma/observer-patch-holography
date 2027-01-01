"""Price one full turn at S and T on disposable copies either side of intake."""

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
DEVICE = A["A"]["DEVICE"]


def quote(b, ids, sites):
    p, h, s, t, x = sites
    cp = DEVICE["clone"](b, ids, space=8, roster=[p, s, t, x])
    cp.front = np.pad(cp.front, ((0, 0), (0, 8)))
    lab = DEVICE["Lab"](cp, ids)
    origin = cp.credit + cp.debit
    requests = []
    for u in (s, t):
        i = ids[u]
        need = []
        for _ in range(3):
            bit = int(cp.stock[i] == 1)
            need.append(str(bit))
            lab.funds(u, bit)
            lab.command([i])
        assert cp.hand[i] == b.hand[i] and cp.stock[i] == 1
        requests.append("".join(need))
    return dict(requests=requests, jobs=lab.pages(origin))


def measure(a, ids, sites, offset, reverse, row):
    p, h, s, t, x = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h) else 1
    hand = np.zeros_like(a.hand)
    hand[ids[t]] = offset
    b = F["Settlement"](
        replace(a, stock=stock, hand=hand, mask=np.zeros_like(a.mask), sources=[])
    )
    hcode = 3 + list(b.priority[ids[p]]).index(ids[h])
    rates = []
    b.advance(limit=46, reverse=reverse)
    for g in range(24, 96):
        assert b.words(ids[p]).tolist().count(hcode) == g - 1
        before = quote(b, ids, sites)
        b.advance(limit=1, reverse=reverse)
        assert b.credit[ids[t]] == g
        after = quote(b, ids, sites)
        rates.append([before, after])
        b.advance(limit=1, reverse=reverse)
    b.advance(reverse=reverse)
    assert b.settled
    for field, want in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(field, want)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    assert dict(chart=chart, words=words, loss=loss) == row["run"]
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    assert marks == row["marks"]["PS"]
    return rates


def acquire(lab):
    p, h, s, t, x = lab["sites"]
    base, lookup, _ = F["OPT"]["DRIVE"]["mount"](lab["width"], 1, "flight", "V-first")
    a, ids = F["REG"]["register"](base, lookup, readers=(p, s))
    result = {}
    for offset in (0, 1):
        key = str(offset)
        for reverse in (False, True):
            rates = measure(a, ids, lab["sites"], offset, reverse, lab["runs"][key])
            assert result.setdefault(key, rates) == rates
            print(p, offset, reverse, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    labs = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    raw = json.dumps(
        [acquire(lab) for lab in labs], sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "prices.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
