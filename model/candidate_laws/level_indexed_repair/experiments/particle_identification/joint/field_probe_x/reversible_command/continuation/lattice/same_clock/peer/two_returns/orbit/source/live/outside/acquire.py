"""Record a passive clock at a third receiver through the two-pulse test."""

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
A = run_path(str(HERE.parent / "acquire.py"))
F, C = A["F"], A["C"]


def paid(a, ids, sites, q, cmd, reverse):
    p, h, d, _, _, f, _ = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h, d) else 1
    home = ids[f]
    stock[home] += q
    opening = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    b = C["reserve"](F["Settlement"](opening), {home: 2})
    door = 3 + list(a.priority[home]).index(ids[p])
    old = 0
    x, y = map(int, cmd)
    for t, amount in ((32, x), (64, y), (104, 2 - x - y)):
        b.advance(limit=2 * (t - old), reverse=reverse)
        assert b.words(home).tolist().count(door) == t and b.words(home)[-1] < 3
        if amount:
            C["advance_reserved"](b, {home: amount}, limit=0)
        old = t
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for arr, expected in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(arr, expected)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return dict(words=words, loss=loss, marks=marks), chart


def experiments():
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for sites, w, initial, g in zip(
        A["A"]["APP"]["SITES"], (663001, 1728335), (1, 0), (65, 67), strict=True
    ):
        u = sites[0 if initial else 2]
        a, lookup = F["REG"]["register"](base, ids, readers=(u, w))
        runs, chart = {}, {}

        def save(key, run, new):
            assert runs.setdefault(key, run) == run
            for i, doors in new.items():
                assert chart.setdefault(i, doors) == doors

        for delta in range(3):
            save(str(delta), *A["release"](a, lookup, sites, initial, g + delta, False))
        for q, cmd in product(range(8), ("00", "10", "01", "11")):
            for reverse in (False, True):
                save(f"{q}{cmd}", *paid(a, lookup, sites, q, cmd, reverse))
            if cmd == "11":
                print(w, q, flush=True)
        yield dict(sites=sites, w=w, u=u, chart=chart, runs=runs)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record creates a new archive.")
    path = HERE / "books.json.gz"
    raw = json.dumps(
        list(experiments()), sort_keys=True, separators=(",", ":")
    ).encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
