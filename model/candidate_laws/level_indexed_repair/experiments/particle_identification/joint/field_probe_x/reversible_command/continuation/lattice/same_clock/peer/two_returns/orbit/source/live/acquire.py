"""Two native commands on the same opening, with no change in funding."""

from gzip import compress, decompress
from hashlib import sha256
import json
import sys
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
F, C = A["F"], A["C"]


def release(a, ids, sites, q, g, reverse):
    p, h, d, _, _, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h, d) else 1
    stock[ids[f]] += q
    opening = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    give = {ids[f]: 1}
    b = C["reserve"](F["Settlement"](opening), give.copy())
    b.advance(limit=2 * g, reverse=reverse)
    code = 3 + list(a.priority[ids[f]]).index(ids[p])
    assert b.words(ids[f]).tolist().count(code) == g and b.words(ids[f])[-1] < 3
    C["advance_reserved"](b, give, limit=0)
    b.advance(reverse=reverse)
    assert b.settled and not b.remaining
    for arr, expect in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(arr, expect)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[k, : b.credit[i]].tolist() for k, i in enumerate((0, b.a.bea))]
    return dict(words=words, loss=loss, marks=marks), chart


def experiments():
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for sites, q, g in zip(A["APP"]["SITES"], (1, 0), (65, 67), strict=True):
        a, lookup = F["REG"]["register"](base, ids, readers=(sites[6], sites[1]))
        first = None
        runs = []
        for date in (g, g + 1):
            run, chart = release(a, lookup, sites, q, date, False)
            assert (run, chart) == release(a, lookup, sites, q, date, True)
            if runs:
                assert first == chart
            first = chart
            runs.append(run)
        yield sites, q, g, chart, runs


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record creates a new archive.")
    path = HERE / "shift.json.gz"
    raw = json.dumps(
        list(experiments()), sort_keys=True, separators=(",", ":")
    ).encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
