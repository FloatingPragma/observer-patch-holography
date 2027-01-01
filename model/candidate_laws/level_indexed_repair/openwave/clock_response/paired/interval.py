"""Three commands on the original two mounts. Verify all final stocks and payments."""

from pathlib import Path
from runpy import run_path
from itertools import product
import json
import gzip
import sys

HERE = Path(__file__).resolve().parent
SRC = run_path(str(HERE / "fixed.py"))
A, F, C, np, replace = (SRC[u] for u in ("A", "F", "C", "np", "replace"))


def trial(a, ids, sites, q, sequence, reverse):
    p, h, d, s, x, f, y = sites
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
    b = C["reserve"](F["Settlement"](opening), {ids[f]: 12, ids[y]: 12})

    def code(u, v):
        return 3 + list(a.priority[ids[u]]).index(ids[v])

    def decision(t):
        groups = bytes(b.words(ids[p]).tolist()).split(bytes(range(3)))[1:]
        assert len(groups) == t + 5 and all(code(p, h) in group for group in groups)
        for u, v in ((h, p), (p, h), (f, p)):
            assert b.words(ids[u]).tolist().count(code(u, v)) == t + 5
        stream = [int(code(p, f) in group) for group in groups]
        high, low = (3, 0, 1), (1, 4, 3)
        r = stream[t - 1 : t + 3].index(0)
        if r:
            return high[r - 1]
        old = stream[t - 25 : t - 21].index(0)
        return low[old - 1 if old else sum(stream[:36]) // 3 % 3]

    doses = []
    for j, cmd in enumerate(sequence):
        b.advance(limit=132 if not j else 48, reverse=reverse)
        yshare = decision(61 + 24 * j) if cmd == "A" else 2
        doses.append(yshare)
        C["advance_reserved"](b, {ids[f]: 4 - yshare, ids[y]: yshare}, limit=0)
    b.advance(limit=48, reverse=reverse)
    decision(133)
    C["advance_reserved"](b, dict(b.remaining), reverse=reverse)
    assert b.settled and not b.remaining
    for v, w in zip((b.stock, b.hand, b.sent), b.expected, strict=True):
        assert np.array_equal(v, w)
    chart = {}
    words, _, loss = F["capture"](b, chart)
    marks = [b.front[i, : b.credit[j]].tolist() for i, j in enumerate((0, b.a.bea))]
    return chart, dict(words=words, loss=loss, marks=marks, doses=doses)


def acquire():
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for sites in A["SITES"]:
        p, h, _, _, _, _, y = sites
        a, lookup = F["REG"]["register"](base, ids, readers=(y, h))
        lab = dict(sites=sites, chart={}, runs={})
        for q, seq in product(range(24), ("AAA", "AAI", "AIA")):
            chart, run = trial(a, lookup, sites, q, seq, bool(q % 2))
            for u, v in chart.items():
                assert lab["chart"].setdefault(u, v) == v
            lab["runs"][f"{q}.{seq}"] = run
            print(p, q, seq, run["doses"], flush=True)
        yield lab


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    raw = json.dumps(list(acquire()), sort_keys=True, separators=(",", ":")).encode()
    if len(sys.argv) == 2:
        with Path(sys.argv[1]).open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress((HERE / "interval.json.gz").read_bytes()) == raw
