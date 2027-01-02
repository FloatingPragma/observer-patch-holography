"""Opening 1486. Flat range suprema and held grant controls on all eight books."""

from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("corridor.py")))
BASE, MENU, legs = P["BASE"], P["MENU"], P["legs"]
LINKS = {(19, 8), (8, 21), (21, 38), (38, 23), (23, 10), (10, 3), (3, 8), (40, 23)}


def controls():
    sky = Path(__file__).resolve().parents[3] / "experiments/tidal_shape/registration/sky"
    grant = run_path(str(sky / "grant.py"))
    raw = decompress((sky / "grant.jsonl.gz").read_bytes())
    assert sha256(raw).hexdigest() == grant["DIGEST"]
    rows = [json.loads(line) for line in raw.splitlines()]
    assert [tuple(row[:6]) for row in rows] == list(grant["cases"]())
    return rows


def bracket(books, reverse):
    """Eliminate 8. Use only receipts that exist at both ends."""
    a, b = legs(books, 19, 8), legs(books, 8, 19)
    c, d = legs(books, 8, 21), legs(books, 21, 8)
    arrivals = [v for _, v in a]
    departures = [u for u, _ in b]
    fwd, back = set(), set()
    for j, m in c:
        h = bisect_right(arrivals, j)
        if h and a[h-1][0]:
            fwd.add((a[h-1][0], m))
    for m, j in d:
        h = bisect_left(departures, j)
        if m and h < len(b):
            back.add((b[h][1], m))
    assert max(3*i-2*j for i, j in fwd) == -2-reverse
    assert min(3*i-2*j for i, j in back) == -1
    if reverse:
        k, m = min((i, j) for i, j in fwd
                   if (i, j-1) in back and (i+2, j+2) in back)
        assert 3*k-2*m == -3
        n = len(b)
        for j in (1, k-1, k+2, n-1):
            assert min(v for h, v in a if h == j) <= next(v for v, h in b if h == j+1)
        r = Q(501, 500)
        assert 3*Q(335, 1000) > r*r
        h = n-2-k
        lower = r*r*(r**(h-1)-r)/(1-r**(-h))
        assert lower > Q(k-1, k-3) + Q(1, 500)
    else:
        k, m = P["select"](a, b, c, d)
        assert 3*k-2*m == -2
    return k, m


def calendars(books, reverse):
    """Each internal transfer has one issue date. Check three schedules together."""
    sizes = Counter()
    consumed = Counter()
    for u, book in books.items():
        for v in book:
            if v < 0:
                sizes[u, -v] += 1
    # Number the transfers consecutively.
    n = 0
    issued = {}
    for key, size in sizes.items():
        issued[key] = range(n, n+size)
        n += size
    assert {(i, j) for i, j in issued if j != 42} == LINKS | {(v, u) for u, v in LINKS}
    after = [[] for _ in range(n)]
    degree = [0]*n
    fixed = {}
    for u, book in books.items():
        prev = None
        count = 0
        for v in book:
            receipt = int(v > 0)
            key = (v, u) if receipt else (u, -v)
            e = issued[key][consumed[u, v]]
            consumed[u, v] += 1
            spoke = int(receipt and (u in (19, 21) or v in (19, 21)))
            dt = (1+reverse)*spoke
            if prev is not None:
                after[prev].append((e, old_dt-dt, 2+old_receipt-receipt, old_spoke-spoke))
                degree[e] += 1
            if receipt:
                count += 1
                if u in (19, 21):
                    date = 12*count if u == 19 else 8*count-6
                    fixed[e] = (date-2*reverse*(u == 21)-dt, 5000*date-1, date-spoke)
            prev, old_dt, old_receipt, old_spoke = e, dt, receipt, spoke
    for (u, v), series in issued.items():
        assert len(series) == consumed[u, -v]
        if v != 42:
            assert len(series) == consumed[v, u]
    ready = [e for e in range(n) if not degree[e]]
    high = [-10000]*n
    small = [-10000]*n
    common = [-10000]*n
    for e in ready:
        if e in fixed:
            x, y, z = fixed[e]
            assert high[e] <= x and small[e] <= y and common[e] <= z
            high[e], small[e], common[e] = x, y, z
        for f, a, b, c in after[e]:
            high[f] = max(high[f], high[e]+a)
            small[f] = max(small[f], small[e]+b)
            common[f] = max(common[f], common[e]+c)
            degree[f] -= 1
            if not degree[f]:
                ready.append(f)
    assert len(ready) == n
    return n-sum(len(seq) for (i, j), seq in issued.items() if j == 42)


def check():
    t, c, u = [BASE[k] for k in "TCU"]
    panels = (t["records"](), c["records"](), u["records"](t),
              MENU["PANEL"]["records"](), controls())
    sizes = (384, 64, 256, 288, 12)
    total = [0, 0]
    for panel, rows in enumerate(panels):
        seen = Counter()
        for row in rows:
            reverse = row[0]
            books = BASE["decode"](row)
            k, m = bracket(books, reverse)
            seen[reverse, k, m] += 1
            total[0] += sum(map(len, books.values()))
            total[1] += calendars(books, reverse)
        assert sum(seen.values()) == sizes[panel]
        assert sum(v for (rev, _, _), v in seen.items() if rev) == sizes[panel]//2
        starts = ((22, 36), (26, 40), (28, 44), (22, 30, 42, 56), (22, 36))
        assert seen == {(rev, i+rev, (3*i+2)//2+2*rev): sizes[panel]//(2*len(starts[panel]))
                        for i in starts[panel] for rev in (False, True)}
        print(panel, sizes[panel], "passed all three calendars", flush=True)
    assert total == [3859716, 1425668]
    print(*total, "signed entries and internal transfers including controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
