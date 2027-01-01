"""Identify the spacing and forecast a fifth reading using four integer volumes."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
OLD = HERE.parents[1] / "interval_clock"


DIGESTS = {
    "4": "3a5f146b99e4877aae5de57cc59e9c59925dddd85cdc8265beeeaf3a9955f0dc",
    "202": "ad50808d6576af03366ad743b86cbf9bff99cff70a5e08689ab91efa972f4b87",
    "3": "df92051740bb6b61d07b25eca6f8ca9e557b61edfea73ae65f524d3844b9238f",
    "thin": "70166d5c6143f4fd811da2d6a0396ac150e7e9af17b22d079850014e8d1a2334",
    "2": "5983fc30ff4ea69b2452857cf1580db8070eacbae253223455d7a5a1ef14704d",
}


def decode(samples):
    """No clock marks, contact or address information enter the inverse."""
    w, x, y, z = samples
    d3 = z-3*y+3*x-w
    if w <= 0 or d3 <= 0:
        return None
    h = 1
    while 36*h**3 < d3:
        h += 1
    if 36*h**3 != d3:
        return None
    mid, rem = divmod(y-2*x+w, 36*h*h)
    t = mid-h
    if rem or t <= 0:
        return None
    q, rem = divmod(6*(mid**3-t**3)-x+w, 12*h)
    if rem or q < 0:
        return None
    j, rem = divmod(w-6*t**3+12*q*t, 2)
    if rem:
        return None
    for r in range(isqrt(q), isqrt(4*q//3)+1):
        if r*r < q or 3*r*q-r**3 != j:
            continue
        disc = 4*q-3*r*r
        side = isqrt(disc)
        if side*side != disc or (side+r) % 2:
            return None
        a, b = (r+side)//2, (r-side)//2
        if t < r+a:
            return None
        end = t+4*h
        return (t, h, a, b), 6*end**3-12*q*end+2*j, (end-r, end+r)
    return None


def covers(book, u, credit):
    try:
        return book.past(u, credit)
    except AssertionError as error:
        if error.args and error.args[0][0] == "Missing prefix":
            return None
        raise


def columns(graph, root, dist):
    """Allow every stop and pace in the declared window. Retain all ties."""
    tables = [{}, {}]
    rings = R["rings"]
    left = rings(graph, root, 21)
    for u, r in dist.items():
        if not r:
            continue
        right = rings(graph, u, 21)
        widths = {v: d+right[v] for v, d in left.items() if v in right}
        sums = {}
        for n in range(r+1, 22):
            count = Counter({v: n+1-w for v, w in widths.items() if w <= n})
            sums[n] = (R["measure"](graph, count), 24*(sum(count.values())-len(count)))
        for t in range(r+1, 18):
            for h in range(1, (21-t)//4+1):
                for i, table in enumerate(tables):
                    sample = tuple(sums[t+j*h][i] for j in range(4))
                    table.setdefault(sample, set()).add((t, h, r, sums[t+4*h][i]))
    return tables


def column_score(stats, table, times, uneven, sums, r):
    stats["asked"] += 1
    if all(k in sums for k in uneven):
        stats["uneven"] += 1
        stats["false_accept"] += tuple(sums[k] for k in uneven) in table
    if any(k not in sums for k in times[:4]):
        stats["missing"] += 1
        return
    matches = table.get(tuple(sums[k] for k in times[:4]), set())
    if not matches:
        stats["refused"] += 1
        return
    dates = {m[:3] for m in matches}
    if len(dates) != 1:
        stats["ambiguous"] += 1
    else:
        stats["timed"] += 1
        stats["right"] += (times[0], times[1]-times[0], r) in dates
    if len(matches) > 1:
        stats["tied"] += 1
        return
    stats["answered"] += 1
    if times[4] in sums:
        stats["scored"] += 1
        stats["hit"] += sums[times[4]] == next(iter(matches))[3]


def trial(name):
    raw = gzip.decompress((OLD / ("books-"+name+".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[name]
    data = json.loads(raw)
    root = data["mounting"]["origin"]
    book = R["R"]["Books"](data)
    graph = R["neighbourhood"](book.graph)
    dist = R["rings"](graph, root, 4)
    tables = columns(graph, root, dist)
    results = [Counter(), Counter()]
    start = 3
    census = R["reader"](book, root, start)
    book.read(root)
    cuts = []
    for k in range(start, len(book.receipts[root])//3+1):
        past = covers(book, root, 3*k)
        if past is None:
            break
        cuts.append(past)
    stats = Counter()
    for u, r in sorted(dist.items()):
        if not r:
            continue
        bearing = R["bearing"](graph, dist, u)
        book.read(u)
        volumes, bare, central = {}, {}, {}
        for n in range(2*r, 2*r+14):
            if 3*(n+start) > len(book.receipts[u]):
                continue
            try:
                counts = census(u, n+start)
            except AssertionError as error:
                if error.args and error.args[0][0] == "Missing prefix":
                    continue
                raise
            volumes[n] = R["measure"](graph, counts)
            bare[n] = 24*(sum(counts.values())-len(counts))
            central[n] = counts[root]-1
        for t in (2*r, 2*r+1):
            for h in (1, 2, 3):
                stats["asked"] += 1
                times = [t+j*h for j in range(5)]
                uneven = [t, t+h, t+2*h+1, t+3*h+1]
                for st, table, sums in zip(results, tables, (volumes, bare), strict=True):
                    column_score(st, table, times, uneven, sums, r)
                if all(k in volumes for k in uneven):
                    stats["uneven"] += 1
                    stats["false_accept"] += decode([volumes[k] for k in uneven]) is not None
                if any(k not in volumes for k in times[:4]):
                    stats["missing"] += 1
                    continue
                pred = decode([volumes[k] for k in times[:4]])
                naive = decode([bare[k] for k in times[:4]])
                end = times[4]
                if naive is not None:
                    stats["bare"] += 1
                    stats["bare_hit"] += end in bare and naive[1] == bare[end]
                if pred is None:
                    stats["refused"] += 1
                    continue
                (clock, pace, a, b), fifth, bracket = pred
                stats["accepted"] += 1
                stats["time"] += (t, h) == (clock, pace)
                stats["sector"] += (a, b) == bearing
                if end not in volumes:
                    stats["unseen"] += 1
                    continue
                stats["scored"] += 1
                stats["hit"] += fifth == volumes[end]
                back = next((k for k, cut in enumerate(cuts) if cut.get(u, 0) >= 3*(start+end)), None)
                if back is None:
                    stats["no_return"] += 1
                    continue
                stats["returns"] += 1
                stats["both"] += (central[end], back) == bracket
    return stats, results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for key in DIGESTS:
        stats, alternatives = trial(key)
        print(key, dict(stats), *map(dict, alternatives), flush=True)
