"""Check a source tick train and transfer it without pricing the tested arrows."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "clocks.py"))
HAND = LAB["HAND"]
add, reduce = HAND["add"], HAND["reduce"]
SOURCE = {5, 14, 31, 50, 73}
LOCAL = SOURCE | {0, 3, 71, 77, 100, 102, 106, 139, 143}


def archive():
    source, pairs, _ = LAB["archive"]()
    raw = decompress((HERE / "ticks.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "2cccb3e009d52b97019a9f082b0b871f0b90eb2d61060ba3e427974a9caf6fe8"
    doubled, reports = json.loads(raw)
    assert set(doubled) == {f"{i}-{i}" for i in LAB["TEST"]["BUYERS"]}
    cases = pairs | doubled
    assert len(cases) == 102 and cases.keys() == reports.keys()
    return source, cases, reports


def calibrate(words, edges, ticks):
    train = [(x, y) for x, y in edges if x[0] in SOURCE and y[0] in SOURCE]
    path, root, basis = HAND["forest"](words, train)
    assert len(ticks) == 20
    first = add(path[ticks[1]], path[ticks[0]], -1)
    for x, y in pairwise(ticks):
        assert root[x] == root[y]
        assert not reduce(add(add(path[y], path[x], -1), first, -1), basis)
    for width in (2, 3):
        assert not reduce({(50, -width): 1}, basis)


def samples(words, rc, edges, mark, traces, reports):
    incoming = defaultdict(dict)
    for x, y in edges:
        assert x[0] not in incoming[y]
        incoming[y][x[0]] = x
    # Observe 50 at 77, then read 77 at 106 on a matched copy.
    # At 143 read the report of 50 directly.
    for u, left, right, route in ((106, 26, 46, (77, 50)), (143, 16, 24, (106, 77, 50))):
        for i in range(left, right+1):
            end = rc.get((u, i))
            if end is None or HAND["width"](words, end) != 1:
                continue
            if words[u][end[1]] != (1, route[0]):
                continue
            if u == 106:
                credit, _ = mark(106, i, 77, traces[0])
                reported, _ = mark(77, credit, 50, reports["77"])
            else:
                reported, _ = mark(143, i, 50, reports["143"])
            walk = [end]
            for t in route:
                x = incoming[walk[-1]].get(t)
                if x is None:
                    break
                walk.append(x)
            yield u, i, rc[50, reported], tuple(reversed(walk)) if len(walk) > len(route) else ()


def charge(words, walk):
    return {(x[0], -HAND["width"](words, x)): 1
            for x in walk[:-1] if HAND["width"](words, x) > 1}


def check(source, tag, record, reports):
    w, pred, succ, rc, edges, mark = LAB["registered"](source, tag, record)
    ticks = sorted(x for (u, _), x in rc.items() if u == 50)[:20]
    calibrate(w, edges, ticks)
    rows = list(samples(w, rc, edges, mark, record["traces"], reports))
    withheld = {pair for _, _, _, walk in rows for pair in pairwise(walk)}
    train = [(x, y) for x, y in edges if x[0] in LOCAL and y[0] in LOCAL
             and (x, y) not in withheld]
    _, _, transfer = HAND["forest"](w, train)

    # Check the result independently against all arrows and the complete order.
    path, root, basis = HAND["forest"](w, edges)
    offsets = {x: 10000*sum(v for (_, j), v in f.items() if j >= 0) for x, f in path.items()}
    assert all(root[x] == root[y] and offsets[y]-offsets[x] == 10000 for x, y in edges)
    ordered = LAB["LAB"]["LAB"]["ordered"]
    ordered(pred, succ, offsets, root)
    scale = add(path[ticks[1]], path[ticks[0]], -1)
    assert not reduce(add(scale, LAB["ROUND"], -1), basis)

    origin = {}
    counts = Counter()
    stops = {}
    for u, i, tick, walk in rows:
        number = ticks.index(tick)
        if u not in origin:
            assert walk and i == (26 if u == 106 else 16)
            origin[u] = i, number, charge(w, walk)
        first, zero, latency = origin[u]
        observed = number-zero
        gap = LAB["gap"](w, rc, path, root, u, first, i)
        if walk:
            assert tick == walk[0]
            assert not reduce(add(charge(w, walk), latency, -1), transfer)
        else:
            assert i not in ((26, 27, 46) if u == 106 else (16, 18, 24))
            assert len(tag.split("-")) == 2
            if tag == "0-0":
                assert (u, i, observed) in ((106, 41, 13), (143, 22, 7))
        expected = observed if walk else observed+1
        assert not reduce(add(gap, scale, -expected), basis)
        counts[u, bool(walk)] += 1
        stops[u, i] = observed
    if tag in ("0-12-50", "0-12-71"):
        # The path still works outside the calibrated train, but its source skips ticks.
        j, credit, elapsed, observed = ((42, 140, 39, 35) if tag.endswith("-50")
                                        else (34, 129, 26, 25))
        at = rc[143, j]
        assert mark(143, j, 50, reports["143"]) == (credit, at)
        for t in (106, 77, 50):
            (at,) = [x for x, y in edges if y == at and x[0] == t]
        assert at == rc[50, credit]
        all_ticks = sorted(x for (u, _), x in rc.items() if u == 50)
        assert all_ticks.index(at)-all_ticks.index(rc[50, 79]) == observed
        assert mark(143, 16, 50, reports["143"])[0] == 79
        interval = LAB["gap"](w, rc, path, root, 143, 16, j)
        assert not reduce(add(interval, scale, -elapsed), basis)
    assert (stops[106, 27], stops[143, 18]) == (2, 3)
    return counts, (stops[106, 46], stops[143, 24])


def main():
    source, cases, reports = archive()
    counts = Counter()
    for tag, record in cases.items():
        score, spans = check(source, tag, record, reports[tag])
        counts.update(score)
        m = record["traces"][0][9]
        assert m == (61 if "50" in tag.split("-") else 60)
        predicted = (79-m, 71-m)
        if tag == "71-71":
            assert (m, spans) == (60, (19, 10))
            assert record["traces"][1][12] == 17
        else:
            assert spans == predicted
    assert counts == {(106, True): 625, (143, True): 498,
                      (106, False): 11, (143, False): 11}
    print("102 purchases.", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
