"""Verify the clock comparisons, return deadlines and third-reader forecasts."""
from bisect import bisect_right
from collections import Counter
from itertools import accumulate, combinations, permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
records = run_path(str(HERE / "reports.py"))["records"]
D = run_path(str(HERE / "dates.py"))


def retained(word, stride):
    data = bytes.fromhex(word)
    stops = []
    n = 0
    for i, x in enumerate(data):
        if (x & 7) < 3:
            continue
        n += 1
        if stride == "intake":
            keep = i + 1 == len(data) or (data[i + 1] & 7) < 3
        else:
            keep = n % stride == 0
        if keep:
            stops.append(n)
    return stops


def sample(rec, stride):
    stops = [retained(word, stride) for word in rec["signed"]]
    return [([bisect_right(stops[i], a[k - 1]) for k in stops[0]],
             [bisect_right(stops[0], b[k - 1]) for k in stops[i]])
            for i, (a, b) in enumerate(rec["pairs"], 1)]


def fits():
    with (HERE / "fits.json").open() as f:
        return {(level, seed, reverse, tuple(group)): values
                for level, seed, reverse, group, values in json.load(f)}


def transfer(rec, saved):
    counts = Counter()
    key = rec["level"], rec["seed"], rec["reverse_priority"]
    for stride in (1, "intake", 2, 4, 8):
        views = sample(rec, stride)
        intervals = [D["spans"](*pair) for pair in views]
        for a, b in views:
            D["fit"](a, b)
            if stride == 1:
                counts["marks"] += len(a) + len(b)
            if stride == 8:
                D["complete"](a, b, list(range(0, 2 * len(a), 2)), 1)
        for i, j in combinations(range(3), 2):
            u, v = intervals[i], intervals[j]
            if D["enclosure"](u, v) and D["enclosure"](v, u):
                counts[stride] += 1
            elif stride == 1:
                check_fit(views, (i, j), saved.pop((*key, (i, j))))
                counts["fits"] += 1
        if stride == 1 and not counts[1]:
            group = (0, 1, 2)
            check_fit(views, group, saved.pop((*key, group)))
            counts["three"] += 1
    return counts


def check_fit(views, group, values):
    m = len(views[0][0])
    assert len(values) == m - 1 + len(group) and min(values) > 0
    dates = list(accumulate(values[:m - 1], initial=0))
    for k, r in zip(group, values[m - 1:], strict=True):
        D["complete"](*views[k], dates, r)


def returns(rec):
    out = Counter()
    for (a, b), rank in zip(rec["pairs"], rec["rank"], strict=True):
        deadlines = [x + 8 + rank for x in b]
        for (p, q, j), deadline in zip(D["spans"](a, b), deadlines, strict=True):
            assert p < q
            if q <= len(a):
                assert q <= deadline
                out["arrived"] += 1
                out["sharp", rank] += q == deadline
            else:
                assert len(a) <= p + 5
                out["absent"] += 1
    return out


def resolution(rec):
    out = Counter()
    for step in (8, 9):
        for phase in range(1, step + 1):
            fail = False
            for a, b in rec["pairs"]:
                central = a[phase - 1::step]
                outer = [max(0, (v + step - phase) // step) for v in b]
                spans = D["spans"](central, outer)
                m = len(central)
                if any(q - p > 2 for p, q, j in spans):
                    # These rows also exclude any other constant return
                    # when the centre has unit gaps.
                    assert any(q == p + 1 and p > 0 and q <= m for p, q, j in spans)
                    fail = True
                else:
                    D["complete"](central, outer, list(range(0, 2 * m, 2)), 1)
            out[step, fail] += 1
    for i, j in combinations(range(3), 2):
        u, v = [D["spans"](*rec["pairs"][k])[7::8] for k in (i, j)]
        if D["enclosure"](u, v) and D["enclosure"](v, u):
            out["sparse"] += 1
    return out


def predict(b, c, rank):
    """Lower and upper B credit in the past of each C credit."""
    return [(bisect_right(b, z - 8 - rank), bisect_right(b, z)) for z in c]


def third(rec):
    result = Counter()
    for (i, k), front in zip(permutations(range(3), 2), rec["cross"], strict=True):
        a, b = rec["pairs"][i]
        c = rec["pairs"][k][1]
        rank = rec["rank"][i]
        bounds = predict(b, c, rank)
        old = prev = 0
        for z, (low, high), x in zip(c, bounds, front, strict=True):
            assert 0 <= z - prev <= 5 and low <= x <= high and x >= old
            via = a[z - 1] if z else 0
            tighter = bisect_right(b, z - 8)
            assert low <= tighter <= via <= x
            result["resolved"] += tighter - low
            result["remaining"] += high - tighter
            result["tight_exact"] += tighter == high
            result["samples"] += 1
            result["exact"] += low == high
            result["late"] += via < x
            result["miss"] += x != high
            result["ties"] += high - low
            result["outside"] += len(b) - high
            result["inside"] += low
            for p in b[old:x]:
                assert p <= z <= p + 12 + rank
                assert z <= p + 12
                result["limit"] += z == p + 12
                result["arrived"] += 1
            old, prev = x, z
        result["absent"] += len(b) - old
    return result


def verify():
    saved = fits()
    groups = [Counter() for _ in range(3)]
    waits = [Counter() for _ in range(3)]
    scale = Counter()
    cross = Counter()
    for rec in records():
        block = rec["seed"] // 100 - 65
        waits[block].update(returns(rec))
        if block == 0:
            groups[rec["level"]].update(transfer(rec, saved))
        if block < 2:
            scale.update(resolution(rec))
        else:
            cross.update(third(rec))
    assert not saved
    return groups, waits, scale, cross


if __name__ == "__main__":
    for result in verify():
        print(result)
