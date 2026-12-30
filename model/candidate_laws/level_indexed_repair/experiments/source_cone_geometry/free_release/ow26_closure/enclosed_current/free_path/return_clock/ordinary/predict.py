"""Predict both ordinary flights from the original bids and source tickets."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
LAB = run_path(str(BASE / "predict.py"))
load = LAB["load_file"]
KEY = "202/2026"


def setup(key, source, dose):
    panel = load(BASE / "training.json.gz")[key]
    old = load(BASE.parent / "books.json.gz")[key]
    extra = load(BASE.parent / "projected/neighbours.json.gz")[key]
    roster = {int(h): row for h, row in panel["roster"].items()}
    sink = old["sink"]
    present, door = LAB["starting_survey"](panel, roster, sink)
    books = LAB["source_pages"](old, extra, source, dose)
    flow, paid = LAB["tickets"](books, roster, sink)
    received = Counter()
    for (_, h), n in flow.items():
        received[h] += n
    assert (set(received) | set(paid)) - {sink} <= present.keys()
    for h in present:
        present[h] += dose * (source == h) + received[h] - paid[h]
        door[h] = (door[h] + paid[h]) % 3
    assert set(present.values()) <= {0, 1}
    return books, roster, sink, present, door


def visits(route, home):
    """Just this home's local transactions. No position or step numbers."""
    return tuple((route[i-1] if i else None, route[i+1] if i+1 < len(route) else None)
                 for i, v in enumerate(route) if v == home)


def classify(routes):
    groups = defaultdict(list)
    for start, (prep, path) in routes.items():
        if 2 in prep or path.count(2) != 2 or 1 in path:
            continue
        length = path.index(2, 1)
        groups[visits(path, 2), length].append(start)
    pairs = []
    for (_, length), homes in groups.items():
        for h, k in combinations(sorted(homes), 2):
            if routes[h][1][:length+1] != routes[k][1][:length+1]:
                pairs.append((h, k, length))
    return sorted(h for group in groups.values() for h in group), sorted(pairs)


def predict():
    result = {}
    for source in (3, 7):
        _, roster, sink, present, door = setup(KEY, source, 96)
        sites = {}
        for h in sorted(present):
            if not present[h] or h == 2:
                continue
            prep = LAB["local_route"](h, roster, sink, present, door)
            assert prep[-1] != sink and not present[prep[-1]]
            changed = door | {u: (door[u]+n) % 3 for u, n in Counter(prep[:-1]).items()}
            path = LAB["local_route"](2, roster, sink, present | {prep[-1]: 1}, changed)
            sites[h] = [prep, path]
        assert len(sites) == 150
        eligible, pairs = classify(sites)
        if source == 3:
            assert len(eligible) == 135
            assert Counter(n for _, _, n in pairs) == {62: 1, 72: 1, 76: 1, 78: 1, 82: 13}
            timed = sorted({h for a, b, _ in pairs for h in (a, b)})
        else:
            assert len(eligible) == 139 and not pairs
            assert all(sites[h][1][:5] == [2, 9, 2, 11, 24 if h == 24 else 22]
                       for h in eligible)
            timed = [0, 24]
        result[str(source)] = {"paths": {str(h): row for h, row in sites.items()},
                               "timed": timed}
        print(source, len(eligible), len(pairs), timed)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first registration.")
    dest = HERE / "forecast.json"
    values = predict()
    if sys.argv[1:]:
        with dest.open("x") as stream:
            json.dump(values, stream, separators=(",", ":"), sort_keys=True)
            stream.write("\n")
    assert json.loads(dest.read_bytes()) == values
