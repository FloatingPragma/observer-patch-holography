"""Use a common source to predict the exact receipts accompanying a reply."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ANS = run_path(str(HERE / "answer.py"))
LAB = ANS["LAB"]
EDGE = run_path(str(HERE.parents[4] / "openRSI/switch/transit/intake/dial/edge.py"))
WIDTH = ANS["HAND"]["width"]
OPTIONS = {(-1, 0, 1): (51, (54, 112)), (-1, -1, 0): (52, (108, 112)),
           (-1, -1, -1): (52, (112,))}


def menu():
    return [f"{i}-{j}-50" for i, j in combinations((0, 5, 12, 14, 25, 27, 31, 44, 46), 2)]


def control(src, cases, key):
    w, row = LAB["LAB"]["panel"](src, cases[key], 0, tuple(map(int, key.split("-"))))
    pred, _, rc, edges, _ = EDGE["expanded"]((w, row))
    return w, pred, rc, set(edges)


def lookup(data):
    _, _, rc, edges = data
    prev = defaultdict(set)
    credit = {x: j for (u, j), x in rc.items() if u == 14}
    for x, y in edges:
        prev[y].add(x)

    def back(u, i, depth):
        if (u, i) not in rc:
            return None
        layer = {rc[u, i]}
        for _ in range(depth):
            layer = {x for y in layer for x in prev[y]}
        marks = layer & credit.keys()
        return credit[marks.pop()] if len(marks) == 1 else None

    return back


def choose(w, rc, back):
    for depth in (81, 85):
        credits = tuple(back(233, j, depth) for j in (3, 4, 5))
        if None in credits:
            continue
        entries = [rc[14, i] for i in credits]
        if all(WIDTH(w, x) == 3 and w[14][x[1]] == (1, 31) for x in entries):
            return depth, credits
    return None


def forecast(data):
    w, _, rc, _ = data
    back = lookup(data)
    picked = choose(w, rc, back)
    if picked is None:
        return None, None, None
    depth, credits = picked
    m = credits[-1]

    def predict(n):
        reports = tuple(back(81, j, n) for j in (49, 50, 51))
        if None in reports:
            return None
        return OPTIONS.get(tuple((x > m)-(x < m) for x in reports))

    return predict(depth+6), predict(depth), picked


def outcome(data):
    w, _, rc, edges = data
    route = [(233, 5), (186, 13), (145, 19), (186, 14), (149, 20), (112, 37)]
    if not all((rc.get(x), rc.get(y)) in edges for x, y in zip(route, route[1:])):
        return None
    stops = [i for (u, i), y in rc.items() if u == 81 and (rc[112, 37], y) in edges]
    if len(stops) != 1:
        return None
    j, = stops
    end = rc[81, j]
    return j, tuple(t for _, t in w[81][end[1]+1-WIDTH(w, end):end[1]+1])


def dial(data, picked):
    if not picked:
        return None
    w, _, rc, _ = data
    depth, credits = picked
    groups = sorted(i for u, i in rc if u == 14)
    a, b, c = [groups.index(i) for i in credits]
    train = sorted((x, y) for x, y in ANS["past"](data, (233, 5))
                   if 233 not in (x[0], y[0]))
    gap, _ = ANS["price"](w, rc, train, True)
    one, two, three = credits
    return (b-a, c-a), (gap(14, one, two), gap(14, one, three))


def timing(data):
    w, _, rc, _ = data
    if (233, 6) not in rc:
        return None, None
    active = ANS["past"](data)
    if not all((rc.get(x), rc.get(y)) in active for x, y in ANS["LINKS"]):
        return None, None
    if any(WIDTH(w, rc[t]) != 1 for pair in ANS["LINKS"] for t in pair):
        return None, None
    outside = sorted((x, y) for x, y in active if 233 not in (x[0], y[0]))
    result = []
    for signed in (False, True):
        read, _ = ANS["price"](w, rc, outside, signed)
        end, total = read(186, 11, 13), read(186, 9, 12)
        result.append((total-end, total) if end and total else None)
    return tuple(result)


def run():
    src, cases, _ = LAB["archive"]()
    rows, *_ = ANS["archive"]()
    controls = {k: control(src, cases, k) for k in menu()}
    guesses = {k: forecast(d) for k, d in controls.items()}
    encoded = json.dumps(guesses, sort_keys=True).encode()
    assert sha256(encoded).hexdigest() == "18bef35b666ce359c291a727463e7ed7175959b8173024efe8de45f27139ab72"
    raw = decompress((HERE / "meeting.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "b056c6cfd99c12b252c0fcf4227f65455c592f2e665b0690389cfdba40e484aa"
    records = json.loads(raw)
    assert records.keys() == controls.keys()
    answers, misses, spans = Counter(), {}, Counter()
    for key, record in records.items():
        data = ANS["panel"](rows, "B/0/02/"+key, record)
        ANS["possible"](data)
        predicted, same, picked = guesses[key]
        actual = outcome(data)
        assert actual and same is None
        answers[actual] += 1
        if actual != predicted:
            assert predicted is None
            misses[key] = actual
        reference = dial(controls[key], picked)
        check, signed = timing(data)
        assert signed is None
        if reference:
            measured, calibrated = reference
            assert calibrated == measured
            if check:
                assert measured == check
            spans[bool(check)] += 1
        else:
            assert check == (5, 7)
    assert answers == {(52, (108, 112)): 18, (51, (54, 112)): 11,
                       (52, (112,)): 6, (50, (112,)): 1}
    assert misses == {"5-31-50": (51, (54, 112)), "5-46-50": (51, (54, 112)),
                      "14-31-50": (52, (108, 112)), "31-44-50": (50, (112,))}
    assert spans == {True: 9, False: 24}
    print("32/36 exact meetings. Best constant 18. Same depth 0. Nine paired interval checks.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
