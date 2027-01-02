"""An earlier report distinguishes two return ratios. Check only matched books."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "compare.py"))
HAND, TEST = LAB["HAND"], LAB["TEST"]
add, reduce = HAND["add"], HAND["reduce"]
READERS = {31, 50, 73, 77, 102, 106, 139, 143}
ROUND = HAND["CUT"]["ROUND"]


def archive():
    raw = decompress((HERE / "clocks.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "2b43f79ad6150be2d7ab3a801a67614f825ebe28ff53d1e47eb72c9047b8b279"
    cases, controls = json.loads(raw)
    menu = (0, 5, 12, 14, 25, 27, 29, 31, 44, 46)
    assert set(cases) == {f"{a}-{b}-{c}" for a, b in combinations(menu, 2) for c in (50, 71)}
    assert set(controls) == {"29-50", "29-29-50", "29-29-29", "0-12"}
    source = json.loads(decompress((HERE.parents[1] / "source.json.gz").read_bytes()))
    return source[LAB["SOURCE"]["B"]], cases, controls


def registered(source, tag, record):
    words, row = LAB["panel"](source, record, 0, tuple(map(int, tag.split("-"))))
    pred, succ, rc, edges = TEST["register"]((words, row))

    def mark(u, k, v, trace):
        event, _ = LAB["interval"](words, row, u, k)
        past = TEST["R"]["reached"](pred, event)
        count = sum(words[t][j][0] for t, j in past if t == v)
        assert count
        answer = row["start"][str(v)][0] + count
        assert answer == trace[k - row["start"][str(u)][0] - 1]
        return answer, event

    return words, pred, succ, rc, edges, mark


def gap(words, rc, path, root, u, i, j):
    x, y = rc[u, i], rc[u, j]
    assert root[x] == root[y]
    assert HAND["width"](words, x) == HAND["width"](words, y) == 1
    assert words[u][x[1]] == words[u][y[1]]
    return add(path[y], path[x], -1)


def measure(source, tag, record):
    w, pred, succ, rc, edges, mark = registered(source, tag, record)
    one, two = record["traces"]
    m, start = mark(106, 35, 77, one)
    later, event = mark(106, 38, 143, two)
    assert m == (61 if tag.endswith("-50") else 60)
    assert later == 78-m and start[1] < event[1]
    near, far = rc[106, 46], rc[143, 24]
    # Exploratory timing control, identified after scoring the forecast.
    delivered, at = mark(106, 46, 143, two)
    assert at == near and delivered == m-37
    past = [TEST["R"]["reached"](pred, t) | {t} for t in (near, far)]
    assert all(start in events for events in past)
    assert (far in past[0]) == (m == 61)

    intervals = [(106, 26, 27), (143, 16, 18), (106, 26, 46), (143, 16, 24)]
    expected = [2, 3, 79-m, 71-m]
    path, root, basis = HAND["forest"](w, edges)
    # Verify a strictly ordered time assignment before inferring any equalities.
    offsets = {x: 10000*sum(v for (_, j), v in f.items() if j >= 0) for x, f in path.items()}
    assert all(root[x] == root[y] and offsets[y]-offsets[x] == 10000 for x, y in edges)
    LAB["LAB"]["ordered"](pred, succ, offsets, root)
    for spec, n in zip(intervals, expected, strict=True):
        assert not reduce(add(gap(w, rc, path, root, *spec), ROUND, -n), basis)

    # Recompute the relative prices without either station defining R.
    both = past[0] | past[1]
    keep = [(x, y) for x, y in edges if x in both and y in both
            and x[0] in READERS and y[0] in READERS]
    path, root, basis = HAND["forest"](w, keep)
    scale = gap(w, rc, path, root, *intervals[0])
    for spec, n in zip(intervals[1:], expected[1:], strict=True):
        f = gap(w, rc, path, root, *spec)
        assert not reduce(add(add(f, f), scale, -n), basis)
    # Only use the arrows ending in the past of the indicated event.
    # Their membership is read retrospectively from the complete signed books.
    def forced(events, i):
        links = [(x, y) for x, y in keep if x in events and y in events]
        p, r, b = HAND["forest"](w, links)
        ref = gap(w, rc, p, r, *intervals[i])
        span = gap(w, rc, p, r, *intervals[i+2])
        return not reduce(add({k: (i+2)*v for k, v in span.items()}, ref, -expected[i+2]), b)

    assert forced(past[0], 0)
    assert not forced(past[1], 1)
    return w[106][:start[1]+1], (m, later, *expected[2:])


def control(source, tag, record):
    w, _, _, rc, edges, mark = registered(source, tag, record)
    traces = record["traces"]
    pair = tuple(tuple(mark(79, i, v, t)[0] for i in (29, 30, 31))
                 for v, t in zip((54, 52), traces, strict=True))
    path, root, basis = HAND["forest"](w, edges)
    price = gap(w, rc, path, root, 79, 29, 31)
    start, end = rc[79, 29], rc[79, 31]
    adj = defaultdict(list)
    for x, y in edges:
        adj[x].append(y)
    paths = {start: (79,)}
    queue = [start]
    for v in queue:
        for u in adj[v]:
            route = paths[v] + (u[0],)
            if u not in paths:
                paths[u] = route
                queue.append(u)
            assert len(paths[u]) == len(route)
    route = paths[end]
    n, rem = divmod(len(route)-1, 2)
    assert not rem and not reduce(add(price, ROUND, -n), basis)
    return pair, route


def controls(source, records):
    starts = (79, 110, 79, 52)
    ends = (33, 52, 79)
    same = ((53, 53, 56), (49, 49, 52))
    expected = {
        "29-50": (same, starts + ends),
        "29-29-50": (same, starts + (35, 52) + ends),
        "29-29-29": (((54, 54, 56), same[1]), starts + ends),
        "0-12": (((53, 53, 57), same[1]), starts + (33, 54) + ends),
    }
    for tag, record in records.items():
        assert control(source, tag, record) == expected[tag]


def hand():
    """Three different next payees at equal proposed durations on earlier grants."""
    count = 0
    for stage in range(3):
        for priority, _, _, data, _ in LAB["trials"](stage):
            if priority:
                continue
            words, _ = data
            _, _, rc, edges = TEST["register"](data)
            if stage == 2:
                edges = [(x, y) for x, y in edges if 215 not in (x[0], y[0])]
            path, root, basis = HAND["forest"](words, edges)
            for i, j, payee in ((26, 27, 77), (38, 41, 139), (41, 43, 143)):
                f = gap(words, rc, path, root, 106, i, j)
                assert not reduce(add(f, ROUND, -2), basis)
                for k, v in ((i, 139), (j, payee)):
                    at = rc[106, k][1]
                    assert words[106][at:at+2] == ((1, 77), (0, v))
            count += 1
    assert count == 50


def main():
    source, cases, tests = archive()
    controls(source, tests)
    hand()
    answers = Counter()
    prefixes = set()
    for tag, record in cases.items():
        word, result = measure(source, tag, record)
        answers[result] += 1
        prefixes.add(word)
    assert len(prefixes) == 1
    assert answers == {(61, 17, 18, 10): 45, (60, 18, 19, 11): 45}
    print("90 transfers. One prefix. Four detour controls.", dict(answers))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
