"""Receipt and single-surplus checks for a released unit at each of 73 homes."""

from collections import Counter, defaultdict, deque
from itertools import pairwise
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "program.py"))
old = lab["previous"]
chart, working = lab["chart"], lab["working"]
CONTRASTS = [
    ("W", "T", 3),
    ("TT", "LR", 0),
    ("U", "B", 2),
    ("D", "B", -1),
    ("UD", "BB", 1),
    ("UUD", "BBB", 3),
    ("UDD", "BBB", 0),
]


def read_route(cut, home, words, reverse):
    """A single grant on a settled bank has one spender until its first vacancy."""
    occupied, ready = cut[:2]
    assert home in occupied
    u = home
    h = {}
    path = [u]
    seen = defaultdict(bytearray)
    while u in occupied:
        k = h.get(u, ready.get(u, 0))
        h[u] = (k + 1) % 3
        v = chart(u)[k]
        assert u not in old["distant"] and v not in old["distant"]
        seen[u].append(k)
        if working(v):
            seen[v].append(3 + old["incoming"](v, reverse).index(u))
        path.append(v)
        u = v
    assert {str(i): word.hex() for i, word in seen.items()} == words
    cut_after = (occupied | ({u} if working(u) else set()), ready | h)
    return tuple(path), cut_after


def prices(labels, indices):
    """Every edge fixes one difference. Propagate prices and detect inconsistent cycles."""
    graph = defaultdict(list)
    for i in indices:
        left, right, delta = CONTRASTS[i]
        a, b = labels[left], labels[right]
        graph[b].append((a, delta))
        graph[a].append((b, -delta))
    value = {}
    for start in graph:
        if start in value:
            continue
        value[start] = 0
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v, d in graph[u]:
                w = value[u] + d
                if v in value and value[v] != w:
                    return None
                if v not in value:
                    value[v] = w
                    queue.append(v)
    return value


def routes(mode, data, shot):
    base = old["start"](mode, shot["launch"])
    reverse = mode == "opposite"
    starts = {}
    result = {}
    assert data.keys() == lab["programs"].keys()
    for key, (early, probes) in data.items():
        cut, _, _ = old["replay"](base, lab["programs"][key], early, reverse)
        if key in ("U", "B"):
            starts[key] = cut
        assert len(probes) == len(lab["homes"]) == 73
        result[key] = {
            home: read_route(cut, home, probes[str(home)], reverse)[0]
            for home in lab["homes"]
        }
    left, right = (starts[key] for key in ("U", "B"))
    assert left[0] == right[0]
    assert {
        u
        for u in left[1].keys() | right[1].keys()
        if left[1].get(u, 0) != right[1].get(u, 0)
    } == {lab["C"]}
    return result


def current(path):
    totals = Counter()
    for a, b in pairwise(path):
        edge = (min(a, b), max(a, b))
        totals[edge] += 1 if a < b else -1
    return Counter({k: n for k, n in totals.items() if n})


def check_one(mode, run):
    catches = {k: [row[i][-1] for i in lab["homes"]] for k, row in run.items()}
    assert catches["B"] == catches["U"] and catches["BB"] == catches["UD"]
    sensitive = {h for h in lab["homes"] if run["U"][h] != run["B"][h]}
    assert sensitive == {32674321, 32674323, 32674326, 33360908}
    face = (32674321, 32674416, 32674377, 33360944, 33360993, 33360904, 32674321)
    assert all(v in chart(u) for u, v in pairwise(face))
    for h in sensitive:
        net = current(run["U"][h])
        net.subtract(current(run["B"][h]))
        assert net == current(face)
        assert current(run["UD"][h]) == current(run["BB"][h])
    ordered, counts, stops = ([], [], [])
    for home in lab["homes"]:
        labels = {k: v[home] for k, v in run.items()}
        if prices(labels, range(7)) is not None:
            ordered.append(home)
        if prices({k: len(v) - 1 for k, v in labels.items()}, range(7)) is not None:
            counts.append(home)
        if labels["W"][-1] != labels["T"][-1]:
            stops.append(home)
    assert ordered == [32674321, 32674326] and counts == [32674321] and len(stops) == 32
    assert [
        len(run[k][lab["C"]]) - 1 for k in ("W", "T", "TT", "LR", "B", "U", "D")
    ] == [2, 8, 2, 20, 8, 6, 18]
    positive = 32676894
    assert run["TT"][positive] == run["LR"][positive] == run["T"][positive]
    assert run["T"][positive] == (positive, 32676891)
    assert all(run[k][positive] == run["T"][positive] for k in ("U", "D", "B"))
    if mode == "pulse":
        assert run["W"][positive] == (
            positive,
            32676889,
            32676866,
            32676889,
            32676876,
            32670739,
        )
    print(
        mode,
        len(sensitive),
        "changed paths, no changed U/B terminal, 32 W/T terminal contrasts.",
    )


def continued(mode, series, first, shot):
    reverse = mode == "opposite"
    base = old["start"](mode, shot["launch"])
    completed = {}
    for name in ("B", "U"):
        early, probes = first[name]
        setup, _, _ = old["replay"](base, lab["programs"][name], early, reverse)
        completed[name] = {}
        for label, rounds in series[name].items():
            home_text, rule = label.split("/")
            origin = int(home_text)
            assert rounds[0] == probes[str(origin)]
            cut = setup[:2]
            home = origin
            stops = []
            for words in rounds:
                path, cut = read_route(cut, home, words, reverse)
                stops.append(path)
                if rule == "catch":
                    home = path[-1]
            if rule == "catch":
                assert not working(stops[-1][-1])
            else:
                assert rule == "home" and len(stops) == 18
            completed[name][label] = stops
    reports = []
    for home, expect in [(32674321, 5), (32674323, 18), (32674326, 3), (33360908, 5)]:
        for rule in ("home", "catch"):
            a, b = (completed[name][f"{home}/{rule}"] for name in ("U", "B"))
            first_diff = next(
                (
                    j
                    for j, (x, y) in enumerate(zip(a, b, strict=True), 1)
                    if x[-1] != y[-1]
                ),
                None,
            )
            if rule == "catch":
                assert len(a) == len(b) and first_diff is None
                assert a[1] == b[1] and a[2] != b[2]
                reports.append(len(a))
            else:
                assert first_diff == expect
    print(mode, "catch exposures", reports)


def main():
    shots = lab["source"]["r"]["load"](lab["zero"].parent / "parts.json.gz")
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    follow = json.loads(gzip.decompress((HERE / "follow.json.gz").read_bytes()))
    assert (
        data.keys()
        == shots.keys()
        == follow.keys()
        == {"empty", "local", "opposite", "pulse"}
    )
    for mode, rows in data.items():
        run = routes(mode, rows, shots[mode])
        check_one(mode, run)
        continued(mode, follow[mode], rows, shots[mode])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
