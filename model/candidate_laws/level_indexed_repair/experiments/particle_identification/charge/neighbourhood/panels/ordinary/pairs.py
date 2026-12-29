"""Test addition of clock readings on every pair and a separate cycle control."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "check.py"))
infer, credits = reader["infer"], reader["credits"]


def addition(graph, h, donations, total):
    exits = {u: infer.spread(h[u], n) for u, n in total.items()}
    incoming = credits(graph, exits)
    if any(n != donations.get(u, 0) + incoming[u] for u, n in total.items()):
        return "imbalance"
    final = {u: graph[u][(h[u] + n - 1) % 3] for u, n in total.items() if n}
    # Each chain must end at a collector.
    while final:
        seen = set()
        u = next(iter(final))
        while u in final:
            seen.add(u)
            u = final.pop(u)
        if u in seen:
            return "cycle"
    return "add"


def check_control(graph):
    h = dict(zip(sorted(graph), map(int, "12120122210012100020110101210202220000"), strict=True))
    trials = infer.book(HERE / "cycle.json.gz")
    totals = []
    for g, actual in zip(([21], [32], [21, 32]), trials, strict=True):
        f = infer.predict(graph, h, g)
        assert [list(f[u]) for u in sorted(graph)] == actual
        totals.append(Counter({u: sum(n) for u, n in f.items()}))
    x, y, joint = totals
    assert addition(graph, h, Counter([21, 32]), {u: x[u] + y[u] for u in graph}) == "cycle"
    assert x + y == joint + Counter([21, 32])
    assert [row.total() for row in totals] == [49, 5, 52]
    assert all(graph[u][(h[u] + x[u] + y[u] - 1) % 3] == v for u, v in [(21, 32), (32, 21)])
    print("21 and 32: 49 + 5 separate issues, 52 jointly")


def main():
    spheres = infer.book(HERE / "spheres.json.gz")
    archive = infer.book(HERE / "pairs.json.gz")
    assert len(archive) == 2
    for case, data in zip(spheres[:2], archive, strict=True):
        graph = {int(u): r for u, r in case["graph"].items()}
        assert case["reports"] == data["reports"]
        start, doors = infer.decode(graph, 0, data["reports"][0])
        assert (start, doors) == infer.decode(graph, 1, data["reports"][1])
        singles = {}
        counts = Counter()
        sources = sorted(graph)
        tests = [(u,) for u in sources] + list(combinations(sources, 2))
        assert len(tests) == 741
        for g, actual in zip(tests, data["counts"], strict=True):
            f = infer.predict(graph, doors, g)
            assert [list(f[u]) for u in sources] == actual
            issues = {u: sum(f[u]) for u in sources}
            if len(g) == 1:
                singles[g[0]] = issues
                continue
            x, y = [singles[u] for u in g]
            total = {u: x[u] + y[u] for u in sources}
            status = addition(graph, doors, Counter(g), total)
            overlap = any(x[u] and y[u] for u in sources)
            assert (status == "add") == (total == issues)
            counts[overlap, status] += 1
        affected = 372 if case["varied"] else 632
        assert counts == {(True, "imbalance"): affected, (False, "add"): 703 - affected}
        print(case["varied"], counts)
        if not case["varied"]:
            check_control(graph)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
