"""Check the chart and apply the finite excursion ceiling to the measured science counts."""

from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
books = run_path(str(HERE / "read.py"))


def limits():
    parent = books["load"](HERE.parents[1] / "books.json.gz")
    graph = {int(k): row[0] for k, row in parent["chart"].items()}
    sink = parent["sink"]
    # The excursion bound uses a reciprocal occurrence for every working door.
    # Stop on the first collecting door; no return edge there is traversed.
    assert sink not in graph and len(graph) == 638
    for u, exits in graph.items():
        assert len(exits) == 3
        for v in exits:
            assert v == sink or graph[v].count(u) == exits.count(v)
    distance = {u: 1 for u, exits in graph.items() if sink in exits}
    queue = deque(distance)
    while queue:
        u = queue.popleft()
        for v in graph[u]:
            if v != sink and v not in distance:
                distance[v] = distance[u] + 1
                queue.append(v)
    assert set(distance) == set(graph)
    return graph, distance


def verify():
    records = books["audit"]()
    graph, distance = limits()
    archive = books["load"](HERE / "books.json.gz")
    homes = archive["homes"]
    assert distance[148] == 7 and {389, 390, 153}.isdisjoint({148})
    contrasts = {u: [0, 0, 0] for u in homes}
    for count, record in records.items():
        bypass, turned = (
            archive[arm][str(count)]["counts"] for arm in ("bypass", "issue")
        )
        for u, left, right in zip(homes, bypass, turned, strict=True):
            for j in range(3):
                contrasts[u][j] += right[j] - left[j]
                initial_issue = int(u == 389 and graph[u][j] == 390)
                assert abs(contrasts[u][j] + initial_issue) <= distance[u]
        delta = record["at148"][1] - record["at148"][0]
        assert delta == sum(contrasts[148]) and abs(delta) <= 3 * distance[148]
    return records, 3 * distance[148]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the measured bounds.")
    records, ceiling = verify()
    print("Largest permitted cumulative difference at observer 148:", ceiling)
    print("Measured receipts:", {n: r["at148"] for n, r in records.items()})
