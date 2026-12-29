"""Compare ordinary inner notebooks with the uniform stock-four solution."""

from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCAL = run_path(str(HERE / "read.py"))


def distance_to_boundary(graph):
    distance = {u: 0 for u, neighbours in graph.items() if len(neighbours) < 3}
    pending = deque(distance)
    while pending:
        u = pending.popleft()
        for v in graph[u]:
            if v not in distance:
                distance[v] = distance[u] + 1
                pending.append(v)
    assert len(distance) == len(graph)
    return distance


def source_turns(stock, hand, turns):
    issued = []
    for _ in range(turns):
        count = min(3, max(0, stock - 1))
        sides = [(hand + i) % 3 for i in range(count)]
        issued.append(sides)
        hand = (hand + count) % 3
        stock += 3 - count
    return issued


def run():
    root = LOCAL["load"](HERE / "books.json.gz")
    front = LOCAL["load"](HERE.parent / "books.json.gz")
    graph = LOCAL["INFO"]["working_chart"](root["sources"])
    distance = distance_to_boundary(graph)
    assert distance[str(front["source"])] == 12
    cuts = 0
    checked = 0
    for site, raw in front["increments"].items():
        sizes = bytes.fromhex(raw)
        limit = min(len(sizes), distance[site])
        checked += limit > 0
        cuts += limit
        assert sizes[:limit] == bytes([3]) * limit
        words = bytes.fromhex(front["marked"][site])
        for half in range(limit):
            codes = sorted(b % 8 for b in words[3 * half : 3 * half + 3])
            assert codes == ([0, 1, 2] if int(site) % 2 == half % 2 else [3, 4, 5])
    assert (checked, cuts) == (1807, 15125)

    s, u = root["sites"]["S"], root["sites"]["U"]
    assert root["charts"][s]["out"][0] == u and (distance[s], distance[u]) == (6, 7)
    settings = root["extremes"] | root["held"]
    for key, row in settings.items():
        n, hand = map(int, key.split("/"))
        visits = source_turns(n, hand, 4)
        for site in (s, u):
            words = bytes.fromhex(row["raw"][site])
            lengths = bytes.fromhex(row["increments"][site])
            offset = 0
            for t in range(distance[site]):
                measured = [w % 8 for w in words[offset : offset + lengths[t]]]
                offset += lengths[t]
                if t % 2 == 0 and site == s:
                    assert measured == visits[t // 2]
                elif t % 2 == 0:
                    slots = root["charts"][u]["incoming"]
                    assert measured == [
                        3 + i
                        for i, payer in enumerate(slots)
                        if payer != s or 0 in visits[t // 2]
                    ]
                else:
                    assert sorted(measured) == ([0, 1, 2] if site == u else [3, 4, 5])
    print(
        "Ordinary stock-four solution verified on 15,125 service cuts at 1,807 receivers."
    )
    print(
        "Six source-stock/door controls match inside the closed neighbourhoods of S and U."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
