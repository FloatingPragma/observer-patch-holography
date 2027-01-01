"""The latest receipt on any earlier observer's clock that can have reached 7."""
from bisect import bisect_right
from collections import Counter, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "payer.py"))
BASE = next(d for d in HERE.parents if (d / "SPEC.md").exists())
SWITCH = run_path(str(BASE / "openRSI/switch/contact.py"))
DIGEST = "c9f25e3b4281a5735c2ad76fd204f7a4c206e72583410d38f20cf3a70ce42485"
PEERS = "0144e51a0e40de90a572d8e1e029327d3e1e160862def2f287b2cae41e388d57"


def histories(row, base):
    # Use the team's independent matching of door ordinals. End each causal
    # past at a specified receipt of 7 instead of at a receipt of 16.
    g = SWITCH["Payments"](row["all"], base["roster"], base["opening"], base["sink"])
    start = base["opening"]["7"][2]
    size, active = Counter(), set()
    assert len(g.receipts[7]) == 266-start
    readings = P["R"]["credits"](row["7"]["events"])
    for tick in range(255, 267):
        todo = deque([(7, g.receipts[7][tick-start-1])])
        while todo:
            v, end = todo.popleft()
            active.add(v)
            n = bisect_right(g.receipts[v], end)
            if n > size[v]:
                todo.extend(g.parents[v][size[v]:n])
                size[v] = n
        assert size[7] == tick-start
        assert size[54]+base["opening"]["54"][2] == readings[tick]["latestForeignCredit"]
        yield tick, size.copy(), active.copy()


def along(row, base, path):
    """Credit of path[0] carried by the latest possible chain ending on 7's 265."""
    g = SWITCH["Payments"](row["all"], base["roster"], base["opening"], base["sink"])
    i = g.receipts[7][265-base["opening"]["7"][2]-1]
    for u, v in reversed(list(zip(path, path[1:]))):
        k = bisect_right(g.receipts[v], i)
        i = next(j for peer, j in reversed(g.parents[v][:k]) if peer == u)
    return base["opening"][str(path[0])][2] + bisect_right(g.receipts[path[0]], i)


def check():
    archive = P["load"]("paths", DIGEST)
    peers = P["load"]("other", PEERS)
    opening = SWITCH["read"](SWITCH["TRAFFIC"] / "books.json.gz", SWITCH["BOOKS"])
    counts = Counter()
    for name, panels in archive.items():
        base = opening[name]
        for label, cases in panels.items():
            groups = {}
            ends = {}
            for key, row in cases.items():
                z = int(key[0])
                ends[key] = {}
                for t, x, active in histories(row, base):
                    ends[key][t] = x, active
                    for u, result in [(104, 88-3*z), (176, 42-2*z)]:
                        book = peers[str(u)][name][label][key]["7"]
                        receipt = P["R"]["credits"](book["events"])[t]
                        assert x[u] > 0
                        assert receipt["latestForeignCredit"] == x[u]+base["opening"][str(u)][2]
                        if t == 265:
                            assert receipt["latestForeignCredit"] == result
                            prior = book["events"][:book["events"].index(receipt)]
                            P["R"]["identical"](groups, u, (book["prefix"], prior))
                            counts[u] += 1
                if not z:
                    path = (176, 137, 104, 75, 54, 33, 16, 7)
                    assert along(row, base, path) == 42
                    assert along(row, base, path[2:]) == 88
            for t in range(255, 267):
                x, left = ends["0/0"][t]
                y, right = ends["1/1"][t]
                assert left == right
                diff = {u: x[u]-y[u] for u in left if x[u] != y[u]}
                expected = {} if t < 262 else {81: -1} if t < 265 else {
                    75: 1, 104: 3, 137: 4, 176: 2, 223: 1}
                assert diff == expected
                counts["cuts"] += 1
    assert counts == {104: 48, 176: 48, "cuts": 144}
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
