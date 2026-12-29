"""Read the exterior return, its paid rescue and the original capture prices."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
ORDER = runpy.run_path(str(HERE.parent / "read.py"))
BASE, decode = ORDER["BASE"], ORDER["decode"]
LEVELS = runpy.run_path(str(HERE.parents[3] / "cyclic/levels/read.py"))


def priced(row, arm):
    sites, roster = arm["sites"], arm["roster"]
    results = []
    for u in sites[6:12]:
        records = row["panels"][str(u)]
        assert len(records) == 3
        costs = {}
        for j, (cost, door, v, receipt) in enumerate(records):
            assert door == (records[0][1] + j) % 3 and cost == records[0][0] + j
            assert roster[str(u)][0][door] == v and roster[str(v)][1][receipt - 3] == u
            assert 3 <= receipt < 6
            costs[sites.index(v)] = cost
        assert len(costs) == 3
        results.append(costs)
    return results


def single(attempt, roster):
    code, words = attempt
    if code == 8:
        assert not words
        return None
    assert code == 0
    edges, credits = decode(words, roster)
    [edge] = edges.elements()
    assert credits == Counter([edge[1]])
    return edge


def geometry(large):
    graph, _, rings = LEVELS["fixtures"](1)
    big, roster = large["sites"], large["roster"]
    counts = Counter()
    for ring, rim in rings:
        for turn in range(6):
            rotated = ring[turn:] + ring[:turn]
            outside = rim[turn:] + rim[:turn]

            def corresponding(i, index):
                orders = roster[str(big[6 + i])][0], graph[outside[i]]
                phase = orders[1].index(rotated[i]) - orders[0].index(big[i])
                return orders[1][(orders[0].index(big[index]) + phase) % 3]

            bridge, gate = corresponding(2, 16), corresponding(3, 19)
            dest = graph[bridge][(graph[bridge].index(outside[2]) + 1) % 3]
            assert dest in graph  # the second payee works even when the bridge misses
            counts[dest == gate] += 1
    assert counts == {True: 168, False: 84}
    return counts


def main():
    data = BASE["load"](HERE / "books.json.gz")
    survey = BASE["load"](HERE.parent / "continuation.json.gz")
    saved = BASE["load"](HERE.parent / "thresholds.json.gz")
    assert set(data) == {"1", "1-rotated", "202"}
    paths = {
        "202": (33363974, 33363971, 33360900, 33360900, 33360903),
        "1": (41, 56, 49, 57, 48),
        "1-rotated": (48, 55, 50, 50, 11),
    }
    original = {}
    benchmark = survey["202"]
    for level, controls in data.items():
        for setting, arm in controls.items():
            sites, roster, cases = arm["sites"], arm["roster"], arm["cases"]
            h, p, q, c = (sites[i] for i in (8, 16, 19, 9))
            t = int(setting)
            doors = roster[str(p)][0]
            dest = doors[(doors.index(h) + t) % 3]
            if t == 1:
                assert (h, p, dest, q, c) == paths[level] and len(cases) == 7
            else:
                assert (dest != q) and set(cases) == {"A"}
            for name, row in cases.items():
                history = [ORDER["histories"](arm, tape) for tape in row["science"]]
                costs = priced(row, arm)
                assert original.setdefault(name, (history, costs)) == (history, costs)
                if name in ("A", "B", "AB", "BA"):
                    order = {"A": "34", "B": "43", "AB": "34", "BA": "43"}[name]
                    count = len(name)
                    reference = benchmark["records"][order]["science"][:count]
                    assert history == [
                        ORDER["histories"](benchmark, tape) for tape in reference
                    ]
                    assert costs == priced(
                        {"panels": saved["202"][order][count - 1]}, benchmark
                    )
                    if level in ("1", "202"):
                        assert (
                            row["science"]
                            == survey[level]["records"][order]["science"][:count]
                        )
                        assert row["panels"] == saved[level][order][count - 1]
                occupied = {
                    "A": {2, 3},
                    "B": {2, 4},
                    "AB": {1, 2, 3, 4},
                    "BA": {1, 2, 3, 4},
                    "candidate": {3},
                    "reference": {2},
                    "quiet": set(),
                }[name]
                assert [min(x.values()) for x in costs] == [
                    2 - int(i in occupied) for i in range(6)
                ]
                credit = sum(
                    sum(not paid for paid, _ in stage.get(9, ())) for stage in history
                )
                assert credit == int(name in ("A", "AB", "BA", "candidate"))
                for before, _ in row["attempts"]:
                    assert single(before, roster) is None
                actual = [single(after, roster) for _, after in row["attempts"]]
                live = 2 in occupied
                assert actual == [
                    (h, p) if live else None,
                    (p, dest) if live else None,
                    (q, c) if live and dest == q else None,
                ]
                if actual[-1] is None:
                    assert single(row["recovery"], roster) == (q, c)
                else:
                    assert not row["recovery"]
            if t == 1:
                print(
                    level,
                    "A capture, outward payment and turn:",
                    (h, p, dest),
                    "original candidate clock",
                    1 + int(dest == q),
                    "gate reply price",
                    2 - int(dest == q),
                )
    assert len(original) == 7
    geometry(data["202"]["1"])
    print(
        "All original capture and price comparisons agree. 168/252 oriented Level 1 mountings contain the exterior contact."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
