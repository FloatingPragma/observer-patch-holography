"""Count distinct joint histories from the signed books before and after Z buys the answer."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[1]
R = run_path(str(BASE / "read.py"))
H, load = R["H"], R["load"]
ALL = tuple(product(range(3), repeat=2))
EARLY = {(0, 0): -1, (0, 1): 1, (1, 0): 1, (1, 1): -1}
CYCLE = {(0, 1): 1, (0, 2): -1, (1, 0): 1, (1, 1): -1, (2, 0): -1, (2, 2): 1}


def histories():
    panel = load(H["JOBS"] / "jobs.json.gz")["5"]
    archive = load(BASE.parent / "books.json.gz")["specimens"]
    surveys = load(BASE / "books.json.gz")
    geometry = load(R["G"]["HERE"] / "books.json.gz")["5"]
    z = panel["z"]
    vertex = [z, *panel["roster"][str(z)]["doors"]]
    assert vertex == geometry["landmarks"]
    rows, areas, checks = {}, set(), set()
    for key, trials in panel["cases"].items():
        for mode, trial in trials.items():
            book = H["J"]["tapes"](trial["frames"])
            pair = tuple(
                H["OLD"]["R"]["meter"](book[h], h, u, panel["roster"])
                for h, u in zip(panel["writers"], panel["hubs"], strict=True)
            )
            cell = tuple(
                2 if t == "L" else int(b) for t, b in zip(mode, key[:2], strict=True)
            )
            assert pair == tuple(int(c == 1) for c in cell)
            request = trial["request"]
            first = H["OLD"]["R"]["pickup"](request["first"], panel, pair)
            inc, second = H["J"]["report"](
                panel, request["pooled"], pair, panel["roster"]
            )
            assert inc[-1] == panel["ack"] and inc.count(panel["ack"]) == 1
            end = 17 + len(inc)
            assert (
                end == 20 + sum(pair)
                and first + second == 29 + 15 * pair[0] + 21 * pair[1]
            )
            if mode in ("EE", "LL"):
                name = key + " " + mode
                checks.add(name)
                assert archive[name]["report"] == {
                    k: trial[k] for k in ("frames", "request")
                }
                paid = surveys[name]
                sender, receiver, debit, credit, _, arrival = paid["ticket"]
                assert (int(sender), int(receiver), arrival) == (panel["ack"], z, end)
                words = H["J"]["tapes"]([request["first"], request["pooled"]])
                assert paid["prefix"] == {str(h): t.hex() for h, t in words.items()}
                assert (words[panel["ack"]][-1], words[z][-1]) == (debit, credit)
                assert debit // 8 == credit // 8
                areas.add(R["geometry"](paid["survey"], geometry))
            cuts = R["pasts"](trial, panel, end)
            record = cuts[17], cuts["ack"], pair, end
            assert rows.setdefault(cell, record) == record
    assert (
        checks == set(archive) == set(surveys) and len(checks) == 8 and len(areas) == 1
    )
    assert set(rows) == set(ALL)
    print("Eight acknowledgement surveys, work area and volume", *areas.pop())
    return rows, panel["writers"], panel["hubs"], vertex


def partition(rows, extract):
    groups = {}
    for k, r in rows.items():
        groups.setdefault(extract(r), set()).add(k)
    return {frozenset(g) for g in groups.values()}


def inspect(rows, writers, donors, vertex):
    pair = partition(rows, lambda r: r[2])
    for i, region in ((0, writers), (1, vertex), (1, vertex[1:]), (1, vertex[:1])):
        assert (
            partition(rows, lambda r: tuple(r[i].get(h, b"") for h in region)) == pair
        )
    for i in (0, 1):
        # Each donor and its writer together reproduce a side from their own words.
        for j, (h, w) in enumerate(zip(donors, writers, strict=True)):
            assert partition(rows, lambda r: (r[i][h], r[i][w])) == {
                frozenset(k for k in ALL if k[j] == a) for a in range(3)
            }
        assert len(partition(rows, lambda r: tuple(sorted(r[i].items())))) == 9
        for h in set().union(*(r[i] for r in rows.values())):
            if i and h == vertex[0]:
                continue
            # The word at each observer depends on at most one side.
            assert any(
                all(
                    rows[k][i].get(h) == rows[other][i].get(h)
                    for k in ALL
                    for other in ALL
                    if k[j] == other[j]
                )
                for j in (0, 1)
            )


def test(rows, menu, change, expected):
    assert set(change) <= set(menu)
    for j in (0, 1):
        assert all(
            sum(v for k, v in change.items() if k[j] == a) == 0 for a in range(3)
        )
    for i in (0, 1):
        delta = Counter()
        for k, v in change.items():
            for event, n in R["inventories"](rows[k][i]).items():
                delta[event] += v * n
        assert all(n == 0 for n in delta.values())
    by_pair = Counter(rows[k][2] for k in menu)
    d = tuple(by_pair[p] for p in sorted(by_pair))
    assert d == expected and sum(d) == len(menu)
    tangent = tuple(
        sum(v for k, v in change.items() if rows[k][2] == a) for a in sorted(by_pair)
    )
    assert tangent == (-1, 1, 1, -1)
    assert tuple(
        sum(v for k, v in change.items() if rows[k][3] == a) for a in (20, 21, 22)
    ) == (-1, 2, -1)
    assert d[1] == d[2]  # the score is a function of Z's date
    ratio = F(d[0] * d[3], d[1] * d[2])
    print(len(menu), "records, completions", d, "entropy slope ln", ratio)
    return ratio


def check():
    rows, writers, donors, vertex = histories()
    inspect(rows, writers, donors, vertex)
    assert test(rows, [*EARLY, (2, 2)], EARLY, (2, 1, 1, 1)) == 2
    assert test(rows, ALL[:-1], EARLY, (3, 2, 2, 1)) == F(3, 4)
    assert test(rows, CYCLE, CYCLE, (3, 1, 1, 1)) == 3
    assert test(rows, ALL, CYCLE, (4, 2, 2, 1)) == 1
    for side in (0, 1):
        assert Counter(k[side] for k in CYCLE) == {i: 2 for i in range(3)}
    print(
        "Equal individual laws through Z[17]. Only Z distinguishes the change locally at acknowledgement."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
