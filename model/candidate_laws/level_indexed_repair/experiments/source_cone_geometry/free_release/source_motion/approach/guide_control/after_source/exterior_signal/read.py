"""Identify the separately commissioned request, motor and free signal in signed books."""

from bisect import bisect_left
from pathlib import Path
from fractions import Fraction as F
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "timed_circuit/read.py"))
OPT = LAB["OPT"]
M = LAB["PARENT"]["M"]
LOAD = LAB["load"]


def read(box):
    chart = box["roster"]
    ring = box["ring"]
    c = ring[0]
    rig = box["trials"]["ring"]
    v, relay, payer = (rig[k] for k in ("receiver", "relay", "payer"))
    assert box["trials"]["bypass"] == {}
    assert len(rig["fill"]) == len(set(rig["fill"])) and {25, c}.isdisjoint(rig["fill"])
    assert set(rig["trials"]) == {
        "off",
        "on",
        "drop",
        "fill",
        "quiet",
        "refill",
        "silent",
    }
    for arm, t in rig["trials"].items():
        drive = M["flight"](c, t["drive"], chart)
        assert drive == (ring if arm in ("on", "refill", "silent", "drop") else [c])
        for key, row in t["books"].items():
            e0, m = key.split("/")
            e = int(e0)
            mark = int(m)
            events, tickets, order = OPT["books"](row["prior"], row["words"], chart)
            ignore = {u for u in tickets if u[0] == payer}
            assert len(ignore) == 3 * rig["rounds"]
            for dest in chart[str(payer)]["doors"]:
                assert sum(tickets[u][0] == dest for u in ignore) == rig["rounds"]
            marks = []
            for label, p, q, i, j in row["retired"]:
                assert (p, i) not in ignore and tickets[p, i] == (q, j)
                ignore.add((p, i))
                assert label in ("request side", "motor relay")
                if label == "motor relay":
                    assert p == relay
                    if q == v:
                        marks.append((v, j))
            assert marks == sorted(marks) and len(marks) == rig["rounds"]
            query = []
            for p, q, i, j in row["request"]:
                assert (
                    (p, i) not in ignore
                    and tickets[p, i] == (q, j)
                    and events[p, i] // 8 & 16
                )
                ignore.add((p, i))
                query.append(((p, i), (q, j)))
            assert [v] + [z[0] for _, z in query] == rig["requests"][e0]
            assert all(
                y[0] == u[0] and y[1] < u[1] for (_, y), (u, _) in zip(query, query[1:])
            )
            start = query[0][0]
            assert start[0] == v and bisect_left(marks, start) == mark
            path = OPT["ordinary"](e, tickets, ignore)
            assert set(tickets) == ignore | {u for u, _ in path}
            for bid in (t["opening_bids"], t["restored_bids"]):
                assert [len(q) - 1 for q in bid] == [
                    2,
                    2 if arm in ("off", "fill") else 1,
                ]
            assert [len(q) - 1 for q in row["closing_bids"]] == [
                2,
                2 if arm in ("off", "drop") else 1,
            ]
            switches = row["switches"]
            if arm in ("fill", "drop"):
                assert len(switches) == 1
                entry, old, new = switches[0]
                assert (v, entry) == marks[1]
                assert old == t["restored_bids"] and new == row["closing_bids"]
                other = rig["trials"]["off" if arm == "fill" else "on"]["books"][key]
                assert all(
                    row[k] == other[k] for k in ("prior", "words", "retired", "request")
                )
            else:
                assert not switches
            if arm == "silent":
                assert not path
                continue
            sites = [e] + [j[0] for _, j in path]
            assert (
                {c, 25, payer}.isdisjoint(sites)
                and v == sites[-1]
                and v not in sites[:-1]
            )
            assert query[-1][1] < path[0][0] and query[-1][1][0] == e
            assert all(events[u] // 8 & 8 for u, _ in path)
            assert all(
                y[0] == u[0] and y[1] < u[1] for (_, y), (u, _) in zip(path, path[1:])
            )
            arrived = path[-1][1]
            interval = bisect_left(marks, arrived) - mark
            history = int(arm in ("on", "refill", "drop"))
            assert (
                interval
                == {788043: (3, 4), 788046: (3, 9), 788045: (2, 4)}[e % 1000000][
                    history
                ]
            )
            assert chart[str(v)]["incoming"].index(sites[-2]) == (
                1 - history if e % 1000000 == 788045 else history
            )
            assert chart[str(e)]["doors"].index(sites[1]) == int(e % 1000000 == 788045)
            if arm == "refill":
                assert row == rig["trials"]["on"]["books"][key]
            fixed = {node: F(j) for j, node in enumerate(marks, 1)}
            for i, (u, z) in enumerate(query):
                fixed[u] = mark + F(1, 16) + i * F(1, 32)
                fixed[z] = fixed[u] + F(1, 64)
            for i, (u, z) in enumerate(path):
                fixed[u] = mark + F(3, 8) + i * F(1, 2)
                fixed[z] = fixed[u] + F(1, 4)
            assert LAB["CLOCK"]["admit_times"](fixed, order), (
                arm,
                e % 1000000,
                mark,
                interval,
            )
            print(arm, e % 1000000, mark, interval, history, len(path))
            assert (
                len(path)
                == {788043: (6, 8), 788046: (7, 19), 788045: (4, 8)}[e % 1000000][
                    int(arm in ("on", "refill", "drop"))
                ]
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panels = [LOAD(HERE / f) for f in ("books.json.gz", "second.json.gz")]
    for d in panels:
        assert set(d) == {"14", "18"} and d["14"]["trials"] == d["18"]["trials"]
        for box in d.values():
            read(box)
    for width in ("14", "18"):
        a, b = (d[width]["trials"]["ring"] for d in panels)
        assert a["fill"] == b["fill"]
        for arm in a["trials"]:
            assert all(
                a["trials"][arm][k] == b["trials"][arm][k]
                for k in ("drive", "opening_bids", "restored_bids")
            )
