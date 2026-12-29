"""Join both ends of each paid transfer, including the former collector return."""

from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def trace(books, source, doors, near, priority, stop=None):
    tapes = {int(u): deque(bytes.fromhex(s)) for u, s in books.items()}
    chain = [source]
    while chain[-1] != 40 and chain[-1] != stop:
        u = chain[-1]
        issue = tapes[u].popleft()
        door = issue & 7
        assert door == doors[u]
        doors[u] = (door + 1) % 3
        v = near[u][door]
        if v != 40:
            receipt = tapes[v].popleft()
            assert receipt == (issue & ~7) + 3 + priority[v].index(u)
        chain.append(v)
    assert not any(tapes.values())
    return chain


def dated(books, before, after):
    for u, ((c, d), (c1, d1)) in enumerate(zip(before, after, strict=True)):
        words = bytes.fromhex(books.get(str(u), ""))
        assert c1 - c == sum((x & 7) >= 3 for x in words)
        assert d1 - d == sum((x & 7) < 3 for x in words)


def packets(trial, path, near, fresh):
    readings = iter(trial["packets"])
    local = {u: [] for u in (31, 35, 38, 39)}
    credits = [clock[0] for clock in trial["start"]] + [0]
    marks = [[0, 0] for _ in range(40)]
    tapes = {int(u): deque(bytes.fromhex(s)) for u, s in trial["books"].items()}
    for u, v in zip(path, path[1:]):
        word = tapes[u].popleft()
        assert near[u][word & 7] == v
        if v != 40:
            receipt = tapes[v].popleft()
            credits[v] += 1
            assert receipt >> 3 == word >> 3
        if u in local or v in local:
            a, b, cu, cv, mask, carried, pages = next(readings)
            assert (a, b, cu, cv, mask) == (u, v, credits[u], credits[v], word >> 3)
            assert len(pages) == 10 and len(carried) == 2
            if fresh:
                assert carried == marks[u] and pages == [0] * 10
            if v in local:
                local[v].append([cv, u, mask, carried, pages])
        if fresh and v != 40:
            marks[v] = list(map(max, marks[u], marks[v]))
            if v in (0, 11):
                marks[v][int(v == 11)] = credits[v]
    assert next(readings, None) is None and not any(tapes.values())
    return local


def audit():
    record = json.loads(gzip.decompress((HERE / "receipts.json.gz").read_bytes()))
    old = json.loads(gzip.decompress((HERE.parent / "receipts.json.gz").read_bytes()))
    old_reader = run_path(str(HERE.parent / "read.py"))
    initial, old_near, old_priority = old_reader["SURVEY"]["survey"]()
    common = list(initial)
    assert old["shared/0"]["preparation"] == old["shared/1"]["preparation"]
    old_reader["read_run"](old["shared/0"]["preparation"], [1] * 14, common, old_near, old_priority)
    near, priority = record["near"], record["priority"]
    survivors = sorted(set(range(38)) - {32, 33})
    assert record["active"] == [*survivors, 38, 39] and record["survivors"] == survivors
    assert [common[u] for u in survivors] == record["transferredDoors"]
    assert [near[u] for u in (35, 38, 39)] == [[22, 38, 28], [40, 37, 35], [40, 36, 34]]
    leads = []
    for s in (0, 1):
        books = old[f"shared/{s}"]["pulses"][0]["words"]
        leads.append(trace(books, s, list(common), old_near, old_priority))
    assert all(chain[-2:] == [35, 40] for chain in leads)
    untouched = set(range(19)) - {u // 2 for chain in leads for u in chain[:-1]}
    assert untouched == {16}

    tails, reports = {}, {}
    for hand38 in range(3):
        for hand39 in range(3):
            setting = f"{hand38}/{hand39}"
            tails[setting] = []
            reports[setting] = []
            for s, trial in enumerate(record["transferred"][setting]):
                old_books = old[f"shared/{s}"]["pulses"][0]["words"]
                pre = trial["first38"]
                assert sum(sum(clock) for clock in trial["start"]) == 0
                dated(pre["books"], trial["start"], pre["clocks"])
                dated(trial["books"], trial["start"], trial["end"])
                assert pre["books"] == {**old_books, "38": "fb"}
                assert pre["clocks"][38] == [1, 0]
                hands = [*common, hand38, hand39]
                prefix = trace(pre["books"], s, list(hands), near, priority, stop=38)
                assert prefix == leads[s][:-1] + [38]
                chain = trace(trial["books"], s, hands, near, priority)
                assert chain[:len(prefix)] == prefix
                tails[setting].append(chain[len(prefix)-1:])
                reports[setting].append(packets(trial, chain, near, fresh=True))

    for j in range(3):
        assert tails[f"0/{j}"] == [[38, 40]] * 2
        assert tails[f"1/{j}"] == [[38, 37, 26, 25, 40]] * 2
        assert [t[:5] for t in tails[f"2/{j}"]] == [[38, 35, 28, 31, 36], [38, 35, 28, 31, 28]]
        for s, local in enumerate(reports[f"2/{j}"]):
            assert local[39][0] == [1, 36, 31, ([2, 1], [3, 3])[s], [0] * 10]
            assert local[38][0] == [1, 35, 31, [2, 1], [0] * 10]
    returned = record["transferred"]["2/0"]
    assert [len(x) - 1 for x in tails["2/0"]] == [6, 22]
    assert all(t[-3:] == [36, 39, 40] for t in tails["2/0"])
    for u, shared_word in ((35, "fcf8fbf9fdfa"), (38, "fbfa"), (39, "fcf8")):
        assert all(row["books"][str(u)] == shared_word for row in returned)
    assert [r["books"]["31"] for r in returned] == ["fdf8fcf9", "fcf8fdf9"]
    for u in (35, 38):
        assert reports["2/0"][0][u] == reports["2/0"][1][u]
    # 31's first receipt from 28 is followed by a payment to 36 or back to 28.
    assert priority[31][1] == 28 and near[31][:2] == [28, 36]

    cold = record["coldControl"]
    doors = cold["coldHands"][:]
    old_reader["read_run"](cold["preparation"], [1] * 14, doors, near, priority)
    assert doors == cold["readyDoors"]
    fresh = []
    for s, trial in enumerate(cold["arms"]):
        dated(trial["books"], trial["start"], trial["end"])
        path = trace(trial["books"], s, list(doors), near, priority)
        packets(trial, path, near, fresh=False)
        assert (trial["first38"] is not None) == (38 in path)
        if trial["first38"] is not None:
            prefix = trial["first38"]
            dated(prefix["books"], trial["start"], prefix["clocks"])
            assert trace(prefix["books"], s, list(doors), near, priority, 38) == path[:path.index(38)+1]
        fresh.append(path)
    assert [38 in p for p in fresh] == [True, False]
    return {"oldPayments": [len(x) - 1 for x in leads], "transferredArms": 18,
            "returns": tails, "datesAt39": [report[39][0][3] for report in reports["2/0"]],
            "coldControl": fresh, "coldPayments": [len(x) - 1 for x in fresh]}


def card(results):
    def pair(values):
        return " / ".join(map(str, values))

    return {
        "label": "Follow a former collector payment to a working observer",
        "evidence": "event_balance/working_return/README.md",
        "substrate": "On a different whole Level 0 opening, home 19 works and home 16 collects. Prepare the earlier shared doors, one resident per worker and fresh notebooks. One grant at 0 or 1 now pays 38 through 35.",
        "observer": "38 receives the same dates from 35 on both arms. Its return through 35 eventually reaches 39 from 36. Observer 39 can identify the release on that first receipt.",
        "clock": "The incoming packet carries the latest credits of 0 and 11. Observer 39 reads the pair at its own first credit. Its compact receipt and ten carried pages agree on both releases.",
        "reading": "All earlier compact entries survive through 35’s outgoing payment. Sending the captured unit straight to the relocated drain removes the return. On an independently settled opening only the release at 0 reaches 38. The receiver identifies a recorded origin on this preparation; its electric charge is still open.",
        "values": [
            {"label": "Payments to the first capture, sources 0 / 1", "value": pair(results["oldPayments"])},
            {"label": "Returned payments to the drain, sources 0 / 1", "value": pair(len(t)-1 for t in results["returns"]["2/0"])},
            {"label": "Dates at 39 after source 0", "value": pair(results["datesAt39"][0])},
            {"label": "Dates at 39 after source 1", "value": pair(results["datesAt39"][1])},
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the archive.")
    print(json.dumps(audit(), indent=2))
