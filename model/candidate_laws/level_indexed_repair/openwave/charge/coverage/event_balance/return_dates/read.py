"""Read source and interrogation records from compact tickets and paid packet assays."""

from collections import Counter, defaultdict, deque
from copy import deepcopy
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE.parent / "read.py"))
SURVEY = PREVIOUS["SURVEY"]
R = 35


def endpoint(words, u, near, priority):
    """Check one real issue and, at a working payee, the second copy."""
    entries = {int(k): bytes.fromhex(t) for k, t in words.items()}
    (issue,) = entries.pop(u)
    side = issue & 7
    assert side < 3
    v = near[u][side]
    if v != 40:
        (receipt,) = entries.pop(v)
        assert receipt == (issue & ~7) + 3 + priority[v].index(u)
    assert not entries
    return side, v


def state(panel, near, priority):
    assert len(panel["stations"]) == len(near)
    result = []
    for site, (credit, debit, (payer, words, packet)) in enumerate(panel["stations"]):
        assert site == payer and len(packet) == 13 and packet[0] == 31
        side, _ = endpoint(words, payer, near, priority)
        result.append(
            dict(
                credit=credit,
                debit=debit,
                side=side,
                holding=1,
                clock=packet[1:3],
                pages=packet[3:],
            )
        )
    return result


def check_issue(stations, event, near, priority):
    u, words, packet = event
    side, v = endpoint(words, u, near, priority)
    payer = stations[u]
    assert payer["holding"] >= 2 and payer["side"] == side
    assert packet == [31, *payer["clock"], *payer["pages"]]
    assert bytes.fromhex(words[str(u)])[0] >> 3 == packet[0]
    payer["holding"] -= 1
    payer["debit"] += 1
    payer["side"] = (side + 1) % 3
    if v != 40:
        rec = stations[v]
        rec["holding"] += 1
        rec["credit"] += 1
        rec["clock"] = list(map(max, rec["clock"], payer["clock"]))
        if v in (0, 11):
            rec["clock"][int(v == 11)] = rec["credit"]
        rec["pages"] = [
            old or new for old, new in zip(rec["pages"], payer["pages"], strict=True)
        ]
    return v


def checked_grant(stations, source, events, near, priority):
    stations[source]["holding"] += 1
    u = source
    for event in events:
        assert u == event[0]
        u = check_issue(stations, event, near, priority)
    assert u == 40 and all(s["holding"] == 1 for s in stations)


def receiver_words(words, hands, near, priority, marks):
    tapes = [deque(bytes.fromhex(words.get(str(u), ""))) for u in range(len(near))]
    local = []
    for a, b in zip(marks, marks[1:]):
        u = R
        tape = bytearray()
        while u != 40:
            paid = tapes[u].popleft()
            side = paid & 7
            assert side == hands[u] and paid >> 3 == 31
            v = near[u][side]
            hands[u] = (side + 1) % 3
            if u == R:
                tape.append(paid)
            if v != 40:
                received = tapes[v].popleft()
                assert received == (paid & ~7) + 3 + priority[v].index(u)
                if v == R:
                    tape.append(received)
            u = v
        assert len(tape) == b - a
        local.append(bytes(tape))
    assert not any(tapes)
    return tuple(local)


def populations(books):
    last = None
    examples = {}
    first_source = first_pair = None
    for k in range(91):
        groups = defaultdict(list)
        for key, tape in books.items():
            groups[tape[:k]].append(key)
        mixed = [keys for keys in groups.values() if len({s for s, _ in keys}) > 1]
        if mixed == [[(0, 1), (1, 0)]] and first_source is None:
            first_source = k
        if len(groups) == 77 and first_pair is None:
            first_pair = k
        if k in (9, 10, 29, 30, 89, 90):
            examples[k] = [len(groups), sum(map(len, mixed))]
        last = mixed
    assert first_source == 30 and first_pair == 90 and last == [[(0, 1), (1, 0)]]
    return examples


def audit():
    raw = json.loads(gzip.decompress((HERE / "receipts.json.gz").read_bytes()))
    h, near, priority = SURVEY["survey"]()
    start = list(h)
    PREVIOUS["read_run"](raw["prep"], [1] * 14, start, near, priority)
    initial = state(raw["initial"], near, priority)
    assert start == [p["side"] for p in initial]
    dated = raw["watch"]
    books = {}
    for s in (0, 1):
        for extra in range(-1, 38):
            row = raw["survey"][f"{s}/{extra}"]
            hands = start.copy()
            prefix = [s] + ([] if extra < 0 else [extra])
            PREVIOUS["read_run"](row["before"], prefix, hands, near, priority)
            assert row["marks"][0] == initial[R]["credit"] + initial[R]["debit"] + len(
                bytes.fromhex(row["before"].get(str(R), ""))
            )
            assert len(row["marks"]) == 91
            books[s, extra] = receiver_words(
                row["probes"], hands, near, priority, row["marks"]
            )
        hands = start.copy()
        end = initial[R]["debit"] + initial[R]["credit"]
        credit = initial[R]["credit"]
        for i, (a, b, c, d, words, dates) in enumerate(dated[s]):
            PREVIOUS["read_run"](words, [s if i == 0 else R], hands, near, priority)
            tape = bytes.fromhex(words.get(str(R), ""))
            assert (a, c) == (end, credit) and b - a == len(tape)
            assert d - c == len(dates) == sum((v & 7) >= 3 for v in tape)
            if i:
                assert tape == books[s, -1][i - 1]
            else:
                assert tape.hex() == "fcf8fbf9" and dates == [115, 115]
            end, credit = b, d
    raw_windows = []
    for source, series in enumerate(raw["originalWatch"]):
        stations = deepcopy(initial)
        windows = []
        for k, path in enumerate(series):
            checked_grant(stations, source if k == 0 else R, path, near, priority)
            local = [(e[0], e[1][str(R)], e[2]) for e in path if str(R) in e[1]]
            assert "".join(w for _, w, _ in local) == dated[source][k][4].get(
                str(R), ""
            )
            incoming_dates = [p[1] for u, w, p in local if u != R]
            if k <= 4:
                assert incoming_dates == dated[source][k][-1]
            windows.append(local)
        raw_windows.append(windows)
    assert raw_windows[0][:4] == raw_windows[1][:4]
    assert books[0, -1][:9] == books[1, -1][:9]
    assert [[x & 7 for x in books[s, -1][9]] for s in (0, 1)] == [[2], [2, 4, 0]]
    assert [dated[0][i][-1] for i in range(4)] == [dated[1][i][-1] for i in range(4)]
    assert [dated[s][4][-1] for s in (0, 1)] == [[116, 117], [115, 115]]
    counts = populations(books)

    snapshots = []
    local_histories = []
    totals = []
    for source in (0, 1):
        for mode in ("read", "early", "late"):
            row = raw["reports"][f"{source}/{mode}"]
            stations = deepcopy(initial)
            history = []
            for u, path in zip((source, 1 - source), row["source"], strict=True):
                checked_grant(stations, u, path, near, priority)
                history.extend(
                    (event[1][str(R)], event[2]) for event in path if str(R) in event[1]
                )
            measured = state(row["cut"], near, priority)
            assert measured == stations and row["cut"]["idle"] == 2
            if mode == "read":
                snapshots.append(deepcopy(stations))
                local_histories.append(history)
            question = row["question"]
            checked_grant(stations, 3, question, near, priority)
            assert endpoint(question[0][1], 3, near, priority)[1] == 12
            assert all(str(R) not in e[1] for e in question)
            stamp = question[0][2][1:3]
            assert stamp == ([115, 112] if source == 0 else [114, 111])
            early = stamp[0] == 115 if mode == "read" else mode == "early"
            assert len(row["answer"]) == 2 + int(early)
            receipts = []
            for path in row["answer"]:
                checked_grant(stations, 12, path, near, priority)
                receipts.extend(e[0] for e in path if e[0] != R and str(R) in e[1])
            stations[22]["holding"] += 3
            for e in row["marker"]:
                assert e[0] == 22
                if check_issue(stations, e, near, priority) == R:
                    receipts.append(22)
            assert receipts == ([28, 22] if early else [22])
            totals.append(
                {u: Counter(bytes.fromhex(w)) for u, w in row["total"].items()}
            )
    assert all(row == totals[0] for row in totals)
    assert local_histories[0] == local_histories[1] and len(local_histories[0]) == 4
    assert near[R] == [22, 40, 28] and set(priority[R]) == {22, 28, -1}
    for k in ("credit", "debit", "side", "holding", "pages"):
        assert [x[k] for x in snapshots[0]] == [x[k] for x in snapshots[1]]
    caps = [snapshots[0][i]["credit"] for i in (0, 11)]
    assert caps == [115, 112]
    for s, items in enumerate(snapshots):
        cut = raw["reports"][f"{s}/read"]["cut"]
        assert cut["nextLane"] == raw["reports"]["0/read"]["cut"]["nextLane"]
        assert all(all(t <= c for t, c in zip(p["clock"], caps)) for p in items)
        assert all(items[i]["clock"] == caps for i in (22, 28, R))
    return {"counts": counts, "clock": [dated[s][4][-1] for s in (0, 1)], "caps": caps}


def card(data):
    return {
        "label": "Ask for the date on a returning probe",
        "evidence": "event_balance/return_dates/README.md",
        "substrate": "Clear the same fourteen grants, then admit the source at 0 or 1. After the mobile grant has exited, observer 35 funds its own probes.",
        "observer": "Observer 35 and the date written by observer 0",
        "clock": "35 reads the carried dates in its public watch journal on its 63rd and 64th receipts. Both initial captures had raised its clock from 60 to 62.",
        "reading": "The fourth probe distinguishes the two histories by the returning dates. The first difference using only directions comes on the tenth probe. An intervening grant can hide the order until observer 12 sends an explicit report.",
        "values": [
            {
                "label": "Dates after source 0",
                "value": " / ".join(map(str, data["clock"][0])),
            },
            {
                "label": "Dates after source 1",
                "value": " / ".join(map(str, data["clock"][1])),
            },
            {"label": "Source and background assignments", "value": "78"},
            {
                "label": "Assignments unresolved after 30 direction probes",
                "value": str(data["counts"][30][1]),
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(audit(), indent=2))
