"""Predict the withheld reports and immediate returns from local records."""

from bisect import bisect_left
from collections import Counter
from graphlib import TopologicalSorter
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Z = run_path(str(HERE.parent / "curvature.py"))
DIGEST = "b0ebe62aef5b8e1265a208267c53225d5e36c8ec80d9024dcc7becafd18dbde6"
PREFIX = "f55636e5dae5a9c1e484e27cc1f25e041381d1658ec7cd4703c91b793488bdd9"
VIA = {9: (2, 20), 35: (52, 56)}
MIDDLE = (2, 20, 52, 56)


def predict(seven, eighteen, reports, omit=None):
    # No direct reports between the two endpoints in either direction.
    assert "18/7" not in reports and "7/18" not in reports

    def at(u, v, n):
        return reports[f"{u}/{v}"][n - 1] if n else 0

    # Issue order on 7's port 2 matches receipt order on 18's inlet 0.
    sent = []
    credit = 0
    for op in seven:
        credit += op >= 3
        if op == 2:
            sent.append(credit)
    tickets = iter(sent)
    high = 0
    forecast = []
    rises = Counter()
    for op in eighteen:
        if op < 3:
            continue
        j = len(forecast) + 1
        u = (7, 9, 35)[op - 3]
        if u == 7:
            candidate = next(tickets)
        else:
            k = at(18, u, j)
            candidate = max(at(v, 7, at(u, v, k)) for v in VIA[u] if v != omit)
        if candidate > high:
            rises[u] += 1
            high = candidate
        forecast.append(high)
    assert next(tickets, None) is None
    return forecast, rises


def check_dispatch(books, reports):
    # Check the interpretation of an incoming mark against matched tickets.
    for u, door, inlet in ((7, 2, 3), (9, 0, 4), (35, 2, 5)):
        values = []
        credit = 0
        for op in books[u]:
            credit += op >= 3
            if op == door:
                values.append(credit)
        arrivals = [op for op in books[18] if op >= 3]
        assert values == [
            k for op, k in zip(arrivals, reports[f"18/{u}"], strict=True) if op == inlet
        ]


def order(x, y, pairs):
    # x[i-1] = latest Y at X_i. y[j-1] = latest X at Y_j.
    assert sorted(x) == x and sorted(y) == y
    frontier = {(-1, i, j) for i, j in enumerate(x, 1) if j}
    frontier.update((1, i, j) for j, i in enumerate(y, 1) if i)
    assert frontier == set(pairs)
    for s, i, j in frontier:
        assert s * ((j + y[j - 1]) - (i + x[i - 1])) > 0


def bracket(start, own, other):
    # The first foreign receipt that reports mine supplies the upper endpoint.
    widths = Counter()
    for i, low in enumerate(own, 1):
        if i <= start:
            continue
        k = bisect_left(other, i)
        widths[k + 1 - low if k < len(other) else None] += 1
    return widths


def returns(h, prefix, books, own, other):
    peer, door, inlet = (18, 2, 3) if h == 7 else (7, 0, 5)
    arrivals = [op for op in books[peer] if op >= 3]
    results = Counter()
    next_door = None
    n = 0
    for pos, op in enumerate(books[h]):
        if op < 3:
            next_door = (op + 1) % 3
            continue
        n += 1
        if pos < len(prefix) or op != 3 + door:
            continue
        assert next_door is not None
        k = own[n - 1]
        if next_door != door:
            # Score the unconditional guess only where the next receipt exists.
            if k == len(other):
                results["censored"] += 1
            else:
                results["controls"] += 1
                results["wrong_mark"] += other[k] != n
                results["wrong"] += arrivals[k] != inlet or other[k] != n
            continue
        # Prediction from this directed arrival, the previous issue and own mark.
        assert books[h][pos + 1] == door
        assert arrivals[k] == inlet and other[k] == n
        assert bisect_left(other, n) == k
        results["answers"] += 1
    return results


def competing(starts):
    # Same ticket across all grants, including when two others arrive first.
    archive = Z["load"](
        "registered/competing.json.gz",
        "ec82d9ecaa1702e47e922e7c057b8f469bbbf2821da7fae4e3ce85faabe9fca8",
    )
    assert archive.keys() == starts.keys()
    for prior, results in archive.values():
        call, received = prior["7"][-1], prior["18"][-1]
        assert call["contact"] == received["contact"]
        assert call["clock"]["credit"] == received["latestForeignCredit"] == 112
        assert received["clock"]["credit"] == 73
        for i, (grants, words, ends) in enumerate(results):
            assert grants == [[], [16], [16, 0, 0, 0]][i]
            assert words["18"] == [3, 0] and words["7"] == [2] + [3, 4][2 - i :] + [5]
            (reply,) = ends["18"]
            paid = ends["7"]
            assert reply == results[0][-1]["18"][0]
            assert reply["contact"] == paid[-1]["contact"]
            assert [p["clock"]["credit"] for p in paid] == list(range(113, 114 + i))
            assert [p["latestForeignCredit"] for p in paid] == [70] * i + [73]


def constant_delivery(starts):
    # Collapse each matched issue and receipt into one ticket. Keep the
    # strict inequalities *between* tickets that each observer records.
    prior = Z["F"]["PRIOR"]
    panels = prior["load"]("books.json.gz", prior["DIGEST"])
    for label, pages in starts.items():
        panel = panels[label]
        books = Z["C"]["joined"](pages, [])
        roster = {int(k): v for k, v in panel["roster"].items()}
        _, back, _ = Z["C"]["past"](books, roster, panel["sink"])

        def ticket(h, i):
            return back.get((h, i), (h, i))

        dag = TopologicalSorter()
        for h, word in books.items():
            for i in range(1, len(word) + 1):
                dag.add(ticket(h, i), *([ticket(h, i - 1)] if i > 1 else []))
        ranks = {t: r for r, t in enumerate(dag.static_order())}
        assert (
            len(ranks)
            == {"3,3,0,0,0": 3624, "4,0,1,0,1": 3621, "4,1,1,0,0": 3668}[label]
        )
        for h, word in books.items():
            times = [
                2 * ranks[ticket(h, i)] + ((h, i) in back)
                for i in range(1, len(word) + 1)
            ]
            assert all(a < b for a, b in zip(times, times[1:]))


def cases():
    for label, _, books, _, pairs in Z["sources"]():
        yield label, books, pairs, None
    for grants, books, pairs, _, _, marks in run_path(
        str(HERE.parent / "peer/read.py")
    )["trials"]():
        yield str(grants), books, pairs, marks


def check():
    data = Z["load"]("registered/reports.json.gz", DIGEST)
    starts = Z["load"]("gateway_prefix.json.gz", PREFIX)
    competing(starts)
    constant_delivery(starts)
    counts, missing, increases = Counter(), Counter(), Counter()
    widths = {7: Counter(), 18: Counter()}
    turns = {7: Counter(), 18: Counter()}
    for label, books, pairs, marks in cases():
        digest, reports = data.pop(label)
        words = {str(h): bytes(b).hex() for h, b in books.items() if b}
        assert (
            sha256(
                json.dumps(words, sort_keys=True, separators=(",", ":")).encode()
            ).hexdigest()
            == digest
        )
        assert len(reports) == 22
        for key, values in reports.items():
            u, v = map(int, key.split("/"))
            assert len(values) == sum(op >= 3 for op in books[u])
            assert values == sorted(values)
            assert 0 <= values[0] <= values[-1] <= sum(op >= 3 for op in books[v])
        withheld = {k: reports.pop(k) for k in ("7/18", "18/7")}
        forecast, rises = predict(books[7], books[18], reports)
        assert forecast[1:4] == [3, 6, 9] and forecast[23:26] == [46, 49, 49]
        x, y = withheld["7/18"], withheld["18/7"]
        assert forecast == y
        check_dispatch(books, reports | withheld)
        assert (y[7], y[8], y[10]) == (18, 22, 22)
        # Two positive weight choices on the same two-reader order.
        assert 1 + (y[8] - y[7]) > 2 + (y[10] - y[8])
        assert 8 + (y[8] - y[7]) < 16 + (y[10] - y[8])
        order(x, y, pairs)
        counts["predictions"] += len(y)
        counts["comparisons"] += len(pairs)
        increases.update(rises)
        for v in MIDDLE:
            reduced, _ = predict(books[7], books[18], reports, v)
            missing[v] += sum(a != b for a, b in zip(reduced, y, strict=True))
        if marks is not None:
            assert marks == {7: x, 18: y}
            assert (reports["18/9"][55], 101 + x[100], 60 + y[59]) == (
                (32, 159, 161) if label == "(9, 9, 0)" else (33, 161, 159)
            )
            assert (-1, 98, 58) in pairs
        else:
            for h, own, other in ((7, x, y), (18, y, x)):
                prefix = bytes.fromhex(starts[label][str(h)])
                assert books[h].startswith(prefix)
                widths[h].update(bracket(sum(op >= 3 for op in prefix), own, other))
                turns[h].update(returns(h, prefix, books, own, other))
        print(label, len(y), rises)
    assert not data
    assert counts == dict(predictions=2920, comparisons=5682)
    assert increases == {7: 1208, 35: 165, 9: 83}
    assert missing == {2: 64, 20: 3, 52: 57, 56: 9}
    assert widths == {
        7: {1: 1897, 2: 232, 3: 142, 4: 27},
        18: {1: 2183, 2: 307, 3: 145, None: 3},
    }
    assert [turns[h]["answers"] for h in (7, 18)] == [128, 191]
    controls = turns[7] + turns[18]
    assert controls == dict(answers=319, controls=1626, wrong=1588, wrong_mark=1371)
    print("brackets", widths)
    print(counts, "rises", increases, "omissions", missing, "returns", turns)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
