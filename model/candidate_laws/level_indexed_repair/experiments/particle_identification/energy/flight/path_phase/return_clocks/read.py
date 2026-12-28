"""Reconstruct the clock reports from the paid setup and two-ended local books."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from itertools import pairwise
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent


def events(books, roster):
    local, sends, intakes = {}, Counter(), Counter()
    for name, words in books.items():
        u = int(name)
        doors, priority = roster[name]
        local[u] = []
        for code in bytes.fromhex(words):
            assert 0 <= code < 6  # Every flight and every control is unmarked.
            if code < 3:
                peer = doors[code]
                sends[u, peer] += 1
                local[u].append(("pay", peer))
            else:
                peer = priority[code - 3]
                intakes[peer, u] += 1
                local[u].append(("intake", peer))
    assert sends == intakes
    return local, sends


def route(books, roster, start):
    trace, _ = events(books, roster)
    stream = {site: iter(items) for site, items in trace.items()}
    path = [start]
    while (item := next(stream[path[-1]], None)) is not None:
        kind, v = item
        assert kind == "pay" and next(stream[v]) == ("intake", path[-1])
        path.append(v)
    assert all(next(tape, None) is None for tape in stream.values())
    return path


def best(records):
    """Best decision on equally enrolled settings, allowing any function of the local book."""
    by_observation = defaultdict(Counter)
    for record, equal in records:
        by_observation[json.dumps(record, sort_keys=True)][equal] += 1
    return Fraction(sum(max(v.values()) for v in by_observation.values()), len(records))


def run():
    with gzip.open(HERE / "books.json.gz") as stream:
        archive = json.load(stream)
    s = archive["sites"]
    h, b, d, w, c, z = [
        s[k] for k in ("ring", "firstReader", "capture", "work", "closer", "stop")
    ]
    archived_spin = json.loads(
        (HERE.parents[3] / "matter/spin/readings.json").read_bytes()
    )
    assert [u // 2 for u in h] == archived_spin["hexagon"]
    long_path = [
        h[i] if i != "B" else b for i in (0, 5, 4, 3, "B", 3, 2, 3, 4, 5, 0, 1, 2)
    ] + [d]
    short_path = [h[i] if i != "B" else b for i in (0, 1, 2, 3, "B", 3, 2)] + [d]
    rows, cases, fixed_tickets = defaultdict(list), set(), defaultdict(set)
    for trial in archive["trials"]:
        source, mode, priority = trial["sense"], trial["mode"], trial["reverse"]
        x, y = trial["offsets"]
        a, f = trial["active"]
        key = (source, mode, priority, a, f, x, y)
        assert key not in cases
        cases.add(key)
        roster = archive["rosters"][priority]
        credit, issued = Counter(), Counter()
        marks = defaultdict(lambda: [0, 0])

        def pay(u, v):
            issued[u, v] += 1
            credit[v] += 1
            report = [max(p, q) for p, q in zip(marks[u], marks[v])]
            if v == h[2] and a:
                report[0] = credit[v]
            if v == h[5] and f:
                report[1] = credit[v]
            marks[v] = report

        # Each funded operator pays its full cycle. Their receiving sets are disjoint.
        local, sent = events(trial["setup"], roster)
        expected = Counter()
        for payer, offset in ((h[1], x), (h[4], y)):
            if offset:
                assert all(k == "pay" for k, _ in local[payer])
                for v in roster[str(payer)][0]:
                    expected[payer, v] += 1
                    pay(payer, v)
        assert expected == sent and (credit[h[2]], credit[h[5]]) == (x, y)
        if mode == "flight":
            path = route(trial["flight"], roster, h[0])
            assert path == (short_path if source == 1 else long_path)
            old = archived_spin["opposedHalfTurns"][f"{source}/False"]["tickets"]
            assert [(2 * r[0] + r[1], 2 * r[5] + r[6]) for r in old] == list(
                pairwise(path[:5])
            )
            for u, v in pairwise(path):
                pay(u, v)
                if v == b:
                    assert trial["atB"]["marks"] == marks[b] and credit[b] == 1
                    assert trial["atB"]["credit"] == 1 and trial["atB"]["debit"] == 0
                    fixed_tickets["first"].add((u, v, issued[u, v]))
                if v == d:
                    fixed_tickets["last"].add((u, v, issued[u, v]))
        else:
            assert (
                mode in ("blank", "deposit")
                and not trial["flight"]
                and trial["atB"] is None
            )
        assert trial["atD"]["marks"] == marks[d] and trial["atD"]["credit"] == credit[d]
        _, challenge = events(trial["challenge"], roster)
        assert challenge == (Counter() if mode == "blank" else Counter({(d, w): 1}))
        if mode != "blank":
            pay(d, w)
            fixed_tickets["work"].add((d, w, issued[d, w]))
        assert trial["atW"]["marks"] == marks[w] and trial["atW"]["credit"] == credit[w]
        assert trial["atW"]["debit"] == 0
        if mode == "flight":
            early = [a * (1 + x), 0] if source == 1 else [0, f * (1 + y)]
            late = [a * (2 + x), 0] if source == 1 else [a * (2 + x), f * (2 + y)]
            assert trial["atB"]["marks"] == early and trial["atW"]["marks"] == late
            for label, prop in (("first", "atB"), ("work", "atW")):
                rows[priority, a, f, label, source].append((trial[prop], x == y))
        else:
            assert marks[w] == [0, 0]
        _, closing = events(trial["closing"], roster)
        expect = Counter({(c, w): 1})
        if mode != "blank":
            expect[w, z] += 1
        assert closing == expect
    assert len(cases) == 192
    assert fixed_tickets == {
        "first": {(h[3], b, 1)},
        "last": {(h[2], d, 1)},
        "work": {(d, w, 1)},
    }
    for (_, a, f, label, source), trials in rows.items():
        active_return = bool(a and f and label == "work" and source == -1)
        assert len(trials) == 4 and best(trials) == (
            1 if active_return else Fraction(1, 2)
        )
        if active_return:
            assert all((r["marks"][0] == r["marks"][1]) == equal for r, equal in trials)
    mixture = rows[0, 1, 1, "work", 1] + rows[0, 1, 1, "work", -1]
    assert best(mixture) == Fraction(3, 4)
    table = []
    for (r1, _), (r2, _) in zip(rows[0, 1, 1, "work", -1], rows[0, 1, 1, "work", 1]):
        table.append(
            dict(
                offsets=[v - 2 for v in r1["marks"]],
                bothArms=r1["marks"],
                repeatedArm=r2["marks"],
            )
        )
    return dict(
        exposures=len(cases),
        taskTicketsPerFlight=1,
        directDepositTasks=1,
        blankTasks=0,
        firstReceiptClock=1,
        workReceiptClock=1,
        ticketOrdinal=1,
        legsToCapture=[7, 13],
        workClockReports=table,
        firstPassBest="1/2",
        repeatedArmBest="1/2",
        bothArmsBest="1",
        mixedSenseBest="3/4",
        eitherReporterSilentBest="1/2",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = run()
    text = json.dumps(data, indent=2) + "\n"
    target = HERE / "readings.json"
    if args.record:
        target.write_text(text)
    assert target.read_text() == text
    print(
        "192 exposures; bilateral paths, all reported clock values, work and equality rates verified."
    )
