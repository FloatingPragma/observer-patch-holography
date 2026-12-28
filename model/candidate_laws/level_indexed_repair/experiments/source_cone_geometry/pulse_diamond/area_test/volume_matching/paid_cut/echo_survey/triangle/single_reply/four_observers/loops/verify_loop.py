"""Trace every one-packet marker to its origin and measure both returns."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read_four import reader  # noqa: E402


def trace(parts, homes, direction):
    records, _, _, sent, got, edges, _ = parts
    payload = {t: 0 for t in sent}
    dates = {}

    def first(home, predicate):
        return next((i for i in homes[home] if predicate(i)), None)

    def report(i):
        return records[i][:5] if i is not None else None

    def inject(bit, home, heard):
        issue = first(
            home, lambda i: heard is not None and i > heard and records[i][3] < 3
        )
        dates[bit] = dict(heard=report(heard), issue=report(issue))
        if issue is None:
            return
        ticket = records[issue][4]
        descendants = (
            reader.reachable(got[ticket], edges[0]) if ticket in got else set()
        )
        for t, i in sent.items():
            if i in descendants or t == ticket:
                payload[t] |= bit

    def hearing(home, bit):
        return first(
            home, lambda i: records[i][3] >= 3 and payload[records[i][4]] & bit
        )

    if direction >= 7:
        for i in range(3):
            if direction == (12 if direction >= 11 else 8) + i:
                continue
            t = (564, 2, 664 + i) if direction >= 11 else (564, 1, 670 + i)
            n = sent[t]
            future = reader.reachable(got[t], edges[0])
            for other, j in sent.items():
                if j in future or other == t:
                    payload[other] |= 1 << i
            dates[1 << i] = dict(
                issue=report(n),
                firstNeighbour=report(got[t]),
                at312=report(hearing(312, 1 << i)),
                at444=report(hearing(444, 1 << i)),
                at724=report(hearing(724, 1 << i)),
            )
        return payload, dates
    if direction:
        inject(1, 312, got[(259, 1, 679)])
    if direction >= 4:
        if direction != 6:
            inject(2, 564, got[(491, 2, 652)])
        if direction != 5:
            inject(4, 564, hearing(564, 1))
        for bit in (2, 4):
            if bit in dates:
                dates[bit]["at444"] = report(hearing(444, bit))
                dates[bit]["at312"] = report(hearing(312, bit))
        return payload, dates
    for d, mid, last, first_bit, last_bit in (
        (1, 444, 564, 2, 16),
        (2, 564, 444, 4, 8),
    ):
        if direction & d:
            inject(first_bit, mid, hearing(mid, 1))
            inject(last_bit, last, hearing(last, first_bit))
            dates[last_bit]["return"] = report(hearing(312, last_bit))
    return payload, dates


def run():
    archive = reader.load(reader.CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): s for h, s in archive["sites"].items()}
    data = reader.load(HERE / "loops.json.gz")
    comparison = json.loads((HERE.parent / "records.json").read_text())
    result = {}
    for m in (10, 11):
        state = reader.after_source(
            sites, reader.book(archive["modes"]["location"]["runs"][str(m)]["words"])
        )
        blank = reader.book(data[f"{m}/0"])
        parts = reader.incidence(state, blank)
        rec = parts[0]
        homes = {}
        for i, r in enumerate(rec):
            homes.setdefault(r[0], []).append(i)
        for d in range(15):
            words = reader.book(data[f"{m}/{d}"])
            marks, dates = trace(parts, homes, d)
            assert words.keys() == blank.keys()
            for h, row in words.items():
                for val, old, i in zip(row, blank[h], homes[h], strict=True):
                    assert val == old | (marks[rec[i][4]] << 3)
            result[f"{m}/{d}"] = dates
        live = result[f"{m}/3"]
        for d in (1, 2):
            assert all(live[b] == r for b, r in result[f"{m}/{d}"].items())
        train = result[f"{m}/7"]
        for mute in (8, 9, 10):
            assert all(train[b] == row for b, row in result[f"{m}/{mute}"].items())
        assert [row["issue"][2] for row in train.values()] == [2007, 2010, 2013]
        assert len({row["at444"][4] for row in train.values()}) == 1
        assert len({row["at724"][4] for row in train.values()}) == 3
        assert len({row["firstNeighbour"][4] for row in train.values()}) == 3
        second = result[f"{m}/11"]
        for mute in (12, 13, 14):
            assert all(second[b] == row for b, row in result[f"{m}/{mute}"].items())
        assert [second[b]["issue"][2] for b in (1, 2, 4)] == [1987, 1990, 1993]
        assert [second[b]["at312"][2] for b in (1, 2, 4)] == [2039, 2048, 2052]
        pair = result[f"{m}/4"]
        for other in (5, 6):
            assert all(pair[b] == row for b, row in result[f"{m}/{other}"].items())
        assert pair[2]["issue"][2] + 2 == pair[4]["issue"][2]
        assert pair[2]["at444"] == pair[4]["at444"]

        def arrival(sender, receiver):
            return comparison[f"{m}/{sender}/{receiver}"]["requestReceipt"]["credit"]

        expected = (
            arrival(444, 312)
            - arrival(564, 312)
            + arrival(564, 444)
            - arrival(312, 444)
            + arrival(312, 564)
            - arrival(444, 564)
        )
        assert expected == 4
        spans = {}
        for terminal, mid in ((8, 4), (16, 2)):
            row = live[terminal]
            if row["return"]:
                total = row["return"][2] - live[1]["issue"][2]
                waits = sum(
                    live[k]["issue"][2] - live[k]["heard"][2] for k in (mid, terminal)
                )
                spans[terminal] = dict(
                    callerCredits=total,
                    turnaroundCredits=waits,
                    travelCredits=total - waits,
                )
        observed = (
            spans[8]["travelCredits"] - spans[16]["travelCredits"]
            if len(spans) == 2
            else None
        )
        assert (
            observed == -6
            and spans[8]["callerCredits"] == 5
            and spans[16]["callerCredits"] == 11
        )
        assert all(row["turnaroundCredits"] == 0 for row in spans.values())
        changes = {}
        for send, receive, mark, recv_mark in (
            (564, 444, 4, 8),
            (444, 312, 8, None),
            (444, 564, 2, 16),
            (564, 312, 16, None),
        ):
            old = comparison[f"{m}/{send}/{receive}"]
            recv = live[recv_mark]["heard"] if recv_mark else live[mark]["return"]
            change = (recv[2] - old["requestReceipt"]["credit"]) - (
                live[mark]["issue"][2] - old["requestIssue"]["credit"]
            )
            changes[f"{send}/{receive}"] = change
        assert list(changes.values()) == [-2, -1, 1, 6]
        assert (
            changes["564/444"]
            + changes["444/312"]
            - changes["444/564"]
            - changes["564/312"]
            == observed - expected
        )
        result[f"{m}/comparison"] = dict(
            changes=changes, predicted=expected, observed=observed, spans=spans
        )
    assert result["10/comparison"] == result["11/comparison"]
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("enable assertions")
    text = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    p = HERE / "readings.json"
    if args.record:
        p.write_text(text)
    assert text == p.read_text()
