"""Compare identified outgoing and incoming periods before the first vacancy fills."""

from collections import defaultdict
from graphlib import TopologicalSorter
import gzip
import json
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE.parents[1] / "read.py"))
ordered_tickets = READER["ordered_tickets"]
quote = READER["quote"]


def end_ancestors(local):
    prior = defaultdict(set)
    for home, words in local.items():
        previous = None
        for ticket in words:
            end = (home, ticket)
            prior[end]
            if previous is not None:
                prior[end].add(previous)
            if ticket[1] == home:
                prior[end].add((ticket[0], ticket))
            previous = end
    ancestors = {}
    for end in TopologicalSorter(prior).static_order():
        ancestors[end] = set().union(*(ancestors[p] | {p} for p in prior[end]))
    return ancestors


class TransferSeries(NamedTuple):
    credit_periods: list
    protected_pulses: int
    issue_periods: list


def transfers(local, sender, receiver, vacancies):
    arrivals = {}
    credits = issues = 0
    for ticket in local[sender]:
        if ticket[1] == sender:
            credits += 1
        else:
            issues += 1
            if ticket[1] == receiver:
                arrivals[ticket] = (issues, credits)
    dates = []
    credits = issues = 0
    for ticket in local[receiver]:
        if ticket[0] == receiver:
            issues += 1
        else:
            credits += 1
            if ticket[0] == sender:
                debit, departure = arrivals.pop(ticket)
                timely = all((receiver, ticket) in past for past in vacancies)
                dates.append((debit, departure, credits, issues, timely))
    assert not arrivals
    assert all(a[0] + 3 == b[0] for a, b in zip(dates, dates[1:]))
    count = sum(row[4] for row in dates)
    assert [row[4] for row in dates] == [j < count for j in range(len(dates))]
    intervals = list(zip(dates, dates[1:]))
    return TransferSeries(
        [(b[1] - a[1], b[2] - a[2]) for a, b in intervals],
        count,
        [(b[0] - a[0], b[3] - a[3]) for a, b in intervals],
    )


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    b, c = data["sources"]
    left, right = data["stations"]
    roster = data["roster"]
    readings = {}
    for arm, rows in data["rows"].items():
        for n, row in rows.items():
            before = tuple(quote(row["before"], h, roster) for h in (b, c))
            assert before == ((2, 2) if n == "0" else (1, 2) if arm == "B" else (2, 1))
            readings[arm, n] = {}
            for mount in ("6+6", "8+4", "4+8"):
                record = row[mount]
                local, _, marks = ordered_tickets(record["words"], roster)
                assert all(mark == 0 for mark in marks.values())
                ancestors = end_ancestors(local)
                vacancies = []
                for home, price in zip((b, c), before):
                    received = [t for t in local.get(home, []) if t[1] == home]
                    after = quote(record["after"], home, roster)
                    assert after == (1 if price == 1 or received else 2)
                    if price == 2 and received:
                        vacancies.append(ancestors[home, received[0]])
                readings[arm, n][mount] = tuple(
                    transfers(local, s, r, vacancies)
                    for s, r in ((left, right), (right, left))
                )
    # A source that costs one grant to work remains occupied. Every qualified
    # arrival precedes the first later receipt of every initially vacant site.
    for arm in ("B", "C"):
        for n in ("0", "1", "2", "3"):
            forward, reverse = readings[arm, n]["6+6"]
            assert min(forward.protected_pulses, reverse.protected_pulses) >= 2
            expected = {
                "0": ((2, 1), (1, 2)),
                "1": ((2, 1), (1, 1)),
                "2": ((2, 1), (1, 2)),
                "3": ((1, 1), (1, 1)) if arm == "B" else ((2, 1), (1, 2)),
            }[n]
            assert (forward.credit_periods[0], reverse.credit_periods[0]) == expected
            print(
                f"{arm}{n}  {forward.credit_periods[0]}  {reverse.credit_periods[0]}  pulses before fill {forward.protected_pulses}/{reverse.protected_pulses}"
            )
    for arm in ("B", "C"):
        for mount in ("6+6", "8+4", "4+8"):
            forward, reverse = readings[arm, "3"][mount]
            expected = ((1, 1), (1, 1)) if arm == "B" else ((2, 1), (1, 2))
            assert (forward.credit_periods[0], reverse.credit_periods[0]) == expected
            if arm == "C" and mount == "4+8":
                assert reverse.protected_pulses == 1
            else:
                assert min(forward.protected_pulses, reverse.protected_pulses) >= 2
        forward, reverse = readings[arm, "1"]["8+4"]
        assert (forward.credit_periods[0], reverse.credit_periods[0]) == (
            (1, 1),
            (2, 2),
        )
        assert min(forward.protected_pulses, reverse.protected_pulses) >= 2
    for arm in ("B", "C"):
        for series in readings[arm, "3"]["6+6"]:
            assert series.issue_periods[0] == (3, 3) and series.protected_pulses >= 2
    forward, reverse = readings["C", "3"]["6+6"]
    assert (forward.protected_pulses, reverse.protected_pulses) == (3, 2)
    assert forward.credit_periods[:2] == [(2, 1), (1, 1)]
    forward, reverse = readings["B", "3"]["6+6"]
    assert (forward.protected_pulses, reverse.protected_pulses) == (4, 3)
    assert forward.credit_periods[:2] == [(1, 1), (1, 1)]
    print(
        "The first rotor comparison gives 3 issues -> 3 in both directions on B3 and C3."
    )
    print(
        "The second C3 forward interval gives 1 -> 1 with the source prices still distinct."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
