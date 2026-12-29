"""Compare the sender's door period with the receiver's clock over enrolled grants."""

import argparse
import json
from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
bridge = run_path(str(HERE.parent / "read.py"))
FREE, reader = bridge["FREE"], bridge["READER"]
DIRECTIONS = ((26, 13), (13, 26))


def cohort(seed, mask, grant):
    if (seed, mask) != (1503, 11):
        return "other placements" if seed == 1503 else "other openings"
    if grant == 36:
        return "discovery"
    return "later grants" if grant > 36 else None


def causal_brackets(flights, landmark):
    """Carry last-known and next-reachable receipts through actual bilateral tickets.

    A lab's admission of another grant supplies no edge between stations.
    Each station retains its own earlier receipts. The reverse pass propagates
    future bounds towards the senders of incoming tickets.
    """
    before = {}
    after = {}
    latest = {}
    for _, ticket, issue, receipt in flights:
        u, v = issue[0], receipt[0]
        if u == landmark:
            latest[u] = issue[2]
        if v == landmark:
            latest[v] = receipt[2]
        if u in latest:
            latest[v] = max(latest.get(v, latest[u]), latest[u])
        before[ticket] = latest.get(v)
    earliest = {}
    for _, ticket, issue, receipt in reversed(flights):
        u, v = issue[0], receipt[0]
        if v == landmark:
            earliest[v] = receipt[2]
        after[ticket] = earliest.get(v)
        if v in earliest:
            earliest[u] = min(earliest.get(u, earliest[v]), earliest[v])
    return {ticket: (before[ticket], after[ticket]) for ticket in before}


def measure():
    records = reader["load"](FREE / "books.json.gz") | reader["load"](
        FREE / "held-books.json.gz"
    )
    assert len(records) == 80
    tallies = defaultdict(
        lambda: {"marksPerGrant": Counter(), "arrivalGaps": Counter()}
    )
    bracketing = {}
    exceptions = {}
    for key, run in records.items():
        seed, mask = map(int, key.split("/"))
        original = seed == 1503 and mask == 11
        survey = reader["Reader"](reader["site_books"](seed, mask))
        original_book = []
        assert len(run["flights"]) == 64
        for grant, raw in enumerate(run["flights"], 1):
            _, legs = survey.read(raw, 47)
            group = cohort(seed, mask, grant)
            if original:
                original_book.extend((grant, t, s, r) for t, s, r in legs if r)
            if group is None:
                continue
            for sender, target in DIRECTIONS:
                target_readings = [
                    (ticket, issue[2], receipt[2])
                    for ticket, issue, receipt in legs
                    if receipt and issue[0] == sender and receipt[0] == target
                ]
                tally = tallies[group, sender, target]
                tally["marksPerGrant"][len(target_readings)] += 1
                for first, last in pairwise(target_readings):
                    assert first[0][:2] == last[0][:2] and last[0][2] == first[0][2] + 1
                    assert last[1] - first[1] == 3
                    gap = last[2] - first[2]
                    tally["arrivalGaps"][gap] += 1
                    if gap != 3:
                        exceptions.setdefault(
                            (group, sender, target),
                            dict(opening=key, grant=grant, first=first, second=last),
                        )
        if original:
            for h in (0, 47):
                bounds = causal_brackets(original_book, h)
                tickets = [
                    t
                    for g, t, s, r in original_book
                    if g == 36 and {s[0], r[0]} == {13, 26}
                ]
                bracketing[h] = [bounds[t] for t in tickets]
    assert bracketing[0] == [(1928, 1932)] * 2 + [(1930, 1932)] * 2 + [(1933, 1934)] * 2
    assert (
        bracketing[47] == [(1902, 1903)] * 2 + [(1905, 1906)] * 2 + [(1908, 1909)] * 2
    )
    rows = []
    for (group, sender, target), tally in sorted(tallies.items()):
        sizes, gaps = tally["marksPerGrant"], tally["arrivalGaps"]
        expected = {
            "discovery": 1,
            "later grants": 28,
            "other placements": 960,
            "other openings": 4096,
        }
        assert sum(sizes.values()) == expected[group]
        assert sum(gaps.values()) == sum(max(0, n - 1) * v for n, v in sizes.items())
        rows.append(
            dict(
                group=group,
                sender=sender,
                receiver=target,
                grants=sum(sizes.values()),
                grantsWithPeriods=sum(v for n, v in sizes.items() if n >= 2),
                arrivalGaps={str(k): v for k, v in sorted(gaps.items())},
                marksPerGrant={str(k): v for k, v in sorted(sizes.items())},
                firstException=exceptions.get((group, sender, target)),
            )
        )
    return {
        "cohorts": rows,
        "grant36Brackets": {str(k): v for k, v in bracketing.items()},
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    report = json.loads(json.dumps(measure()))
    archive = HERE / "periods.json"
    if args.record:
        with archive.open("x") as out:
            out.write(json.dumps(report, indent=2) + "\n")
    assert report == json.loads(archive.read_text())
    print(
        "Validated sender and receiver clocks on",
        sum(sum(row["arrivalGaps"].values()) for row in report["cohorts"]),
        "within-release recurrences and both grant-36 landmark comparisons.",
    )
