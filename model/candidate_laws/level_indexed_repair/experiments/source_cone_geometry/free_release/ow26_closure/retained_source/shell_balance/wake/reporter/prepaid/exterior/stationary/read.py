"""Fit a stationary optical chart to the prepaid source and exterior records."""

from graphlib import TopologicalSorter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

EXTERIOR = Path(__file__).resolve().parents[1]
READER = run_path(str(EXTERIOR / "read.py"))


def read_archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def check_chart(words, roster, positions, prefix=None):
    local, predecessors, marks = READER["ordered_tickets"](words, roster)
    order = list(TopologicalSorter(predecessors).static_order())
    if prefix is not None:
        _, _, first_marks = READER["ordered_tickets"](prefix, roster)
        assert all(marks[event] == mark for event, mark in first_marks.items())
        order = [event for event in order if event in first_marks] + [
            event for event in order if event not in first_marks
        ]
    times = {}
    stride = len(positions)
    for rank, event in enumerate(order):
        sender, receiver, _ = event
        travel = abs(positions[sender] - positions[receiver])
        assert 0 < travel < stride
        departure = stride * rank
        times[event] = (departure, departure + travel)

    # Each matched ticket has two different physical events. Check the time
    # at the appropriate end against every entry of each observer's notebook.
    for home, journal in local.items():
        dates = [times[event][0 if event[0] == home else 1] for event in journal]
        assert all(earlier < later for earlier, later in zip(dates, dates[1:]))
    assert times.keys() == marks.keys()
    return len(times), len(local)


def main():
    READER["check"]()  # Recheck the independent prices, report and funding controls.
    data = read_archive(EXTERIOR / "books.json.gz")
    formation = read_archive(EXTERIOR.parent / "books.json.gz")
    roster = data["roster"]
    positions = {home: x for x, home in enumerate(sorted(map(int, roster)))}
    stride = len(positions)
    clock_ratio = Fraction(
        stride**2 + positions[20] ** 2, stride**2 + positions[16] ** 2
    )
    assert clock_ratio == Fraction(2089, 2061)
    print(
        f"Ideal rate at 20 relative to 16: 1 in flat space, {clock_ratio} with the chosen conformal factor."
    )
    for site, donor in zip(("B", "C"), data["donors"], strict=True):
        row = data["rows"][str(donor)]
        prep = formation["rows"][str(donor)]
        print(f"{site}   budget   science tickets/homes   formation + science")
        for budget in range(4):
            shot = row["trials"][str(budget)]
            science = shot["tagged"]["words"]
            counts = check_chart(science, roster, positions)
            assert counts == check_chart(shot["plain"]["words"], roster, positions)
            prefix = prep["budgets"][str(budget)]["shots"]["plain"]["words"]
            # Concatenation preserves the setup before the later science batch.
            # Give every setup ticket an earlier date than every science ticket.
            # This also retains causal precedence between disjoint stations.
            initial = check_chart(prefix, roster, positions)
            combined = {
                home: prefix.get(home, "") + science.get(home, "")
                for home in sorted(set(prefix) | set(science))
            }
            total, homes = check_chart(combined, roster, positions, prefix)
            assert total == initial[0] + counts[0]
            print(
                f"{site}   {budget:>3}      {counts[0]:>3}/{counts[1]:<3}"
                f"                {total}/{homes}"
            )
        total, homes = check_chart(row["joint"], roster, positions)
        print(f"{site}   simultaneous nine grants: {total} tickets, {homes} homes")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
