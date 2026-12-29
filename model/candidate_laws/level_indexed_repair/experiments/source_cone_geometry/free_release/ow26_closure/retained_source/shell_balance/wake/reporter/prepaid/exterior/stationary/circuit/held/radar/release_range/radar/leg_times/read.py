"""Project two bilaterally identified radar traces onto observer 27's receipt dates."""

from fractions import Fraction
from graphlib import TopologicalSorter
from itertools import accumulate, pairwise
from pathlib import Path
from runpy import run_path

RADAR = Path(__file__).resolve().parents[1]
reader = run_path(str(RADAR / "read.py"))


def chronology(local):
    """Split each ticket into its issue and receipt. Preserve every local order."""
    before = {}
    for home, tickets in local.items():
        for i, ticket in enumerate(tickets):
            parents = {(home, tickets[i - 1])} if i else set()
            if home == ticket[1]:
                parents.add((ticket[0], ticket))
            before[home, ticket] = parents

    ancestors = {}
    for event in TopologicalSorter(before).static_order():
        ancestors[event] = set().union(*(ancestors[p] | {p} for p in before[event]))
    return ancestors


def extend(ancestors, fixed):
    """Witness a strict causal dating of *all* endpoints, in rational units."""
    dates = dict(fixed)
    for event, past in ancestors.items():
        if event in fixed:
            continue
        lower = max((dates[p] for p in past if p in dates), default=None)
        upper = min((t for e, t in fixed.items() if event in ancestors[e]), default=None)
        if lower is None:
            lower = (upper if upper is not None else Fraction(0)) - 2
        if upper is None:
            upper = lower + 2
        assert lower < upper
        dates[event] = (lower + upper) / 2
    assert all(dates[p] < dates[e] for e, past in ancestors.items() for p in past)


def check(data, cut):
    trial = data["rows"]["B3/0/23"][cut]
    shot = trial["shots"]["27/6/2/0/parked/coupon"]
    report = reader["observe"](shot, 27, 23, data["roster"], data["sources"], "B3")
    assert trial["target"] == 23 and report["preserved"] and report["paid_before"] == 0
    legs = report["legs"][0] + report["legs"][1]
    assert legs == [(27, 20, 1), (20, 23, 1), (23, 20, 1), (20, 27, 1 if cut == 0 else 2)]
    chain = [(home, t) for t in legs for home in t[:2]]
    local, _, _ = reader["ordered"](shot["words"], data["roster"])
    past = chronology(local)
    assert all(x in past[y] for x, y in pairwise(chain))

    def receipts(home):
        return [(home, t) for t in local[home] if t[1] == home]

    opening = shot["opening"]["27"][0]
    anchors = {event: Fraction(date) for date, event in enumerate(receipts(27), opening + 1)}
    end = 3 if cut == 0 else 6
    assert anchors[chain[-1]] == end
    bounds = [
        (
            max(t for point, t in anchors.items() if point in past[e]),
            min(t for point, t in anchors.items() if e in past[point]),
        )
        for e in chain[:-1]
    ]
    expected = [(2, 3)] * 7 if cut == 0 else [(2, 3)] * 2 + [(5, 6)] * 5
    assert bounds == expected

    # Test both clocks on complete receipt intervals independent of launch phase.
    by_date = {t: e for e, t in anchors.items()}
    r = receipts(20)
    if cut == 0:
        assert len(r) == 3 and by_date[2] in past[r[0]] and r[2] in past[by_date[3]]
    else:
        assert len(r) == 4 and r[0] in past[by_date[3]]
        assert by_date[5] in past[r[2]] and r[3] in past[by_date[6]]
    assert (r[0], r[1 if cut == 0 else 3]) == (chain[1], chain[5])

    # Same four positive transit times and same waits at 23 and on 20's return.
    durations = [Fraction(1, 10)] * 7
    if cut:
        durations[1] = Fraction(3)
    start = end - sum(durations)
    dates = list(accumulate(durations, initial=start))
    fixed = dict(anchors)
    fixed.update(zip(chain, dates, strict=True))
    extend(past, fixed)
    print(f"Cut {cut}: consecutive chain gaps {', '.join(map(str, durations))} P; "
          f"{len(past)} endpoints agree. Return at credit {end}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = reader["load"](RADAR / "books.json.gz")
    for cut in (0, 2):
        check(data, cut)
    print("20 receives twice more between arrival and outward issue on the long shot. "
          "Its first two full receipt intervals together span <P versus >2P.")
