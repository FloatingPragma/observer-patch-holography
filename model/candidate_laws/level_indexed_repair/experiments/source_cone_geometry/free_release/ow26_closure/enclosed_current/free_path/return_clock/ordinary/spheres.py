"""Independent reading of first payments, held-out prices and order controls."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "weigh.py"))
candidates = run_path(str(HERE / "select_routes.py"))["candidates"]
preparations = run_path(str(HERE / "orders.py"))["preparations"]
tape, tickets = LAB["tape"], LAB["tickets"]


def survey(panel):
    sink = panel["sink"]
    chart = {int(h): v for h, v in panel["chart"].items()}
    assert set(panel["probes"]) == set(panel["chart"])
    roster, targets = {}, {}
    for h, doors in chart.items():
        assert len(doors) == 3
        assert all(v == sink or ((h-v) % 2 and h in chart[v]) for v in doors)
        roster[h] = [doors, [v if v != sink else -1 for v in sorted(doors)]]
    for h in chart:
        shot = panel["probes"][str(h)]
        flow, paid = tickets(shot, roster, sink)
        assert paid == {h: 1}
        (payer, target), = flow
        assert payer == h
        targets[h] = target
    return chart, roster, targets


def phase_at(book, priority, f):
    if book[0] < 3:
        return 0
    assert priority[book[0]-3] == f
    return 1


def observe(row, sites, roster, sink):
    c, a, b, f, u, v, w, x, y = sites
    phase = phase_at(tape(row["clock"], w), roster[w][1], f)
    raw, counts, prefix, prices = LAB["compare"](row, c, a, b, f, phase, roster, sink)
    return phase, raw, counts, prefix, prices


def initial(trials, sites, roster, sink, stats):
    c, a, b, f, u, v, w, x, y = sites
    assert set(trials) == {"00", "01", "10", "11"}
    for label, row in trials.items():
        phase, raw, counts, prefix, prices = observe(row, sites, roster, sink)
        _, difference, _ = LAB["reading"](tape(row["silent"], c), roster[c][1], a, b, f)
        assert difference[0]-difference[1] == prices[0]-prices[1]
        tickets(row["silent"], roster, sink)
        flow, _ = tickets(row["flight"], roster, sink)
        i, j = map(int, label)
        assert flow == Counter({(u, a): i, (v, b): j})
        assert prices == (2-i, 2-j)
        stats["raw"] += raw[0]-raw[1] != prices[0]-prices[1]
        stats["offset"] += counts != prices
        stats["trials"] += 1


def verify_flight(flow, funds, targets, chart):
    expected = Counter()
    for h, n in funds.items():
        if n == 4:
            expected.update((h, v) for v in chart[h])
        elif n == 2:
            expected[h, targets[h]] += 1
        else:
            assert n == 1
    assert flow == expected


def reversed_orders(row, pair, panel, sites, roster):
    sink = panel["sink"]
    answers = {}
    for label, order in (("rs", pair), ("sr", pair[::-1])):
        arm = row[label]
        assert arm["outside"] == [panel["probes"][str(h)] for h in order]
        answers[label] = observe(arm, sites, roster, sink)
    # Disjoint until the joint exposure, so swapping the purchases cannot
    # permute entries within a book, even at their four endpoints.
    first, second = row["rs"]["outside"]
    assert len(first) == len(second) == 2 and first.keys().isdisjoint(second)
    p, raw, _, _, bids = answers["rs"]
    q, shifted, _, _, other = answers["sr"]
    assert (p, q) == (0, 1)
    assert shifted == (raw[0]+1, raw[1]+1) and bids == other
    return answers


def controls(cases, sites, panel, chart, roster, targets, stats):
    c, a, b, f, u, v, w, x, y = sites
    plan = list(preparations(chart, targets, sites))
    assert set(cases) == {label for label, _, _ in plan}
    answers = {}
    for label, funds, pair in plan:
        row = cases[label]
        flow, _ = tickets(row["flight"], roster, panel["sink"])
        verify_flight(flow, funds, targets, chart)
        answer = reversed_orders(row, pair, panel, sites, roster)
        assert answer["rs"][-1] == (tuple(2-int(i) for i in label)
                                   if len(label) == 2 else (1, 1))
        answers[label] = answer
        stats["orders"] += 1
    if "00" in cases:
        # The cost differs even though the entire local prefix agrees.
        assert answers["00"]["rs"][3] == answers["11"]["sr"][3]
        stats["prefix"] += 1
        stats["whole"] += (tape(cases["00"]["rs"]["clock"], c)
                           == tape(cases["11"]["sr"]["clock"], c))
    if "turn" in cases:
        for label in ("rs", "sr"):
            sample = cases["direct"][label]
            assert sample == cases["turn"][label]
            for h in (u, v):
                start = tape(sample["clock"], h)[0]
                assert chart[h][start] == targets[h]
                assert tape(cases["single"][label]["clock"], h)[0] == (start+1) % 3
            stats["matched"] += 1


def check():
    spheres = LAB["load"](HERE / "spheres.json.gz")
    orders = LAB["load"](HERE / "orders.json.gz")
    assert set(spheres) == set(orders) == {
        f"{level}/{seed}" for level in range(4) for seed in (1477, 2026)}
    stats = Counter()
    for key, panel in spheres.items():
        chart, roster, targets = survey(panel)
        stats["survey"] += len(targets)
        expected = set()
        for sites in candidates(chart, panel["probes"]):
            name = "/".join(map(str, sites))
            expected.add(name)
            initial(panel["pairs"][name], sites, roster, panel["sink"], stats)
            controls(orders[key][name], sites, panel, chart, roster, targets, stats)
        assert set(panel["pairs"]) == set(orders[key]) == expected
    assert stats == {"survey": 6768, "trials": 2536, "offset": 2231, "raw": 836,
                     "orders": 3949, "prefix": 634, "whole": 154, "matched": 942}
    print(dict(stats))
    return stats


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
