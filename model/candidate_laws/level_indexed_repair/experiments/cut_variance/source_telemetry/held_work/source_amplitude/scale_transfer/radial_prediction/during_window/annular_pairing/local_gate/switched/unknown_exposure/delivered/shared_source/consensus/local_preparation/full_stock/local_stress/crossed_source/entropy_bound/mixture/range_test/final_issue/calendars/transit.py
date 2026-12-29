"""Read the seventh exchange at its four actual journal events, including both issues."""

from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
CAL = run_path(str(HERE / "read.py"))
RANGE = CAL["RANGE"]
READER = run_path(str(RANGE / "read.py"))


def probe_nodes(graph, arm):
    books = {}
    for home, peer in ((45, 66), (66, 45)):
        key = str(home)
        origin = arm["origins"][key]
        words = arm["ordinary"]["words"][key]
        decoded = READER["decode"](words, origin, home)
        books[home] = [e for e in decoded if e["peer"] == peer]
    call, heard = list(READER["pair"](books[45], books[66]))[6]
    reply, back = next(READER["pair"](books[66], books[45], heard["page"]))
    nodes = []
    for home, e in ((45, call), (66, heard), (66, reply), (45, back)):
        nodes.append(
            graph.starts[home] + e["page"] - arm["origins"][str(home)]["version"]
        )
    assert call["ticket"] == [45, 0, 659] and reply["ticket"] == [66, 2, 683]
    return nodes


def evaluate(graph, nodes):
    # All 45 receipt instants stay fixed in that observer's units. The other
    # word events can take any order-compatible dates in that convention.
    after, order = CAL["edges"](graph, "all")
    clock = {i: t for i, (h, t) in graph.anchors.items() if h == 45}
    earliest = [None] * graph.count
    latest = [None] * graph.count
    for i in order:
        if i in clock:
            assert earliest[i] is None or earliest[i] <= clock[i]
            earliest[i] = clock[i]
        for j in after[i]:
            if earliest[i] is not None:
                earliest[j] = (
                    earliest[i]
                    if earliest[j] is None
                    else max(earliest[j], earliest[i])
                )
    for i in reversed(order):
        values = [latest[j] for j in after[i] if latest[j] is not None]
        latest[i] = min(values) if values else None
        if i in clock:
            assert latest[i] is None or clock[i] <= latest[i]
            latest[i] = clock[i]
    bounds = [(earliest[i], latest[i]) for i in nodes]
    (ls, us), (lr, ur), (lq, uq), (lf, uf) = bounds
    assert lf == uf and ls <= lr <= lq <= lf and us <= ur <= uq <= uf
    # Actual causal order is send, remote receipt, remote issue, caller receipt.
    # The exact projection onto this chain is its three order inequalities plus
    # these intervals. Check complete-DAG extensions at both extreme allocations.
    shortest = [us, max(us, lr), uq, lf]
    longest = [ls, ur, max(ur, lq), lf]

    def extension(dates, *, scale=1, gap=0):
        assigned = {i: scale * t for i, t in clock.items()} | dict(
            zip(nodes, dates, strict=True)
        )
        time = [min(assigned.values()) - graph.count * gap] * graph.count
        for i in order:
            if i in assigned:
                assert time[i] <= assigned[i]
                time[i] = assigned[i]
            for j in after[i]:
                time[j] = max(time[j], time[i] + gap)
        assert all(time[i] == v for i, v in assigned.items())

    def transit(dates):
        s, r, q, f = dates
        return (r - s) + (f - q)

    extension(shortest)
    extension(longest)
    assert transit(shortest) == max(0, lr - us) + lf - uq
    assert transit(longest) == lf - ls - max(0, lq - ur)
    # Fix the same positive time for both legs on each placement. Grant every
    # causal arrow at least one integer subunit in the certificate.
    quarter = graph.count + 1
    witness = [4 * ls + 1, 4 * ls + 3, 4 * lf - 2, 4 * lf]
    extension([v * quarter for v in witness], scale=4 * quarter, gap=1)
    assert witness[1] - witness[0] == witness[3] - witness[2] == 2
    return dict(
        equalLegDatesInQuartersOf45Tick=witness,
        eventBounds=bounds,
        lowerCalendar=shortest,
        upperCalendar=longest,
        totalTransitClosure=[transit(shortest), transit(longest)],
    )


def run():
    roster = next(
        c[1] for c in CAL["FLIGHTS"]["SURVEY"]["cases"]() if c[0] == "1500/11/annulus"
    )
    with gzip.open(RANGE / "range-books.json.gz", "rt") as f:
        books = json.load(f)
    result = {}
    for placement in ("10", "11"):
        arm = books[placement]["stages"]["after96"]
        graph = CAL["events"](roster, arm["ordinary"]["words"], arm["origins"])
        result[placement] = evaluate(graph, probe_nodes(graph, arm))
    return result


if __name__ == "__main__":
    from argparse import ArgumentParser

    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    path = HERE / "transit.json"
    result = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    if args.record:
        path.write_text(result)
    assert path.read_text() == result
    print(result)
