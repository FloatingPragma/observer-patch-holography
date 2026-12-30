"""Construct strictly ordered, equal-duration transfers on the full enrolled books."""

from fractions import Fraction
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
RELEASE = next(p for p in HERE.parents if p.name == "free_release")
CONTROL = (
    RELEASE
    / "source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/local_probe/clock_transfer/flight_pair/fork_echo/gate_controls"
)
MATCH = run_path(str(CONTROL / "matched/all_links.py"))


def instrument(shot, chart):
    books = {int(h): bytes.fromhex(page) for h, page in shot["words"].items()}
    graph = {
        (h, j): ([(h, j - 1)] if j else [])
        for h, page in books.items()
        for j in range(len(page))
    }
    for home, book in books.items():
        for port, target in enumerate(chart[home][0]):
            if target not in books:
                continue
            lane = 3 + chart[target][1].index(home)
            sends = P["payments"](book, port)
            receives = P["payments"](books[target], lane)
            for s, r in zip(sends, receives, strict=True):
                assert book[s] // 8 == books[target][r] // 8
                graph[target, r].append((home, s))
    pilots = []
    for home in shot["path"]:
        marks, _ = P["clocks"](books, chart, home)
        pilots.append([(home, j) for j in marks])
    return MATCH["prepare"](graph, pilots)


def clock_bounds(instrument, shot, chart):
    graph = instrument[0]
    homes = shot["path"]
    pilots = []
    for h in homes:
        page = bytes.fromhex(shot["words"][str(h)])
        ends, _ = P["clocks"]({h: page}, chart, h)
        pilots.append([(h, j) for j in ends])
    caller, target = pilots
    assert len(caller) == len(target) == 1025
    pins = {at: t for t, at in enumerate(caller, 1)}
    earliest, latest = {}, {}
    order = list(TopologicalSorter(graph).static_order())
    for v in order:
        earliest[v] = pins.get(v, max((earliest[p] for p in graph[v]), default=0))
    for v in reversed(order):
        if v in pins:
            latest[v] = pins[v]
        for p in graph[v]:
            latest[p] = min(latest.get(p, 1026), latest.get(v, 1026))
    assert earliest[target[0]] == 0 and latest[target[0]] == 1
    assert all(
        (earliest[v], latest[v]) == (j - 1, j) for j, v in enumerate(target[1:], 2)
    )


def boundary(model, leg):
    # Integer dates in half-period units, for the *closed* inequalities only.
    graph, signed, start, endpoint, prior, order, anchors = model
    dates = {}
    for v in order:
        earliest = max(
            (dates[u] + step * leg for u, step in prior[v].items()),
            default=-2 * len(graph),
        )
        if v in anchors:
            ch, j = anchors[v]
            dates[v] = 2 * j - ch - leg
            assert dates[v] >= earliest
        else:
            dates[v] = earliest
    full = {v: dates[start[v]] + endpoint[v] * leg for v in graph}
    assert all(full[u] <= full[v] for v, previous in graph.items() for u in previous)
    assert all(full[b] - full[a] == leg for a, b in signed.items())
    assert all(dates[u] + leg == 2 * j - ch for u, (ch, j) in anchors.items())


def main():
    for archive in (HERE.parent / "echo-202-1025.json.gz", HERE / "side-1025.json.gz"):
        data = P["load"](archive)
        chart = {int(h): row for h, row in data["chart"].items()}
        runs = words = tickets = 0
        for case in data["cases"].values():
            for shot in case["pulses"]:
                m = instrument(shot, chart)
                clock_bounds(m, shot, chart)
                boundary(m, 0)
                boundary(m, 1)
                shifts = (0, Fraction(1, 2))
                assert MATCH["check"](m, Fraction(1, 4), shifts) is None
                # Equal dates are forbidden on a strict causal path at d=1/2.
                assert MATCH["check"](m, Fraction(1, 2), shifts) is not None
                runs += 1
                words += len(m[0])
                tickets += len(m[1])
        print(
            archive.name,
            runs,
            "histories;",
            words,
            "words;",
            tickets,
            "paired transfers. Every 0 < d < 1/2 admits strict dates.",
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
