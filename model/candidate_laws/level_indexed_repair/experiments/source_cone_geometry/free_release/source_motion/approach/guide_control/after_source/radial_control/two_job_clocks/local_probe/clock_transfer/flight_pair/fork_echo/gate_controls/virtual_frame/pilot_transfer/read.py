"""Calibrate two pilot clocks from signed transfers with their relative phase free."""

from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction as Q
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parent / "clock.py"))
OPTICS = CLOCK["OPTICS"]
NAMES = ("long", "reverse", "short", "withheld")
DOSES = ("222", "233")


def doors(signed):
    table = defaultdict(lambda: defaultdict(list))
    for (u, i), (v, j) in sorted(signed.items()):
        table[u][v].append((i, j))
    for neighbours in table.values():
        for pages in neighbours.values():
            assert all(a[1] < b[1] for a, b in zip(pages, pages[1:]))
    return table


def path(table, start, stop, contacts):
    """Earliest arrival at each reachable home after exactly this many transfers."""
    frontier = {start[0]: (start[1], ())}
    for _ in range(contacts):
        after = {}
        for u, (entry, trail) in frontier.items():
            for v, pairs in table[u].items():
                # The next issue must follow the arrival on this observer's own clock.
                k = bisect_right(pairs, (entry, float("inf")))
                if k < len(pairs):
                    issue, received = pairs[k]
                    if v not in after or received < after[v][0]:
                        after[v] = (received, trail + (((u, issue), (v, received)),))
        frontier = after
    if stop[0] in frontier and frontier[stop[0]][0] <= stop[1]:
        return frontier[stop[0]][1]
    return None


def weak_witness(instrument, hop, phase):
    graph, signed, first, received, parents, order, anchors = instrument
    scale = lcm(hop.denominator, phase.denominator)
    d = int(hop * scale)
    at = {}
    for u in order:
        lower = max(
            (at[p] + h * d for p, h in parents[u].items()),
            default=-2 * len(order) * scale,
        )
        if u in anchors:
            channel, n = anchors[u]
            target = int((n + phase * channel) * scale) - d
            assert lower <= target
            lower = target
        at[u] = lower
    date = {v: at[first[v]] + received[v] * d for v in graph}
    assert all(date[p] <= date[v] for v, earlier in graph.items() for p in earlier)
    assert all(date[b] - date[a] == d for a, b in signed.items())


def main():
    arms, witnesses = {}, {}
    events = tickets = 0
    for label, homes, graph, signed, axes in CLOCK["trials"]():
        guide, holding, dose, name = label.split("/")
        occupied = holding == "1"
        o, f = axes[:2]
        table = doors(signed)
        marks = {}
        for j in range(2, min(len(o), len(f)) + 1):
            if occupied:
                trail = path(table, o[j - 2], f[j - 1], 3)
            else:
                trail = path(table, f[j - 1], o[j - 1], 1)
            if trail:
                assert all(signed[a] == b for a, b in trail)
                marks[j] = trail
        arms[guide, occupied, dose, name] = marks
        instrument = OPTICS["prepare"](graph, (o, f))
        assert instrument[1] == signed
        for hop, phase in ((Q(0), Q(-1)), (Q(0), Q(0)), (Q(1, 4), Q(-1, 4))):
            weak_witness(instrument, hop, phase)
        # Interior point and two independently stated choices of travel time.
        for hop in (Q(1, 64), Q(1, 8)):
            assert OPTICS["check"](instrument, hop, (0, Q(1, 4))) is None
        # Either source holding alone permits the longer choice when independently rephased.
        independent = Q(1, 2) if occupied else Q(-1, 2)
        assert OPTICS["check"](instrument, Q(3, 8), (0, -independent)) is None
        # Check the weak limiting point and an interior point for the single-clock claim.
        one = OPTICS["prepare"](graph, (o,))
        weak_witness(one, Q(0), Q(0))
        weak_witness(one, Q(1, 2), Q(0))
        assert OPTICS["check"](one, Q(3, 8), (0,)) is None
        scope = [j for j in range(2, len(o) + 1) if path(table, o[j - 2], o[j - 1], 2)]
        assert scope
        events += len(graph)
        tickets += len(signed)

    def matched(guide, dose, name):
        return (
            arms[guide, False, dose, name].keys() & arms[guide, True, dose, name].keys()
        )

    picks = {dose: min(matched("bypass", dose, "long")) for dose in DOSES}
    assert picks == {"222": 22, "233": 17}
    for dose, j in picks.items():
        for name in NAMES:
            assert j in matched("bypass", dose, name)
            assert j not in matched("ring", dose, name)
        for occupied in (False, True):
            witnesses[dose, occupied] = arms["bypass", occupied, dose, "long"][j]
    assert len(arms) == 32 and (events, tickets) == (173836, 86854)
    for dose, j in picks.items():
        for arm, occupied in (("vacant", False), ("occupied", True)):
            hops = witnesses[dose, occupied]
            print(
                f"{dose} F{j} {arm}:",
                [(u % 1000, i, v % 1000, k) for (u, i), (v, k) in hops],
            )
    print("Two selected marks, six held bypass pairs, eight failing ring controls.")
    print("Two free-phase clocks: 3d-1 < phase < -d.  One clock: 0 < d < 1/2.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
