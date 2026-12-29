"""Causal annotation of actual paired tickets. No service dates or path solver."""

from collections import Counter, defaultdict, deque
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
clock = runpy.run_path(str(HERE.parent / "clocks.py"))


def read(group, h, start, modulus=3):
    """Emit on arrival of the appointed ticket from 0. Return intake readings.

    Each site consumes its own book in order. Interleaving across sites
    matters only when waiting for a matching payment from another site.
    """
    assert set(group) == clock["ZONES"][h] and modulus > 0
    # In this panel the two centres split the four leaves between them.
    centres = set(group[h][0]) - {0}
    assert len(centres) == 2 and all(u % 2 == 0 for u in centres)
    leaves = set()
    for c in centres:
        near = set(group[c][0])
        assert len(near) == 3 and h in near and near <= group.keys()
        assert not leaves & (near - {h})
        for v in near - {h}:
            assert v % 2 and set(group[v][0]) & group.keys() == {c}
        leaves.update(near - {h})
    assert len(leaves) == 4 and h % 2

    waiting = defaultdict(deque)
    books = {v: deque(clock["groups"](site)) for v, site in group.items()}
    active = dict.fromkeys(group)
    elapsed = previous = None
    stamps, edges = [], []
    appointment = 0
    while any(books.values()):
        progress = False
        for v, stream in books.items():
            while stream:
                issue, peers = stream[0]
                if issue:
                    for k, s in enumerate(peers):
                        if s in group:
                            waiting[v, s].append(active[v] if k < 3 else None)
                    active[v] = None
                else:
                    if any(s in group and not waiting[s, v] for s in peers):
                        break
                    inputs = {waiting[s, v].popleft() for s in peers if s in group}
                    inputs.discard(None)
                    assert len(inputs) <= 1
                    phase = (inputs.pop() + v % 2) % modulus if inputs else None
                    if v == h:
                        appointment += int(0 in peers)
                        if 0 in peers and appointment == start:
                            assert phase is None and previous is None
                            elapsed = previous = phase = 0
                        elif phase is not None:
                            assert previous is not None
                            elapsed += (phase-previous) % modulus or modulus
                            previous = phase
                        stamps.append((len(peers), elapsed if phase is not None else None))
                        if 0 in peers:
                            edges.append(len(stamps)-1)
                    active[v] = phase
                stream.popleft()
                progress = True
        assert progress
    assert not any(waiting.values()) and 1 <= start <= len(edges)
    return stamps, edges


def score():
    counts = Counter()
    control = Counter()
    for setting, sites in clock["records"](held=True):
        offers = list(clock["broadcasts"](sites[0]))
        for a, b in combinations(clock["LISTENERS"], 2):
            paired = [e for e in offers if a in e and b in e]
            if len(paired) < 2:
                continue
            forecasts = {}
            references = {}
            for h in (a, b):
                group = clock["subset"](sites, clock["ZONES"][h])
                start = paired[0][h]
                stamps, edges = read(group, h, start)
                # Independent retrospective check using all signed paths.
                graph, marks, incoming = clock["graph"](group)
                dates = clock["label"](graph)
                tickets = incoming[0, h]
                assert [v[1]-1 for v in tickets] == edges
                ref, zero = dates[tickets[start-1]]
                width = stamps[edges[start-1]][0]
                for i, e in enumerate(paired[1:]):
                    slot = e[h]-1
                    event = tickets[slot]
                    component, finish = dates[event]
                    w, duration = stamps[edges[slot]]
                    assert w == len(marks[event][1])
                    if duration is not None:
                        assert component == ref and finish-zero == 2*duration
                    if component == ref and width == w:
                        references[h, i] = (finish-zero)//2
                    if duration is not None and w == width:
                        forecasts[h, i] = duration, edges[slot] - edges[start-1]
            for i in range(len(paired)-1):
                if (a, i) not in references or (b, i) not in references:
                    continue
                truth = references[a, i]
                assert truth == references[b, i]
                available = 0
                for h in (a, b):
                    if (h, i) in forecasts:
                        observed, intakes = forecasts[h, i]
                        assert observed == truth
                        control[observed-intakes] += 1
                        available += 1
                counts[available] += 1
    return counts, control


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(score())
