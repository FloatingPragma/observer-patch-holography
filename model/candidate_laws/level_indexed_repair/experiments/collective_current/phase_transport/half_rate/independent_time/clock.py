"""An elapsed-time comparison from external payments, without reading the phases."""
from collections import Counter
from itertools import groupby, pairwise
from pathlib import Path
from runpy import run_path

LAB = run_path(str(Path(__file__).resolve().with_name("paths.py")))


def passages(u, chart, tape, count):
    """Match two consecutive blocks by individual payment, retaining payloads."""
    turns, received, sent = [], Counter(), Counter()
    out, priority = chart[u]
    entries = {}
    groups = groupby(tape, key=lambda a: a % 8 >= 3)
    intake = None
    for incoming, block in groups:
        words = tuple(block)
        ports = tuple(w % 8 for w in words)
        assert max(ports) < 6
        if incoming:
            payers = tuple(priority[w-3] for w in ports)
            assert ports == tuple(sorted(set(ports)))
            received.update(payers)
            intake = (payers, words)
        else:
            targets = tuple(out[w] for w in ports)
            assert 0 < len(targets) <= 3 and len(set(targets)) == len(targets)
            sent.update(targets)
            if intake is not None:
                payers, heard = intake
                assert len(targets) == len(payers)
                for p in payers:
                    for q in targets:
                        a, b = (p, u, received[p]), (u, q, sent[q])
                        assert (a, b) not in entries
                        entries[a, b] = (u, p, q, heard, words), tuple(turns)
            turns.append((intake and intake[1], words))
            if min(sent[v] for v in out) > count:
                break
    return entries


def walk(events, steps, k):
    """Signed delays from anchor k. Do not equate any two receipts in a group."""
    events_on_path = [(a, b, k+j) for a, b, j in steps]
    record = []
    for a, b in pairwise(events_on_path):
        if (a, b) in events:
            record.append((1, *events[a, b]))
        else:
            record.append((-1, *events[b, a]))
    return record


def key(terms, memory):
    return [(sign, term, history[-memory:] if memory else ())
            for sign, term, history in terms]


def compare(paths, circuits, chart, exterior, n):
    outside = {p for path in paths for p, _, _ in path}
    assert outside.isdisjoint(set().union(*circuits))
    assert set(exterior) == outside
    events = {}
    for u in outside:
        events.update(passages(u, chart, exterior[u], n))
    measured = []
    for i, steps in enumerate(paths):
        visits = range(1, n) if i == 0 else range(2, n+1)
        traces = [walk(events, steps, k) for k in visits]
        example = key(traces[0], 0)
        if i == 0:
            assert all(sign == 1 for sign, *_ in example)
        assert all(key(t, 0) == example for t in traces)
        measured.append(traces)
    return measured
