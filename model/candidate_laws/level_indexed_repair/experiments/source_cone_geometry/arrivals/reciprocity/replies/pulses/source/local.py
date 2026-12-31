"""Compare intervals at three sites from matched local issues, without a launch record."""

from collections import Counter
from itertools import islice
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "three.py"))
R = T["R"]
ARMS = T["ARMS"]
PAIRS = ((520, 562), (284, 532), (370, 382))
Q = 144
FUTURE = range(3, 43)


def dial(path, doors):
    """Define an arbitrary phase zero by running the isolated steady-input rule."""
    empty = (0,)*len(path)
    state = empty, empty
    step = R["P"]["step"]
    for _ in range(Q):
        state, _ = step(path, state, doors)
    opening = state
    orbit, reports = [], []
    for _ in range(Q):
        orbit.append(state[0])
        state, paid = step(path, state, doors)
        reports.append(paid)
    assert state == opening
    lookup = {}
    for j in range(Q):
        word = tuple(orbit[(j+(i+1)//2) % Q][i] for i in range(len(path)))
        assert word not in lookup
        lookup[word] = j
    return lookup, reports


def local_books(books):
    """Separate the matching data from the first paid directions."""
    blocks, arrivals = {}, {}
    for u in T["OWNER"]:
        entries = [(got, paid) for got, paid in islice(R["blocks"](books, u, True), 259) if got]
        for j, (got, paid) in enumerate(entries):
            assert paid
            for ticket in got.values():
                assert ticket not in arrivals
                arrivals[ticket] = j
        blocks[u] = entries
    return blocks, arrivals


def sample(path, ticket, blocks, arrivals, shared, doors, steps):
    """Start with the call. Match later readings without access to any visit index."""
    word = []
    assert ticket in shared
    j = arrivals[ticket]
    for i, u in enumerate(path):
        entries = blocks[u]
        word.append(doors[u].index(next(iter(entries[j][1]))))
        if i+1 == len(path):
            break
        v = path[i+1]
        for back in range(3):
            assert j >= back
            sent = entries[j-back][1]
            if v in sent:
                assert sent[v] in shared
                j = arrivals[sent[v]]+back
                steps[back] += 1
                break
        else:
            raise AssertionError((u, v))
    return tuple(word)


def returns(books, shared, observer, payer):
    """Read whether a payment came between two of the observer's own issues."""
    values = {}
    prev = None
    for got, paid in islice(R["blocks"](books, observer, True), 260):
        assert len(paid) == 3 and paid[payer] in shared
        if prev is not None:
            if payer in got:
                assert got[payer] in shared
            values[prev] = payer in got
        prev = paid[payer]
    return values


def linked(books, shared, clocks):
    """Match the three calls through 375 and the two outward routes."""
    outgoing = {}
    for route in T["G"]["ROUTES"]:
        for i, u in enumerate(route):
            ref = route[i-1 if i else 1]
            for got, paid in islice(R["blocks"](books, u, True), 260):
                if not got:
                    continue
                t = got[ref]
                assert t in shared
                outgoing[t] = paid
    groups = []
    for anchor, paid in outgoing.items():
        if anchor[:2] != (375, 370) or paid[277] not in clocks:
            continue
        call = paid[277]
        ends = []
        for route, path in zip(T["G"]["ROUTES"], ARMS):
            ticket = anchor
            for v in route[1:]:
                ticket = outgoing[ticket][v]
            ends.append(outgoing[ticket][path[0]])
        if all(t in clocks for t in ends):
            groups.append(tuple(clocks[t] for t in (call, *ends)))
    assert len(groups) == 138
    return groups


def verify_transfer(reports, instruments, scores):
    ordered = (instruments[2], instruments[0], instruments[1])
    groups = [tuple(dial[word] for word, (dial, _) in zip(triple, ordered)) for triple in reports]
    # The first two comparisons choose the positive affine map on the
    # enrolled range. No unwrapping outside one period is claimed.
    elapsed = [tuple((x-y) % Q for x, y in zip(group, groups[0])) for group in groups]
    assert elapsed[1] == (1, 1, 1)
    for i, (a, b, c) in enumerate(elapsed[2:], 2):
        assert i == a == b == c
        scores["linked"] += 1


def compare(books, shared, doors, instruments, counts, steps):
    clocks = {}
    blocks, arrivals = local_books(books)
    for path, (near, far), (lookup, reports) in zip(ARMS, PAIRS, instruments):
        calls = [t for t in books[near] if t[:2] == (near, path[0])]
        readings = [sample(path, t, blocks, arrivals, shared, doors, steps)
                    for t in calls[69:214]]
        assert len(readings) == Q+1
        positions = [lookup[w] for w in readings]
        clocks.update(zip(calls[69:214], readings))
        assert len(set(positions)) == Q and positions[0] == positions[-1]
        for gap, phase in enumerate(positions):
            assert (phase-positions[0]) % Q == gap % Q
            counts["repeat" if gap == Q else "correct"] += 1
        for observer, payer in ((near, path[0]), (far, path[-1])):
            found = returns(books, shared, observer, payer)
            detector = observer, payer
            for j, phase in enumerate(positions, 70):
                exact = tuple(detector in reports[(phase+k) % Q] for k in FUTURE)
                shifted = tuple(detector in reports[(phase+k+1) % Q] for k in FUTURE)
                actual = tuple(found[observer, payer, j+k] for k in FUTURE)
                assert actual == exact
                counts["bits"] += len(actual)
                counts["near_tie" if observer == near else "far_tie"] += int(shifted == actual)
                counts["shifted_errors"] += sum(a != b for a, b in zip(actual, shifted))
    reports = linked(books, shared, clocks)
    verify_transfer(reports, instruments, counts)
    return reports


def check(cohorts=None):
    scores, steps = Counter(), Counter()
    for row in T["load"]():
        doors = {int(h): p[0] for h, p in row["contacts"].items()}
        instruments = [dial(path, T["tagged"](doors)) for path in ARMS]
        for trial in row["trials"]:
            books, shared = R["tickets"](row, trial)
            triples = compare(books, shared, doors, instruments, scores, steps)
            if cohorts is not None:
                cohorts.append((row["reverse"], tuple(trial["extra"]), triples))
    return dict(scores), dict(steps)


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
