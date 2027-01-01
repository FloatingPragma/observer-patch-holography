"""Recover five withheld books from other observers' prompt handoffs."""

from collections import defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRIALS = run_path(str(HERE / "branches.py"))
R = TRIALS["R"]
HIDDEN = {52, 79, 83, 108, 110}


def boundary(words, residents, hidden, expand=False):
    """Keep last receipt of each intake. Match payments by directed ordinal."""
    assert not hidden.keys() & words.keys()
    arrivals = defaultdict(deque)
    issues = defaultdict(list)
    # A worker with one more receipt than issues must have started empty.
    cold = (
        {u for u, w in words.items() if sum(2 * inc - 1 for inc, _ in w) == 1}
        if expand
        else set()
    )
    assert not cold & residents.keys()
    included = residents.keys() | cold
    for u in sorted(words.keys() & included):
        stamp = residents.get(u, 0)
        w = words[u]
        intake = None
        for i, (inc, v) in enumerate(w):
            if inc:
                stamp += 1
                intake = i
                if v in included:
                    if u in cold and stamp == 1:
                        assert i == 0 and v not in hidden
                        arrivals[v, u].append(None)
                        continue
                    j = i
                    while j + 1 < len(w) and w[j + 1][0]:
                        j += 1
                    arrivals[v, u].append((u, stamp + j - i))
            elif v in included:
                issues[u, v].append(
                    (u, stamp) if intake is not None and i <= intake + 3 else None
                )
    exterior = defaultdict(set)
    enters = defaultdict(list)
    for (u, v), launches in issues.items():
        if v in hidden:
            if None in launches:
                return None
            for event in launches:
                enters[event].append(v)
        else:
            for first, last in zip(launches, arrivals[u, v], strict=True):
                if first is not None and last is not None:
                    exterior[first].add(last)
    leaves = {(u, v): x for (u, v), x in arrivals.items() if u in hidden}
    return dict(exterior), dict(enters), leaves


def reachable(exterior, roots):
    known = set()
    todo = list(roots)
    for u in todo:
        if u in known:
            continue
        known.add(u)
        todo.extend(exterior.get(u, ()))
    return known


def infer(words, residents, hidden, origin, info):
    """No door words or passive readings at hidden sites are supplied."""
    if info is None:
        return None
    exterior, enters, exits = info
    leaves = {k: q.copy() for k, q in exits.items()}
    all_sources = [origin] + [x for q in leaves.values() for x in q]
    if not set(enters) <= reachable(exterior, all_sources):
        return None
    assert all(
        set(out + order) <= residents.keys() for out, order, _ in hidden.values()
    )
    if origin not in exterior and origin not in enters:
        return None
    assert origin[0] not in hidden
    seen = {origin: 0}
    direct = sum(len(enters.get(v, ())) for v in reachable(exterior, [origin]))
    expected = sum(map(len, enters.values()))
    taps = 0
    reply = {u: [] for u in hidden}
    labels = {u: [] for u in hidden}
    frontier = {origin}
    received = {}
    depth = 0
    budget = (len(hidden) + 1) * (1 + sum(map(len, words.values())))
    while frontier or received:
        # With no grants, each new arrival at a hidden site produces one
        # issue. A path can only visit a finite number of exterior closes.
        assert depth <= budget
        onward = defaultdict(list)
        nxt = set()

        def visit(close):
            if close not in seen:
                nxt.add(close)
            assert seen.setdefault(close, depth + 1) == depth + 1

        for event in frontier:
            for close in exterior.get(event, ()):
                visit(close)
            for u in enters.get(event, ()):
                onward[u].append(event[0])
                taps += 1
        for u, senders in received.items():
            doors, order, start = hidden[u]
            assert len(set(senders)) == len(senders) <= 3
            reply[u].extend((1, v) for v in sorted(senders, key=order.index))
            for _ in senders:
                v = doors[(start + len(labels[u])) % 3]
                reply[u].append((0, v))
                labels[u].append(depth)
                if v in hidden:
                    onward[v].append(u)
                else:
                    visit(leaves[u, v].popleft())
        depth += 1
        frontier, received = nxt, onward
    assert taps == expected and not any(leaves.values())
    return {u: tuple(w) for u, w in reply.items()}, labels, expected, direct


def prepare(panel, homes=HIDDEN):
    w, row = panel
    residents = {int(u): a[0] for u, a in row["start"].items() if a[2] == 1}
    assert len(residents) == 162 and homes <= residents.keys()
    hidden = {v: (*row["roster"][str(v)], row["start"][str(v)][3]) for v in homes}
    return {v: b for v, b in w.items() if v not in homes}, residents, hidden
