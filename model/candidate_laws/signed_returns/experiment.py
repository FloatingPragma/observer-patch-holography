"""Replay the three readers on actual signed tickets. Run as a module from the root."""

import json
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..level_indexed_repair import Settlement, prepare
from .chart import chart
from .field import check_field, support
from .flight import device, forecast, prepare_probe
from .phase import read
from .replay import locations, solve
from .service import run

# level, even author, verified chart radius
PATCHES = ((2, 30, 3), (3, 766, 5), (4, 916, 9), (202, 1338, 10))
CASES = ((3, 5), (5, 3), (2, 1), (1, 3))
RESULTS = Path(__file__).with_name("results.json")


def links(reports):
    """Preserve each listener's ordered nonblank receipts from each author."""
    d = defaultdict(list)
    for (u, v, n), record in sorted(reports.items()):
        d[u, v].append(record)
    return d


def record(h, name, reports):
    h.update(f"{name}\n".encode())
    for (u, v, n), (s, t, x) in sorted(reports.items()):
        h.update(f"{u},{v},{n},{s},{t},{x}\n".encode())


def distance(near, books):
    """Shortest number of doors to a collector, with a single absorbing row."""
    from collections import deque

    sink = len(near) - 1
    dist = {u: 1 for u in books if sink in near[u]}
    queue = deque(dist)
    while queue:
        u = queue.popleft()
        for v in near[u]:
            if v != sink and v not in dist:
                dist[v] = dist[u] + 1
                queue.append(v)
    return dist


def delivery_bound(adj, books, d, stock):
    """Each step requires an answer from every direction, even for zero."""
    dist = distance(adj, books)
    for u in books:
        bound = (dist[u] + 1 - u % 2) // 2
        for v in adj[u]:
            if v in books:
                assert len(d[u, v]) <= bound
                if stock == 4:
                    assert len(d[u, v]) == bound
    return max(dist[u] for u in books)


def trial(level, root, radius, stock, reverse):
    a = prepare(level, stock=stock, reverse_priority=reverse)
    adj = a.near.tolist()
    pos = chart(adj, root, radius)
    pulse = {root: 1}
    bank = Settlement(a)
    streamed = run(bank, pulse)
    other = Settlement(a).advance(reverse=True)
    assert bank.settled and other.settled and bank.fingerprint() == other.fingerprint()
    assert np.array_equal(bank.tape, other.tape)
    books = {int(h): other.words(h).tobytes() for h in np.flatnonzero(a.active)}
    index = locations(adj, a.priority.tolist(), books)
    summary = {}
    h = sha256()

    def replay(name, opening):
        answers = solve(adj, books, index, opening, keep=keep)
        assert answers.keys() == streamed.keys()
        if keep and name == "pulse":
            assert answers == streamed
        record(h, (keep, name), answers)
        return links(answers)

    for keep in (True, False):
        d = replay("pulse", pulse)
        row = summary["kept" if keep else "forgot"] = {}
        row["depth"] = delivery_bound(adj, books, d, stock)
        row["field"] = check_field(adj, d, keep)
        central = d[root, adj[root][0]]
        assert [q for _, _, q in central[:3]] == [
            1,
            Fraction(1, 3),
            Fraction(-13 if keep else 5, 27),
        ]
        assert all(
            d[u, v][1][2] == Fraction(1, 9)
            for v in adj[root]
            for u in adj[v]
            if u != root
        )
        if keep:
            row["conserved"] = support(root, adj, d, radius)
        quiet = replay("quiet", {})
        assert all(q == 0 for line in quiet.values() for _, _, q in line)
        d = replay("clock", prepare_probe(pos))
        phases = read(d, adj, root, pos, radius, control=not keep)
        for key in (
            "count",
            "missing",
            "late",
            "pairs",
            "aliases",
            "wrong",
            "rejected",
        ):
            row[key] = sum(x[key] for x in phases)
        for rounded in (False, True):
            assert forecast(d, adj, root, pos, radius, rounded)[2] is None
        row["launches"] = row["exact"] = row["rounded"] = 0
        for i, j in CASES:
            if i + j >= radius:
                continue
            for sign in (1, -1):
                case = (i, j, sign)
                row["launches"] += 1
                d = replay(case, prepare_probe(pos, case))
                for label in ("exact", "rounded"):
                    left, right, guess, third, ok = forecast(
                        d, adj, root, pos, radius, label == "rounded"
                    )
                    passed = bool(guess and guess[0] == case and ok)
                    if keep:
                        assert passed, (case, left, right, guess, third)
                    row[label] += int(passed)
    info = dict(
        level=level,
        root=a.address(root),
        index=root,
        radius=radius,
        listeners=[v for v, _ in device(adj, pos, root)],
        signed=len(streamed),
        **summary,
    )
    return info, {
        "stock": stock,
        "reverse": reverse,
        "tape": sha256(bank.tape).hexdigest(),
        "signed": h.hexdigest(),
    }


def panel(patch):
    answer = None
    runs = []
    for stock in (4, 2):
        for reverse in (False, True):
            result, hashes = trial(*patch, stock, reverse)
            if answer is None:
                answer = result
            assert result == answer
            runs.append(hashes)
    return dict(**answer, runs=runs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    expected = json.loads(RESULTS.read_text(encoding="utf-8"))
    for patch, receipt in zip(PATCHES, expected, strict=True):
        assert panel(patch) == receipt
        print("Verified", patch, flush=True)
