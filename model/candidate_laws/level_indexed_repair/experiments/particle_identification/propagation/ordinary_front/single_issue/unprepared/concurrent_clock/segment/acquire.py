"""Bracket the original seed-1480 passage with an earlier pilot at its own source."""

from collections import deque
import gzip
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "search.py"))
CONT = OLD["CONT"]
S, D, INLET = 1582, 3432, 3251


def route(near, prelude, science, first, sink):
    # Both pilots must enter the same independent last door. Once the prelude
    # has passed, the late pilot may leave through the previous payer, 1459.
    blocked = {sink, *science, *prelude} - {first, INLET}
    parent = {first: None}
    queue = deque([first])
    while queue and INLET not in parent:
        u = queue.popleft()
        for candidate in near[u]:
            v = int(candidate)
            if v not in parent and v not in blocked:
                parent[v] = u
                queue.append(v)
    path = [INLET]
    while path[-1] != first:
        path.append(parent[path[-1]])
    return [S, *reversed(path), D]


def run(parent, path, names, label, pilot):
    late = label.startswith("late")
    reverse = label.endswith("reverse")
    fund = label not in ("fund-off", "natural", "blank")
    quiet = label in ("science-off", "blank")
    preturn = not late and label != "natural"
    hole = {"stop-pilot": pilot[1], "stop-science": path[3]}.get(label)
    bank = CONT["reserve"](parent, [S, S, *path, *pilot])
    c0, d0 = bank.credit.copy(), bank.debit.copy()
    original = bank.hand.copy()
    actions = []
    if reverse:
        bank.priority = bank.priority.copy()
        bank.priority[D] = bank.priority[D, ::-1].copy()
    for u in (D, hole, path[0] if quiet else None):
        if u is not None:
            bank.stock[u] -= 1
            bank.stock[-1] += 1
    assert bank.stock[D] == 0

    def guide():
        for u, v in pairwise(pilot[1:]):
            side = bank.near[u].tolist().index(v)
            if side != bank.hand[u]:
                actions.append([u, int(bank.credit[u]), int(bank.debit[u]), int(bank.hand[u]), side])
                bank.hand[u] = side

    if preturn:
        from_side = int(bank.hand[S])
        side = (from_side - 1) % 3
        assert bank.near[S, side] == pilot[1] == 1689
        actions.append([S, int(c0[S]), int(d0[S]), from_side, side])
        bank.hand[S] = side
    if not late:
        guide()
    elapsed = 0
    if late:
        # Let the natural payment to 1711 occur before admitting the grant.
        while bank.debit[S] == d0[S]:
            bank.advance(limit=1)
            elapsed += 1
        assert int(bank.words(S)[-1]) % 8 == original[S]
        assert bank.near[S, bank.hand[S]] == pilot[1] == 1459
        guide()
    funded_at = None
    if fund:
        funded_at = [int(bank.credit[S]), int(bank.debit[S])]
        CONT["admit"](bank, [S], limit=0)
    limit = len(pilot) + len(path) + 8
    while not bank.settled and bank.credit[D] < c0[D] + 2 and elapsed < limit:
        bank.advance(limit=1)
        elapsed += 1
    assert bank.credit[D] == c0[D] + 2 or bank.settled
    touched = set(map(int, np.flatnonzero((bank.credit != c0) | (bank.debit != d0))))
    books = {}
    for u in sorted(touched | set(path) | set(pilot)):
        before = int(c0[u] + d0[u])
        books[u] = dict(address=names[u], issue=int(d0[u]), credit=int(c0[u]),
                        doors=bank.near[u].tolist(), priority=bank.priority[u].tolist(),
                        openingHand=int(original[u]), openingStock=int(parent.stock[u]),
                        closingStock=int(bank.stock[u]), words=bank.words(u)[before:].tobytes().hex())
    return dict(pilot=pilot, funds=funded_at, parking=[u for u in (D, hole, path[0] if quiet else None) if u is not None],
                changes=actions, reverse=reverse, books=books, settled=bank.settled)


def acquire():
    bank, path, names = OLD["specimen"](329)
    assert path[:4] == [1340, 1459, S, 1711] and path[-2:] == [3249, D]
    early, late = (route(bank.near, path[:2], path[2:], first, bank.a.sink) for first in (1689, 1459))
    assert not (set(early[1:-1]) & set(path))
    arms = {}
    for label in ("both","reverse","stop-pilot","stop-science","science-off","fund-off",
                  "natural","blank","late","late-reverse"):
        arms[label] = run(bank, path, names, label, late if label.startswith("late") else early)
    return dict(path=path, arms=arms)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
