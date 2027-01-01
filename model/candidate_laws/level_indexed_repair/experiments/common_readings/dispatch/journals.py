"""Reconstruct a timed exchange from unmarked payment words on the registered opening."""
from bisect import bisect_left
from collections import deque
from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement
from opening import prepare
from boundary import survey

ADA = 0
PARTNERS = (7, 25, 8, 50, 32, 194, 200, 151, 781)


@dataclass
class Book:
    incoming: dict
    outgoing: dict
    slots: np.ndarray


def journal(opening, u, words):
    # For each contact, list each paid issue at the payer's then current
    # credit and each receipt at its own new credit. Only opcodes are read.
    op = words & 7
    count = np.cumsum(op >= 3, dtype=np.int32)
    slots = op[op >= 3] - 3
    incoming = {int(v): (np.flatnonzero(slots == i) + 1).astype(np.int32)
                for i, v in enumerate(opening.priority[u]) if v >= 0}
    outgoing = {int(v): count[op == i] for i, v in enumerate(opening.near[u])
                if v != opening.sink}
    return Book(incoming, outgoing, slots)


def acquire(seed, reverse_priority=False, reverse=False):
    opening = prepare(4, stock=4, seed=seed, reverse_priority=reverse_priority)
    assert opening.bea == 7
    bank = Settlement(opening).advance(reverse=reverse)
    assert bank.settled
    return bank


def first_thin(words):
    # Observe full turns alternating with groups of three receipts.
    # Once Ada's initial stock has cleared she turns once per intake credit.
    op = words & 7
    start = 0
    while True:
        offset = 2*start
        assert all(k < 3 for k in op[offset:offset+3])
        if not all(k >= 3 for k in op[offset+3:offset+6]):
            return start+1
        start += 3


def wave(books, origins):
    """Earliest credit downstream of any given local mark, without using Ada.

    A later issue on the same contact cannot beat an earlier one. Earlier
    arrivals can forward on every ticket available to later arrivals.
    """
    reached = dict(origins)
    pending = deque(reached)
    while pending:
        u = pending.popleft()
        for v, sends in books[u].outgoing.items():
            if v == ADA:
                continue
            i = bisect_left(sends, reached[u])
            if i == len(sends):
                continue
            receipt = int(books[v].incoming[u][i])
            if v not in reached or receipt < reached[v]:
                reached[v] = receipt
                pending.append(v)
    return reached


def blind(opening, first_door, books, payers):
    """Use Ada's first door. All subsequent Ada entries stay closed."""
    assert ADA not in books and ADA not in payers
    panel = survey(opening, payers, first_door=first_door)
    # After g full intake groups, g+1 payments per neighbour precede
    # the launch. Their next receipt from Ada is the first eligible one.
    launch = panel.thin_launch
    assert launch % 3 == 1
    preceding = 1 + (launch-1)//3
    outgoing = {v: int(books[v].incoming[ADA][preceding]) for v in panel.neighbors}
    outward = wave(books, outgoing)
    results = {}
    for partner in PARTNERS:
        mark = outward[partner]
        returning = wave(books, {partner: mark})
        first = {}
        for u in panel.neighbors:
            issues = books[u].outgoing[ADA]
            k = bisect_left(issues, returning[u]) if u in returning else len(issues)
            first[u] = k+1 if k < len(issues) else None
        prefix = panel.forecast(first)
        complete = panel.forecast(first, complete=True)
        assert set(complete) <= set(prefix)
        results[partner] = dict(turn=mark, first=first, possible=prefix, completed=complete)
    return results, panel


def predict(bank):
    opening = bank.a
    payers = {int(u): bank.words(u) for u in opening.priority[ADA]}
    books = {int(u): journal(opening, u, bank.words(u))
             for u in np.flatnonzero(opening.active) if u != ADA}
    results, panel = blind(opening, int(bank.words(0)[0] & 7), books, payers)
    return panel.thin_launch, results, panel, books
