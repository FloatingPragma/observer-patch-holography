"""Identify the receiver's appointment without opening its book."""

from collections import defaultdict, deque
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path
from typing import NamedTuple


HERE = Path(__file__).resolve().parent
sample = run_path(str(HERE / "gap_books.py"))
DIGEST = "ca620d712fc0b01aa807cebccca376e8ceda8e004f03c2c008e2fc7c06c85cfa"


class Intake(NamedTuple):
    tickets: tuple
    reserve: int
    last: int | None
    credit: int


class Book:
    """Index numbered directed contacts. Intake indices start at zero."""

    def __init__(self, site, *, after_intake=None):
        near, priority, words = site
        self.near = tuple(near)
        self.intakes = []
        self.received = defaultdict(list)
        self.paid = defaultdict(list)
        self.dispatch = []
        reserve, last, credit = 3, None, 0
        for issue, group in groupby((w & 7 for w in bytes.fromhex(words)), lambda s: s < 3):
            slots = list(group)
            if issue:
                for j, side in enumerate(slots):
                    assert last is None or side == (last + 1) % 3
                    v = near[side]
                    immediate = self.intakes and j < 3
                    i = len(self.intakes) - 1 if immediate else None
                    self.paid[v].append(i)
                    if immediate:
                        self.dispatch[i].append((v, len(self.paid[v])))
                    last = side
                reserve -= len(slots)
                assert reserve >= 0
            else:
                assert slots == sorted(set(slots)) and max(slots) < 6
                tickets = []
                for slot in slots:
                    v = priority[slot - 3]
                    self.received[v].append(len(self.intakes))
                    tickets.append((v, len(self.received[v])))
                credit += len(slots)
                door = near[last] if last is not None else None
                self.intakes.append(Intake(tuple(tickets), reserve, door, credit))
                self.dispatch.append([])
                reserve += len(slots)
                if after_intake is not None and credit == after_intake[0]:
                    reserve += after_intake[1]


def openings(fresh=False):
    digest = sha256()
    file = HERE / "joint.jsonl.gz" if fresh else sample["FILE"]
    with gzip.open(file, "rb") as f:
        for (level, seed), line in zip(sample["cases"](fresh), f, strict=True):
            digest.update(line)
            row = json.loads(line)
            assert row["law"] == "level_indexed_repair/0.1"
            assert row["settings"] == dict(level=level, seed=seed, stock=4, reverse_priority=False)
            sites = {int(h): site for h, site in row["sites"].items()}
            assert sorted(sites) == sample["panel"]({u: s[0] for u, s in sites.items()}, level)
            yield level, seed, {u: Book(s) for u, s in sites.items()}
    expected = "175a508e1ce708107ac7be2fcd209e542809fe04a2b2ea4625f17f83d226f7eb" if fresh else DIGEST
    assert digest.hexdigest() == expected


def appointments(books, source, i, target, limit=12):
    """Report other payers' ticket numbers at the predicted reception.

    A signed walk goes back through a receipt or forward through an
    immediate issue. Never query target. At source start with only the
    specified intake. An earlier source visit can use its past issues.
    """
    seen = {(source, i)}
    queue = deque([(source, i, 0, 0)])
    found = {}
    while queue:
        u, k, shift, distance = queue.popleft()
        if u == source:
            assert k <= i
        book = books[u]
        if not shift and u != source:
            for v, n in book.dispatch[k]:
                if v == target:
                    assert u not in found
                    found[u] = n
            if len(found) == 2:
                break
        if distance == limit:
            continue
        for v, n in book.intakes[k].tickets:
            if v == target or v not in books:
                continue
            j = books[v].paid[u][n - 1]
            if j is not None and (v, j) not in seen:
                seen.add((v, j))
                queue.append((v, j, shift - 1, distance + 1))
        if shift < 0:
            assert u != source or k < i
            for v, n in book.dispatch[k]:
                if v == target or v not in books:
                    continue
                j = books[v].received[u][n - 1]
                if (v, j) not in seen:
                    seen.add((v, j))
                    queue.append((v, j, shift + 1, distance + 1))
    return found


def skipped(book, i):
    """Outputs omitted at the immediate dispatch, in reverse order."""
    event = book.intakes[i]
    n = max(0, 3 - len(event.tickets) - event.reserve)
    if n == 0:
        return ()
    last = book.near.index(event.last)
    return tuple(book.near[last - j] for j in range(n))


def predict(books, source, i, target):
    assert target in books[source].near
    pays = target not in skipped(books[source], i)
    return pays, appointments(books, source, i, target)


def verify(receiver, source, forecast):
    pays, tags = forecast
    if not tags:
        return None
    indices = {receiver.received[u][n - 1] for u, n in tags.items()}
    assert len(indices) == 1
    j, = indices
    if not receiver.dispatch[j]:
        return None  # The prefix ends without an issue closing the intake.
    payers = {u for u, _ in receiver.intakes[j].tickets}
    assert (source in payers) == pays
    if len(tags) == 2:
        assert payers - {source} == tags.keys()
    return j
