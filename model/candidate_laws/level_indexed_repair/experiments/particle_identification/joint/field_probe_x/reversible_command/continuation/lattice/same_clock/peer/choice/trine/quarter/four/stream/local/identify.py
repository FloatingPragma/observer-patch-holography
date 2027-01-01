"""Recover the stream offset from observer 0's local issue and receipt symbols.

Supplied: the wired tree and cyclic doors, 0's intake priority, one resident
per passive worker and enough at 7 to pay all three doors for 513 visits.
No seed, other book, initial hand or detector answer enters the inference.
"""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np


# Public weights of the existing stream reader. Verify them on the given wiring.
H = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))["H"]
MOD = 1 << 19


def charges(near):
    # Give each worker the virtual last door preceding its first issue.
    # Then even the first issue changes the report by h_payer - h_recipient.
    table = []
    for i, (a, b, c) in enumerate(near[:21]):
        assert 3 * H[i] - H[a] - H[b] - H[c] == 43 * MOD * (i == 0)
        table.append((0, H[i] - H[a], H[c] - H[i]))
    return table


class Branch:
    """Condition one subtree on the payments 0 made, then test each reply."""

    def __init__(self, near, table, root):
        self.root = root
        self.back = near[root].index(0)
        nodes = [root]
        for i in nodes:
            nodes.extend(j for j in near[i] if 0 < j < 21 and j not in nodes)
        nodes.sort()
        assert nodes == list(range(root, root + 10))
        self.edges = [
            (i, door, nodes.index(j))
            for i, u in enumerate(nodes)
            for door, j in enumerate(near[u])
            if j in nodes
        ]
        assert len(self.edges) == 18
        digits = np.arange(3**10)
        self.hand = np.array([(digits // 3**k) % 3 for k in range(10)], dtype=np.int8)
        self.initial = self.hand
        self.due = np.zeros_like(self.hand)
        self.offsets = (
            sum(
                np.array(table[u], dtype=np.int64)[self.hand[k]]
                for k, u in enumerate(nodes)
            )
            % MOD
        )
        self.counts = self.classes()
        self.group = None

    def classes(self):
        values, sizes = np.unique(self.offsets, return_counts=True)
        return dict(zip(values.tolist(), sizes.tolist(), strict=True))

    def observe(self, reply, group):
        paid = (self.back - self.hand[0]) % 3 < self.due[0]
        keep = paid == reply
        if keep.all():
            return
        assert keep.any(), "No opening of this branch explains the reply"
        self.hand = self.hand[:, keep]
        self.initial = self.initial[:, keep]
        self.due = self.due[:, keep]
        self.offsets = self.offsets[keep]
        self.counts = self.classes()
        if len(self.counts) == 1 and self.group is None:
            self.group = group

    def advance(self, paid_by_zero):
        # Only the receiving lane has money to spend. Every worker receives at
        # most three units and spends them all on its next visit. First the
        # branch root acts, then its children and 0 act on the opposite lane.
        for extra in (0, int(paid_by_zero)):
            incoming = np.zeros_like(self.due)
            incoming[0] = extra
            for i, door, j in self.edges:
                incoming[j] += (door - self.hand[i]) % 3 < self.due[i]
            self.hand = (self.hand + self.due) % 3
            self.due = incoming


def identify(row, through=513):
    """Recover the offset and retain all openings consistent through a group.

    Entry numbers are one-based. 'identified_entry' is the earliest symbol
    resolving the offset, which can precede both that debit and 7's payment.
    'previous' and 'previous_counts' refer to the previous sealed group.
    'entry' seals the earliest decisive group. 'through_entry' seals the last
    group used for 'hands' (chart indices 1..10 then 11..20). Through=None
    stops at 'entry'. Use through=512 before asking for mark 513.
    """
    if not __debug__:
        raise ValueError("Enable assertions for the local observer replay")
    assert through is None or 1 <= through <= 513
    ids = list(row["ids"])
    names = ids + [row["sink"]]
    assert len(set(names)) == 23 and ids[0] == 0 and ids[21] == 7
    near = [[names.index(j) for j in line] for line in row["near"]]
    priority = [ids.index(j) for j in row["order"][0]]
    assert sorted(priority) == sorted(near[0]) == [1, 11, 21]
    assert sorted(near[21]) == [0, 22, 22]
    table = charges(near)
    branches = [Branch(near, table, root) for root in (1, 11)]
    book = row["words"][0]
    entry = 0

    def symbol():
        nonlocal entry
        code = int(book[2 * entry : 2 * entry + 2], 16)
        entry += 1
        assert 0 <= code < 6
        return code

    first = cursor = result = None
    previous_entry = 0
    for group in range(1, (through or 513) + 1):
        # 7 pays exactly once per group. Its receipt can appear anywhere
        # in the block, so use 0's first following issue to seal the block.
        old = [b.counts for b in branches]
        arrivals = {}
        scanned = 0
        while True:
            code = symbol()
            slot = code - 3 if code >= 3 else 3
            assert scanned <= slot
            if slot < 3:
                arrivals[priority[slot]] = entry
            # An arrival rules out all still-missing lower-priority-index
            # slots. A debit rules out every remaining slot.
            for i in priority[scanned : slot + 1]:
                for b in branches:
                    if b.root == i:
                        b.observe(i in arrivals, group)
                        if b.group == group:
                            identified_entry = entry
            scanned = slot + 1
            if code < 3:
                break
        assert 21 in arrivals
        if first is None:
            first = cursor = code
        assert code == cursor
        if result is None and all(b.group is not None for b in branches):
            base = table[0][first]
            previous = Counter()
            for (x, n), (y, m) in product(old[0].items(), old[1].items()):
                previous[(base + x + y) % MOD] += n * m
            offset = (base + sum(next(iter(b.counts)) for b in branches)) % MOD
            assert offset in previous and len(previous) > 1
            result = dict(
                first=first,
                offset=offset,
                group=group,
                entry=entry,
                mark_entry=arrivals[21],
                identified_entry=identified_entry,
                previous_entry=previous_entry,
                previous=sorted(previous),
                previous_counts=[previous[k] for k in sorted(previous)],
                branches=[
                    dict(
                        root=ids[b.root],
                        group=b.group,
                        survivors=len(b.offsets),
                        charge=next(iter(b.counts)),
                    )
                    for b in branches
                ],
            )
        if result is not None and through in (None, group):
            result["through_entry"] = entry
            result["hands"] = [
                sorted(map(tuple, b.initial.T.tolist())) for b in branches
            ]
            return result
        previous_entry = entry
        sent = set()
        for k in range(len(arrivals)):
            if k:
                code = symbol()
                assert code == cursor
            sent.add(near[0][cursor])
            cursor = (cursor + 1) % 3
        for b in branches:
            b.advance(b.root in sent)
    raise ValueError("Offset ambiguous through the requested group")
