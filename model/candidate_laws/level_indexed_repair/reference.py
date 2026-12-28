"""Small-screen scalar control for the two-register service and local tapes."""

from itertools import combinations
from types import SimpleNamespace

import numpy as np

if __package__:
    from .payments import pay
else:
    from payments import pay


PAIRS = tuple((1 << i) | (1 << j) for i, j in combinations(range(5), 2))


def run(a):
    """Settle a fresh opening, retaining every outgoing and incoming mark."""
    n = a.sink + 1
    bank = SimpleNamespace(
        near=a.near,
        stock=a.stock.copy(),
        hand=a.hand.copy(),
        credit=np.zeros(n, np.int64),
        debit=np.zeros(n, np.int64),
        sent=np.zeros_like(a.near, dtype=np.int64),
    )
    readers = (0, a.bea)
    slots = [row.tolist() for row in a.priority]
    journals = [bytearray() for _ in range(n)]
    mask = a.mask.tolist()
    stamps = [0] * n
    books = [{} for _ in range(n)]
    offer, ack = {}, {}
    known = np.zeros((n, 2), np.int64)
    fronts = [[], []]
    first = [0] * 4
    delivered, confirmed = [0, 0], [0, 0]
    at_cut = None
    lane = 0
    while np.any(bank.stock[:-1] > 1):
        # pay() immediately credits the opposite lane. Its senders cannot
        # act again until the receivers have recorded this entire inbox.
        inbox = []
        for h in range(lane, a.sink, 2):
            for _ in range(min(3, int(bank.stock[h]) - 1)):
                door, v = pay(bank, h)
                journals[h].append((mask[h] << 3) | door)
                if v != a.sink:
                    inbox.append((v, slots[v].index(h), h))
        lane = 1 - lane

        # Use each receiver's actual ordinal, even for several arrivals
        # during one visit. bank.credit already includes the later arrivals.
        for v, slot, h in sorted(inbox):
            stamps[v] += 1
            j = stamps[v]
            journals[v].append((mask[h] << 3) | (3 + slot))
            joined = mask[v] | mask[h]
            if joined != mask[v] and joined.bit_count() == 2:
                books[v][joined] = (j << 32) | (v + 1)
            mask[v] = joined
            for pair, page in books[h].items():
                books[v].setdefault(pair, page)
            known[v] = np.maximum(known[v], known[h])
            if v not in readers:
                continue
            side = readers.index(v)
            other = 1 - side
            known[v, side] = j
            fronts[side].append(known[v, other])
            if h == readers[other]:
                first[side] = 1 + next(
                    word & 7 for word in journals[h] if (word & 7) < 3
                )
                first[2 + side] = first[other]
                delivered[other] = stamps[h]
                confirmed[side] = delivered[side]
                if v == a.bea:
                    offer = books[0].copy()
                else:
                    for pair, page in offer.items():
                        if page == books[0].get(pair):
                            ack.setdefault(pair, j)
            if v == 0 and j == 200:
                at_cut = confirmed.copy()

    if not np.array_equal(stamps, bank.credit):
        raise ValueError("Payment and receipt totals disagree")
    front = np.zeros((2, max(1, *map(len, fronts))), np.int64)
    for side, rows in enumerate(fronts):
        front[side, : len(rows)] = rows

    def pack(book):
        return [book.get(pair, 0) for pair in PAIRS]

    return dict(
        stock=bank.stock,
        hand=bank.hand,
        credit=bank.credit,
        debit=bank.debit,
        sent=bank.sent,
        page=np.array([pack(book) for book in books], np.int64),
        ack=np.array(pack(ack), np.int64),
        mask=np.array(mask, np.uint8),
        offer=np.array(pack(offer), np.int64),
        first=np.array(first, np.int64),
        direct=np.array(delivered + confirmed + (at_cut or confirmed), np.int64),
        tape=np.frombuffer(b"".join(journals), np.uint8),
        known=known,
        front=front,
    )
