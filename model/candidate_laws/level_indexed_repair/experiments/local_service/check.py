"""Asynchronous private control for ordinary v0.1 openings."""

from collections import Counter, deque
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from opening import prepare
from engine import Settlement, PAIRS

ASK, EMPTY, START = "ask", "empty", "start"


class Cell:
    def __init__(self, a, h):
        self.h = h
        self.near = a.near[h].tolist()
        self.peers = [int(p) for p in a.priority[h] if p >= 0]
        self.sink = a.sink
        self.stock = int(a.stock[h])
        self.initial = self.hand = int(a.hand[h])
        self.mask = int(a.mask[h])
        self.book = bytearray()
        self.page = [0] * 10
        self.offer = self.ack = (0,) * 10
        self.known = [0, 0]
        self.credit = 0
        self.front = []
        self.readers = (0, a.bea)
        self.gate = self.echo = self.received = self.confirmed = self.cut = 0
        self.sent = [0] * 3
        # Initial direction of each local handshake. No later lane test.
        self.box = dict.fromkeys(self.peers, EMPTY) if h % 2 == 0 else {}
        self.asked, self.owe, self.silent = set(), set(), set()

    def take(self, p, slot, packet):
        labels, pages, marks, frame = packet
        self.book.append(8 * labels + 3 + slot)
        self.stock += 1
        self.credit += 1
        union = self.mask | labels
        if union != self.mask and union.bit_count() == 2:
            k = PAIRS.index(tuple(i for i in range(5) if union & (1 << i)))
            self.page[k] = (self.credit << 32) + self.h + 1
        self.mask = union
        self.page = [x or y for x, y in zip(self.page, pages)]
        self.known = list(map(max, self.known, marks))
        if self.h not in self.readers:
            return
        i = self.readers.index(self.h)
        self.known[i] = self.credit
        self.front.append(self.known[1 - i])
        if p != self.readers[1 - i]:
            return
        self.gate, self.echo, self.received, self.confirmed, offer = frame
        if self.received < 200 if i else self.credit <= 200:
            self.cut = self.confirmed
        if i:
            self.offer = pages
        else:
            self.ack = tuple(
                old or (self.credit if x and x == y else 0)
                for old, x, y in zip(self.ack, self.page, offer)
            )

    def event(self, sender, message, send):
        def close(p):
            if p in self.silent:
                send(self.h, p, EMPTY)
                self.silent.remove(p)

        if message == ASK:
            if sender in self.box:
                self.owe.add(sender)
            else:
                close(sender)
        elif message != START:
            assert sender not in self.box and sender not in self.silent
            self.box[sender] = message

        while self.stock > 1 or self.owe or any(m != EMPTY for m in self.box.values()):
            if len(self.box) != len(self.peers):
                for p in self.peers:
                    if p not in self.box and p not in self.asked:
                        close(p)
                        send(self.h, p, ASK)
                        self.asked.add(p)
                return
            for slot, p in enumerate(self.peers):
                if self.box[p] != EMPTY:
                    self.take(p, slot, self.box[p])
            self.box.clear()
            self.asked.clear()
            self.silent = set(self.peers)
            for _ in range(min(3, self.stock - 1)):
                k = self.hand
                self.book.append(8 * self.mask + k)
                self.sent[k] += 1
                self.hand = (k + 1) % 3
                self.stock -= 1
                p = self.near[k]
                if p != self.sink:
                    self.silent.remove(p)
                    frame = None
                    if self.h in self.readers and p in self.readers:
                        frame = (
                            1 + self.initial,
                            self.gate,
                            self.credit,
                            self.received,
                            self.offer,
                        )
                    send(
                        self.h,
                        p,
                        (self.mask, tuple(self.page), tuple(self.known), frame),
                    )
            for p in self.owe:
                close(p)
            self.owe.clear()


def experiment(level, stock, late, reverse=False):
    a = prepare(level, stock=stock, reverse_priority=reverse)
    cells = {int(h): Cell(a, int(h)) for h in np.flatnonzero(a.active)}
    boxes, ready, count = {}, deque(), Counter()

    def send(h, p, msg):
        channel = (h, p)
        q = boxes.setdefault(channel, deque())
        if not q:
            ready.append(channel)
        q.append(msg)
        count[msg if isinstance(msg, str) else "paid"] += 1

    for h, c in cells.items():
        if c.stock > 1:
            send(h, h, START)
    while ready:
        edge = ready.pop() if late else ready.popleft()
        q = boxes[edge]
        msg = q.popleft()
        if q:
            ready.append(edge)
        h, p = edge
        cells[p].event(h, msg, send)

    # The original solver is consulted only after local processing stops.
    b = Settlement(a).advance()
    for h, c in cells.items():
        assert not c.owe and not c.asked and all(m == EMPTY for m in c.box.values())
        assert c.stock == b.stock[h] == 1 and c.hand == b.hand[h], (level,stock,late,h,c.stock,b.stock[h],c.hand,b.hand[h],c.box)
        assert c.book == b.words(h).tobytes() and c.credit == b.credit[h]
        assert c.sent == b.sent[h].tolist() and c.mask == b.mask[h]
        assert c.page == b.page[h].tolist() and c.known == b.known[h].tolist()
    ada, bea = cells[0], cells[a.bea]
    for i, c in enumerate((ada, bea)):
        assert c.front == b.front[i, : c.credit].tolist()
    assert list(ada.ack) == b.ack.tolist() and list(bea.offer) == b.offer.tolist()
    assert [ada.gate, bea.gate, ada.echo, bea.echo] == b.first.tolist()
    assert [
        bea.received,
        ada.received,
        ada.confirmed,
        bea.confirmed,
        ada.cut,
        bea.cut,
    ] == b.direct.tolist()
    return dict(
        level=level,
        stock=stock,
        newestFirst=late,
        reversePriority=reverse,
        traffic=dict(count),
        payments=int(b.sent.sum()),
        confirmed=b.direct[2:4].tolist(),
        ack=ada.ack,
        tape=sha256(b.tape.tobytes()).hexdigest(),
    )


if __name__ == "__main__":
    rows = [
        experiment(l, s, late, r)
        for l, s, r in [(1, 4, False), (1, 4, True), (0, 2, False), (1, 1, False)]
        for late in (False, True)
    ]
    text = json.dumps(rows, indent=2) + "\n"
    path = HERE / "records.json"
    if "--record" in sys.argv:
        with path.open("x") as f:
            f.write(text)
    else:
        assert text == path.read_text()
    for r in rows:
        print(r["level"], r["stock"], r["traffic"], r["confirmed"], r["ack"][0])
