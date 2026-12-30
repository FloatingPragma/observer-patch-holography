"""Two separate one-book predictions. Only the scorer opens other records."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys
from typing import NamedTuple


HERE = Path(__file__).resolve().parent
capture = run_path(str(HERE / "capture.py"))
sys.path.insert(0, str(HERE.parents[4]))
try:
    from opening import prepare
    from ports import GATEWAYS
finally:
    sys.path.pop(0)


class Contact(NamedTuple):
    sender: int
    ordinal: int
    paid: int
    date: int
    rank: int
    payload: int


class Entry(NamedTuple):
    contact: Contact
    index: int
    local_credit: int
    predict_return: bool


def read(owner, peer, out_side, in_slot, peer_side, book, fields):
    """Emit the prediction before reading the rest of the receiver's book."""
    first, dates = fields
    offset = (peer_side - GATEWAYS.index(first)) % 3
    admitted = {owner: 0, peer: 0}
    paid = received = inward = outward = 0
    ready = None
    for index, code in enumerate(book):
        side = code & 7
        assert side < 6
        if side < 3:
            assert ready in (None, side)
            ready = (side + 1) % 3
            paid += 1
            if side != out_side:
                continue
            outward += 1
            sender, serial, d, c = owner, outward, paid, received
        else:
            received += 1
            if side != in_slot:
                continue
            sender, serial, d, c = peer, inward+1, 3*inward+1+offset, dates[inward]
            inward += 1
        position = d - c - 3 - 3*admitted[sender]
        if position > 0:
            assert position <= 3
            admitted[sender] += 1
        event = Contact(sender, serial, d, c, max(position, 0), code >> 3)
        yield Entry(event, index, received, sender == peer and position == 1 and ready == out_side)
    assert inward == len(dates)


def scores(trial, books, fields, truth, fingerprint):
    level, priority, noise = trial
    assert len(bytes.fromhex(fingerprint)) == 32
    # The default opening supplies only the charts, with a different seed.
    a = prepare(level, reverse_priority=priority)
    panel = capture["sites"](a)
    tape = dict(zip(panel, map(bytes.fromhex, books), strict=True))
    readers = (0, a.bea)

    def door(u, v):
        return list(a.near[u]).index(v)

    def slot(u, v):
        return 3 + list(a.priority[v]).index(u)

    logs = {}
    for u, field in zip(readers, fields, strict=True):
        v = a.bea if u == 0 else 0
        logs[u] = list(read(u, v, door(u, v), slot(v, u), door(v, u), tape[u], field))

    assert [r.contact for r in logs[0]] == [r.contact for r in logs[a.bea]]
    marks = [r.contact for r in logs[0] if r.contact.rank]
    assert [[m.sender, m.ordinal, m.rank] for m in marks] == truth
    assert "".join("A" if m.sender == 0 else "B" for m in marks) == capture["message"](level)

    # Match the payers' doors and the recipients' slots for each panel contact.
    arrivals = {}
    for u in readers:
        for v in a.near[u]:
            v = int(v)
            issued = [x >> 3 for x in tape[u] if (x & 7) == door(u, v)]
            seen = [(i, x >> 3) for i, x in enumerate(tape[v]) if (x & 7) == slot(u, v)]
            assert issued == [payload for _, payload in seen]
            arrivals[u, v] = [i for i, _ in seen]

    predictions = Counter()
    echoes = []
    for u, v in (readers, readers[::-1]):
        for n, item in enumerate(logs[v]):
            m = item.contact
            if m.sender != u or not m.rank:
                continue
            origin = logs[u][n].index
            # Find the other two receipts of the same three-door issue.
            replies = []
            for delta in range(1-m.rank, 4-m.rank):
                side = (door(u, v) + delta) % 3
                assert (tape[u][origin+delta] & 7) == side
                if delta == 0:
                    continue
                other = int(a.near[u, side])
                serial = (m.paid+delta-1)//3 + 1
                received = arrivals[u, other][serial-1]
                predictions["later" if delta > 0 else "earlier"] += 1
                if item.predict_return:
                    next_side = tape[other][received+1] & 7
                    assert next_side < 3
                    if next_side == door(other, u):
                        replies.append(other)
            if not item.predict_return:
                continue
            # In v's book the next two entries must be its reply and u's return.
            answer, back = logs[v][n+1:n+3]
            assert (answer.index, back.index) == (item.index+1, item.index+2)
            assert answer.contact.sender == v and answer.contact.date == item.local_credit
            assert back.contact.sender == u and back.local_credit == item.local_credit + 1
            assert back.contact.ordinal == m.ordinal+1 and back.contact.rank == 0
            delta = back.contact.date - m.date
            assert delta == 1+len(replies)
            # Cross-check the hidden returners in u's own intervening receipts.
            part = tape[u][origin+3:logs[u][n+2].index]
            assert sorted(x & 7 for x in part) == sorted(slot(w, u) for w in [v, *replies])
            echoes.append((u, m.ordinal, m.date, item.local_credit, delta, tuple(replies)))
    return len(logs[0]), Counter(m.rank for m in marks), predictions, echoes


def reports(raw):
    for trial, row in zip(capture["TRIALS"], json.loads(raw), strict=True):
        assert tuple(row[0]) == trial
        yield trial, scores(*row)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    raw = gzip.decompress(capture["ARCHIVE"].read_bytes())
    print(sha256(raw).hexdigest())
    for label, (size, ranks, predictions, echoes) in reports(raw):
        print(label, size, dict(ranks), predictions["later"],
              dict(Counter((u, d) for u, _, _, _, d, _ in echoes)))
