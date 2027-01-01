"""Cross-predict the clocks at a remote receipt and at a reply from one journal."""

from collections import Counter
import gzip
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SAVED = HERE / "pair_time.json.gz"


class Reader:
    def __init__(self, record):
        self.door, self.slot, raw, stamps = record
        self.word = bytes.fromhex(raw)
        self.stamps = [0, *stamps]
        self.credit, self.sent, self.received = [], [], []
        n = 0
        for pos, byte in enumerate(self.word):
            op = byte % 8
            assert op <= 5
            n += op >= 3
            self.credit.append(n)
            if op == self.door:
                self.sent.append(pos)
            if op == self.slot + 3:
                self.received.append(pos)
        assert 0 <= self.slot < 3 and 0 <= self.door < 3
        assert n == len(stamps) and sorted(self.stamps) == self.stamps

    def mark(self, pos):
        return self.stamps[self.credit[pos]]

    def time(self, pos):
        return self.credit[pos] + self.mark(pos)


def forecasts(a, rank):
    """Only A's local entries through the request and B's registered priority."""
    assert rank in (0, 1, 2)
    recent, peer_count, number, run = False, 0, 0, 0
    for pos, byte in enumerate(a.word):
        op = byte % 8
        if op >= 3:
            if run:
                recent = False
            run = 0
            if op == a.slot + 3:
                recent = True
                peer_count += 1
            continue
        run += 1
        if op == a.door:
            if recent and run <= 3:
                low = a.time(pos) + 1
                yield number, peer_count, low, low + rank
            number += 1


def reply(a, pos, end):
    """Find every later A source credit that could have reached the reply."""
    i = a.credit[pos]
    credits = {i}
    for k in range(pos+1, end):
        op = a.word[k] % 8
        if op == a.door:
            return None
        if op < 3:
            credits.add(a.credit[k])
    assert max(credits) - i <= 2
    return {k + a.mark(end) for k in credits}


def measure(a, b, full=True, routes=None):
    """Freeze launch forecasts, then match the far reader by contact ordinal."""
    launch = list(forecasts(a, b.slot))
    totals = Counter()
    for number, peer_count, low, high in launch:
        pos = a.sent[number]
        ask = b.received[number]
        assert a.word[pos] >> 3 == b.word[ask] >> 3
        assert b.mark(ask) == a.credit[pos]
        assert low <= b.time(ask) <= high
        totals["requests"] += 1
        totals["fixed"] += low == high
        totals["miss_if_first"] += b.time(ask) != low
        if peer_count == len(a.received):
            totals["unanswered"] += 1
            continue
        end = a.received[peer_count]
        options = reply(a, pos, end)
        if options is None:
            totals["multiple"] += 1
            continue
        answer = b.sent[peer_count]
        assert b.sent[peer_count-1] < ask < answer
        assert a.word[end] >> 3 == b.word[answer] >> 3
        assert a.mark(end) == b.credit[answer]
        assert b.time(answer) in options
        outward = b.time(ask) - a.time(pos)
        waiting = b.time(answer) - b.time(ask)
        inward = a.time(end) - b.time(answer)
        assert outward >= 1 and waiting >= 0 and inward >= 1
        assert outward + waiting + inward == a.time(end) - a.time(pos)
        totals["single"] += 1
        totals["clean"] += len(options) == 1
        totals["split"] += len(options) == 1 and low == high
        change = b.mark(answer) - a.credit[pos]
        assert 0 <= change <= 2
        if change:
            totals["bypass"] += 1
            totals["two"] += change == 2
            active = sum(not received for received, _ in groupby(
                b.word[ask:answer+1], key=lambda c: c % 8 >= 3))
            assert 1 <= active <= 3
            if routes is not None:
                routes.append((pos, answer, b.mark(answer), active))
    if full:
        assert len(a.sent) == len(b.received) and len(b.sent) == len(a.received)
    return totals


def prefixes():
    c = run_path(str(HERE / "conditioning.py"))
    for control in (False, True):
        table = c["P"]["read"](control)
        path = HERE / ("stamps_controls.json.gz" if control else "stamps.json.gz")
        runs = json.loads(gzip.decompress(path.read_bytes()))
        for reverse, i, j, front, _ in runs:
            pages = table[reverse, i, j]
            pair = []
            for u, v in ((c["U"], c["V"]), (c["V"], c["U"])):
                sides = c["R"]["neighbours"](u)
                active = sorted((k for k in sides if k >= 0), reverse=reverse)
                pair.append(Reader([sides.index(v), active.index(v), pages[str(u)], front[str(u)]]))
            yield reverse, pair


def summary(pairs):
    counts = [Counter(), Counter()]
    for reverse, (a, b) in pairs:
        for reader, peer in ((a, b), (b, a)):
            counts[reverse].update(measure(reader, peer, full=False))
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(summary(prefixes()))
