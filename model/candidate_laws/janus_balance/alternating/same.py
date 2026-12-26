"""Two equal packets into one home. Hold back the following products."""

from collections import Counter
from itertools import combinations
import json
from math import prod

from ...janus_exchange.audit import check
from .. import audit
from . import drive_trial, route_trial


def score(books):
    near = audit.shells(0)[0]
    for home, ring in enumerate(near):
        incoming = dict(books[home][1].received)
        own = books[home][0].reply
        candidates = []
        for slot, j in enumerate(ring):
            word = incoming[j]
            check(word == books[j][0].reply)
            packet, = (p for p in word if p.reply.peer == home)
            reply = route_trial.emission(books, (home, ring[slot-1]), 1)
            if reply.request[1] < 0:
                continue
            check(packet.reply.page.x > 0)
            z = prod(p.reply.page.x for p in word if p.reply.peer != home)
            z *= prod(p.reply.page.x for p in own if p.reply.peer != j)
            candidates.append((packet, reply.request, z, reply))
        for left, right in combinations(candidates, 2):
            if left[:2] != right[:2] or left[2] == right[2]:
                continue
            plus, minus = (left, right) if left[2] > 0 else (right, left)
            yield plus[0].reply.page.w, plus[1][0], plus[3].page.w, minus[3].page.w
            break


class Reader:
    def __init__(self):
        self.counts = Counter()

    def observe(self, books):
        self.counts.update(score(books))

    def report(self, original):
        return dict(arm=original["arm"], sha256=original["sha256"],
                    rows=[[*key, count] for key, count in sorted(self.counts.items())])


def collect(arm):
    reader = Reader()
    original = drive_trial.collect(0, arm, reader)
    return original, reader.report(original)


if __name__ == "__main__":
    print(json.dumps([collect(arm)[1] for arm in ("turn", "settings")],
                     separators=(",", ":")))
