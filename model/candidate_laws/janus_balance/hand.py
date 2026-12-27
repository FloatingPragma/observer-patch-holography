"""An ordinary two-direction source and the minimum third direction for a common step."""

from collections import Counter
from hashlib import sha256
import json
from random import Random

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import clock, law, menu, relation_trial, reversal, reversal_trial

QUESTIONS = (1, 7, 0)
WORD = (0, 1, 8)
# The unique dilution at the principal rate, rounded down to a ticket cut.
# The rational enclosure in test_hand.py verifies every bit.
CUT = 841053110433910668


def settle(seed, order, calibrated, other):
    def follow(h, t, d, previous):
        if t == 4:
            p = network.pole(1 if previous.w == d else 7, d)
            source = Random(f"Janus dilution/{seed}/{h}")
            if calibrated and source.getrandbits(64) < CUT:
                p = network.pole(1, 1 if source.getrandbits(1) else -1)
            rng = Random(f"Janus hand question/{seed}/{h}")
            return p, (rng.choice(QUESTIONS), 1)
        p = network.pole(previous.q, previous.w)
        table = clock.register(clock.change(menu.sharp(previous.q).outlets, WORD))
        return p, law.JOINT, table

    return reversal.settle(1, seed, order, probe=False, follow=follow, other=other)


def inspect(seed, books, calibrated, other):
    def check_later(h, t, log):
        j = QUESTIONS[Random(f"Janus hand question/{seed}/{h}").randrange(3)]
        if t == 4:
            d = -log[1].reply.page.w
            branch = d*log[3].reply.page.w
            port = 1 if branch == 1 else 7
            rng = Random(f"Janus dilution/{seed}/{h}")
            low, high = rng.getrandbits(32), rng.getrandbits(32)
            if calibrated and low+(high << 32) < CUT:
                port = 1
                d = 2*(rng.getrandbits(32) >> 31)-1
            return port if d > 0 else network.opp[port], (j, 1), menu.sharp(j)
        direction = j if log[4].reply.page.w > 0 else network.opp[j]
        table = clock.register(clock.change(menu.sharp(j).outlets, (0, 1, 8)))
        return direction, (0, -1), table

    reversal_trial.inspect(1, seed, books, False, follow=check_later, other=other)


def collect(calibrated, *, other=True):
    start = 18300000+100000*other+10000*calibrated
    sha = sha256()
    counts = Counter()
    for seed in range(start, start+120):
        books = settle(seed, seed % 3, calibrated, other)
        if seed == start:
            for order in range(3):
                check(books == settle(seed, order, calibrated, other))
        inspect(seed, books, calibrated, other)
        sha.update(bytes.fromhex(digest(books)))
        left, right = [{h: v for entry in log for h, v in entry.new} for log in (books[0], books[79])]
        check(len(left) == 80 and left == right)
        for h in left:
            first, second, probe, turned = [relation_trial.seen(books, h, t) for t in (1, 3, 4, 5)]
            d, y = -first.page.w, second.page.w
            j, b = probe.page.q, probe.page.w
            counts[j, d*b] += 1
            counts[j+12, b*turned.page.w] += 1
            if j == 1 and d == y:
                counts[24, d*b] += 1
    return dict(start=start, calibrated=calibrated, sha256=sha.hexdigest(),
                signs=[[counts[i, a] for a in (-1, 1)] for i in (1, 7, 0, 13, 19, 12, 24)])


if __name__ == "__main__":
    print(json.dumps([collect(arm) for arm in (False, True)], indent=2))
