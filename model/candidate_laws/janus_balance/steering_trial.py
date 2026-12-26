"""Verify every issued reply and compare two readers using only their direct books."""

from collections import Counter
from hashlib import sha256
import json
from random import Random

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, four_replay, joint_trial, odds, odds_trial, steering


def inspect(seed, control, books):
    near, distances, end = audit.shells(1)
    replies = {}
    for h, j in enumerate(odds.partners(1)):
        check(j in near[h] and odds.partners(1)[j] == h)
        source = Random(f"Janus reversal/{seed}/{h}")
        source.randrange(1)
        raw, bit, axes = joint_trial.opening(source.randrange(12), source.randrange(12), source)
        mask = 2*Random(f"Janus contact/{seed}/{min(h, j)}").getrandbits(1)-1
        replies[h, 0] = j, (0, 1), (mask*bit, raw[1], mask*bit, 1)
        veto = (set(axes) <= {0, 1} if len(axes) == 1 else
                len(set(axes) & {0, 1}) == 1 and max(axes) < 8)
        port = network.pole(0, -bit if h > j and veto else bit)
        replies[h, 1] = four_replay.reply(seed, h, 1, near[h], port)
        positive = books[h][0].reply.page.x == books[j][0].reply.page.x
        for start in (2, 7):
            axial, later = (start+1, start+4) if h < j else (start+3, start+2)
            for t in range(start, start+5):
                q = 0 if t in (start, axial) else 1
                if t == later:
                    if control:
                        q = 5 if positive else 7
                    elif books[j][t-1].reply.page.w < 0:
                        q = 11 if positive else 10
                replies[h, t] = four_replay.reply(seed, h, t, near[h], 1, q)
    check(len(replies) == len(near)*(end+1))
    four_replay.verify(books, near, distances, end, replies, lambda *_: check(False))


def read(book, peer, first):
    own = [entry.reply.page for entry in book[:-1]]
    across = odds_trial.pages(book, peer)
    left, right = (own, across) if first else (across, own)
    aligned = left[0].x*right[0].x*left[1].w*right[1].w
    pairs = []
    for t in (2, 7):
        pairs.extend(((left[t].w, right[t].w), (left[t+1].w, right[t+2].w),
                      (right[t+3].w, left[t+4].w)))
    return aligned, tuple(pairs)


def collect(control):
    first, size = (23110000 if control else 23100000), 128
    sha = sha256()
    counts = Counter()
    for seed in range(first, first+size):
        books = steering.settle(seed, seed % 3, control)
        if seed == first:
            for order in range(3):
                check(books == steering.settle(seed, order, control))
        inspect(seed, control, books)
        sha.update(bytes.fromhex(digest(books)))
        for h, j in enumerate(odds.partners(1)):
            if h < j:
                sign, pairs = read(books[h], j, True)
                check((sign, pairs) == read(books[j], h, False))
                counts[sign] += 1
                counts.update((k % 3, a, b) for k, (a, b) in enumerate(pairs))
    return dict(control=control, first=first, size=size, homes=80,
                atlas=network.levels()[1][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(), reference=[counts[-1], counts[1]],
                pairs=[[counts[k, a, b] for a in (-1, 1) for b in (-1, 1)] for k in range(3)])


if __name__ == "__main__":
    print(json.dumps([collect(control) for control in (False, True)], indent=2))
