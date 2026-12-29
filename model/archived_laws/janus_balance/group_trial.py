"""Audit the grouped replies and read the withheld alternatives at their direct peers."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from random import Random

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, group, group_paths as paths, joint_trial, menu, relation_trial


def choices(frame, fine):
    if fine:
        return tuple((i,) for i in range(4))
    return ((2, 3), (0, 1)) if frame == 0 else ((1, 3), (0, 2))


@cache
def transition(history, frame, fine, hidden, shift):
    # Work in the common relabelling that gives the opener index 1.
    options = choices(frame, fine)
    if fine:
        options = tuple(options[i ^ shift] for i in range(4))
    paths_to = tuple(history + ((frame, g),) for g in options)
    initial = paths.weight(history, hidden)
    masses = tuple(paths.weight(h, hidden)/initial for h in paths_to)
    return masses, paths_to


def inspect(level, seed, books, hidden):
    near, dist, end = audit.shells(level)
    for h, log in enumerate(books):
        check(len(log) == end+2)
        last = 5
        for t, entry in enumerate(log):
            inbound = tuple((j, books[j][t-1].reply) for j in near[h]) if t else ()
            copies = tuple((k, books[k][0].reply) for k in range(len(near)) if dist[h][k] == t)
            check((entry.tick, entry.received, entry.new) == (t, inbound, copies))
            if t > end:
                check(entry.reply is None)
                continue
            if t <= last:
                rng = Random(f"Janus group/{seed}/{h}/{t}")
                peer = near[h][rng.randrange(3)]
                if t == 0:
                    p, q = rng.randrange(12), rng.randrange(12)
                    page = joint_trial.independent_page(p, q, rng)
                    check(entry.reply == (peer, (0, 1), page))
                    shift, history = page[1] ^ 1, paths.OPEN
                    continue
                request = (3, -1) if t == 1 else (0, -1)
                if t == 3:
                    request = ((0, 1), (3, 1), (3, -1))[rng.randrange(3)]
                    if request[1] == 1:
                        last = 3
                if t == 5:
                    request = (0, 1)
                f, flag = request
                weights, branches = transition(history, f, hidden or flag == 1, hidden, shift)
                tag = audit.sample(weights, rng)
                history = branches[tag]
                if hidden and flag < 0:
                    tag = int((tag ^ shift) in ((0, 1) if f == 0 else (0, 2)))
                x = 1 if rng.getrandbits(1) else -1
                check(entry.reply == (peer, request, (x, tag, x, 1)))
                continue

            prev = log[t-1].reply.page
            p = network.pole(prev.q, prev.w)
            rng = Random(f"Janus balance/{seed}/{h}/{t}")
            peer = near[h][rng.randrange(3)]
            u = rng.randrange(12)
            pole = menu.AXES[audit.sample(menu.sharp(u).masses, rng)]
            sign = network.side(p, pole)
            x = sign if rng.getrandbits(64) & 1 else -sign
            w = sign*network.side(u, pole)
            check(entry.reply == (peer, (u, 1), (x, u, x*w, w)))


def record(counts, first, replies):
    shift = first.page.q ^ 1
    a, b, c = replies[:3]
    counts["launch"] += 1
    selected = a.page.q == b.page.q == 1
    counts["selected"] += selected
    if c.request == (3, -1):
        counts["long"] += 1
        if selected and c.page.q == 0 and replies[3].page.q == 1:
            tag = replies[4].page.q ^ shift
            check(tag in (0, 1))
            counts["return" if tag == 1 else "wrong"] += 1
    elif selected:
        label = c.page.q ^ shift
        if c.request == (0, 1):
            counts["repeat"] += 1
            counts["inside"] += label in (0, 1)
        else:
            check(c.request == (3, 1))
            counts["across"] += 1
            counts["target"] += label == 0


def collect(level, hidden):
    start = 17500000+level*1000+10000*hidden
    counts = Counter({"return": 0, "wrong": 0})
    sha = sha256()
    for seed in range(start, start+120):
        books = group.settle(level, seed, seed % 3, hidden=hidden)
        if seed == start:
            for order in range(3):
                check(books == group.settle(level, seed, order, hidden=hidden))
        inspect(level, seed, books, hidden)
        sha.update(bytes.fromhex(digest(books)))
        left, right = [{h: v for entry in log for h, v in entry.new} for log in (books[0], books[-1])]
        check(len(left) == len(books) and left == right)
        for h, first in left.items():
            replies = [relation_trial.seen(books, h, r) for r in (1, 2, 3)]
            if replies[-1].request == (3, -1):
                replies.extend(relation_trial.seen(books, h, r) for r in (4, 5))
            record(counts, first, replies)

    return dict(homes=len(books), start=start, hidden=hidden, counts=dict(counts),
                rates=[v.coefficients() for v in paths.rates(hidden)], sha256=sha.hexdigest())


if __name__ == "__main__":
    print(json.dumps([collect(level, hidden) for level in (0, 1)
                      for hidden in (False, True)], indent=2))
