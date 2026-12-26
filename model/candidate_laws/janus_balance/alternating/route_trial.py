"""Audit directed routes without using carried labels to predict the held answer."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from random import Random

from ...janus import network
from ...janus_exchange.audit import check, digest
from .. import audit, four_replay, return_rule
from . import routed, trial


@cache
def routes(level):
    near, distances, _ = audit.shells(level)
    arcs = [(a, b) for a, row in enumerate(near) for b in sorted(row)]

    def endpoint(arc, fixed):
        # The source emits the second page, so the first subsequent turn is positive.
        a, b = arc
        for sign in (1, 1 if fixed else -1, 1, 1 if fixed else -1):
            a, b = b, near[b][(near[b].index(a)+sign) % 3]
        return a, b

    end = {arc: endpoint(arc, False) for arc in arcs}
    control = {arc: endpoint(arc, True) for arc in arcs}
    check(set(end.values()) == set(control.values()) == set(arcs))
    origins = {dest: arc for arc, dest in end.items()}
    paired = set()
    reserved = {}
    for arc in arcs:
        check(distances[arc[0]][end[arc][0]] == 4)
        check(distances[arc[0]][control[arc][0]] <= 2)
        other = origins[control[arc]]
        if arc not in paired and other not in paired:
            reserved[arc] = control[arc]
            paired.update((arc, other))
    return end, reserved


def periods(level, fixed):
    near, _, _ = audit.shells(level)
    result = Counter()
    for a, row in enumerate(near):
        for b in row:
            start = p = a, b, 1
            seen = set()
            while p not in seen:
                seen.add(p)
                h, j, sense = p
                p = (j, near[j][(near[j].index(h)+sense) % 3], 1 if fixed else -sense)
            check(p == start)
            result[len(seen)] += 1
    return dict(result)


def inspect(level, seed, books, *, pulses=None, turns=None):
    """Walk every opening forward, reconstructing all packets before checking copies."""
    near, distances, end = audit.shells(level)
    trace = {}
    for a, row in enumerate(near):
        for b in row:
            h, j = a, b
            anchor, excess = 1, 0
            prior = None
            v, sharp = return_rule.port(anchor), False
            for r in range(end+1):
                slot = near[h].index(j)
                rng = Random(f"Janus alternating/{level}/{seed}/{h}/{r}/{slot}")
                q = rng.randrange(12) if sharp else 0
                if pulses is not None and r:
                    x = pulses[h, r][slot]
                else:
                    x = 1 if rng.getrandbits(1) else -1
                turn = turns is not None and sharp and (prior, h, r-1) in turns
                w = trial.product(trial.probabilities(v, sharp, q, turn), rng)
                reply = j, (q, 1 if sharp else -1), (x, q, x*w, w)
                sense = 1 if r % 2 == 0 else -1
                check((h, r, slot) not in trace)
                trace[h, r, slot] = ((anchor, sense), (abs(excess), -1 if excess < 0 else 1), reply)
                if sharp:
                    v = tuple(w*z for z in return_rule.port(q))
                    anchor, excess = network.pole(q, w), 0
                    sharp = False
                else:
                    v, sharp = trial.update(v, w, sense > 0), x > 0
                    excess += w
                prior = h
                h, j = j, near[j][(near[j].index(h)-sense) % 3]
    words = {(h, r): tuple(trace[h, r, k] for k in range(3))
             for h in range(len(near)) for r in range(end+1)}
    four_replay.verify(books, near, distances, end, words, lambda *_: check(False))


def emission(books, arc, position):
    h, j = arc
    word = books[h][position].reply
    check(word == dict(books[j][position+1].received)[h])
    p, = (packet.reply for packet in word if packet.reply.peer == j)
    return p


def score(books, level):
    end, control = routes(level)
    for arc, target in end.items():
        source = emission(books, arc, 1)
        if source.request[1] < 0:
            continue
        p = network.pole(source.page.q, source.page.w)
        for label, destination in (("arrived", target), ("fixed", control.get(arc))):
            if destination is not None:
                answer = emission(books, destination, 5)
                z = answer.page.w if answer.request[1] < 0 else 0
                yield label, p, z


def collect(level):
    first, size = ((23500000, 320), (23510000, 128))[level]
    sha = sha256()
    counts = Counter()
    for seed in range(first, first+size):
        books = routed.settle(level, seed, seed % 3)
        if seed == first:
            for order in range(3):
                check(books == routed.settle(level, seed, order))
        inspect(level, seed, books)
        sha.update(bytes.fromhex(digest(books)))
        counts.update(score(books, level))

    def rows(label):
        return [[counts[label, p, z] for z in (-1, 0, 1)] for p in network.ports]

    return dict(first=first, size=size, homes=len(books),
                atlas=network.levels()[level][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(), arrived=rows("arrived"), fixed=rows("fixed"))


if __name__ == "__main__":
    print(json.dumps([collect(level) for level in (0, 1)], indent=2))
