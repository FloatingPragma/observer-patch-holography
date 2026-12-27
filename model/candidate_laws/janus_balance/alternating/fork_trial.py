"""Audit the late request from both books and replay using the old weak table."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from math import log, sqrt
from random import Random

from ...janus import network
from ...janus_exchange.audit import check, digest
from .. import audit, four_replay, return_rule, sign_channel
from ..exact import Q, ROOT
from . import fork, trial, wait_replay, wait_reader


@cache
def moments(port, q):
    """Opening weak mean, unselected output, and label times output in each mode."""
    v = trial.signed_port(port)
    probe = trial.signed_port(q)
    m = return_rule.inner(v, return_rule.M)
    plus, minus = ((1+s*m)*return_rule.inner(trial.update(v, s, True), probe)/2
                   for s in (1, -1))
    mean = plus+minus
    return m, mean, plus-minus, mean-(5-ROOT)*return_rule.inner(v, probe)/10


@cache
def rule(mean):
    p = (1+mean)/2
    table = sign_channel.compile_reply(p, limit=24)
    check(sum(x*y for x, y in zip(table, sign_channel.counts(len(table)-1), strict=True)) == p)
    return table


@cache
def final_rule(port, weak, clock, q):
    m, base, left, right = moments(port, q)
    return rule((base+weak*left+clock*right)/(1+weak*m+clock*(5+ROOT)/10))


def replay(level, seed, near, end, *, prefix=False):
    if prefix:
        end = 3
    rows = {(h, r): [None]*3 for h in range(len(near)) for r in range(end+1)}
    bias, m = (5+ROOT)/10, moments(4, 1)[0]
    for h, row in enumerate(near):
        for k, j in enumerate(row):
            def source(r, a=h, b=j):
                return Random(f"Janus fork/{level}/{seed}/{a}/{b}/{r}")

            words = [wait_replay.ordinary(source(0), 4, 4)]
            rng = source(1)
            joint = rng.getrandbits(1)
            if joint:
                c = trial.product(rule(4*bias/5), rng)
                s = trial.product(rule(3*m/(5+4*c*bias)), rng)
                words.append((s, 1, c, s*c))
                weak, clock = Q(3*s)/5, Q(4*c)/5
            else:
                words.append(wait_replay.ordinary(rng, 0, 0))
            words.append(wait_replay.ordinary(source(2), 0, 0))
            ask = wait_replay.ordinary(source(2, j, h), 0, 0)[0] > 0
            rng = source(3)
            if joint:
                label = s if ask else c
            else:
                label = trial.product(rule(m if ask else bias), rng)
                weak, clock = (label, 0) if ask else (0, label)
            x = 2*rng.getrandbits(1)-1
            words.append((x, 0, x*label, label))
            if prefix:
                for r, word in enumerate(words):
                    rows[h, r][k] = word
                continue
            rng = source(4)
            q = (1, 11)[rng.randrange(2)]
            w = trial.product(final_rule(4, weak, clock, q), rng)
            x = 2*rng.getrandbits(1)-1
            words.append((x, q, x*w, w))
            for r in range(5, end+1):
                words.append(wait_replay.ordinary(source(r), q if w > 0 else network.opp[q], q))
            for r, word in enumerate(words):
                rows[h, r][k] = word
    return {key: tuple(value) for key, value in rows.items()}


def read(arm, selector, report, final):
    check(arm.q in (0, 1) and selector.q == report.q == 0 and final.q in (1, 11))
    if arm.q == 1:
        check(report.w == (arm.x if selector.x > 0 else arm.y))
    return arm.q, int(selector.x < 0), final.q, report.w, final.w


def inspect(level, seed, books, counts):
    near, distances, end = audit.shells(level)
    four_replay.verify(books, near, distances, end, replay(level, seed, near, end),
                       lambda *_: check(False))
    for h, row in enumerate(near):
        for k, j in enumerate(row):
            i = near[j].index(h)
            a, b = books[h], books[j]
            sent = read(a[1].reply[k], dict(a[3].received)[j][i], a[3].reply[k], a[4].reply[k])
            got = read(dict(b[2].received)[h][k], b[2].reply[i],
                       dict(b[4].received)[h][k], dict(b[5].received)[h][k])
            check(sent == got)
            counts[sent] += 1


def collect(level):
    start, size = ((39700000, 1024), (39800000, 128))[level]
    totals = Counter()
    sha = sha256()
    for seed in range(start, start+size):
        books = fork.settle(level, seed, seed % 3)
        if seed == start:
            for order in range(3):
                check(books == fork.settle(level, seed, order))
        inspect(level, seed, books, totals)
        sha.update(bytes.fromhex(digest(books)))
    check(totals.total() == 3*len(books)*size)
    return dict(level=level, first=start, size=size, sha256=sha.hexdigest(),
                atlas=network.levels()[level][1].mesh[0]["native_sha256"],
                counts=[[*key, n] for key, n in sorted(totals.items())])


def scores(receipts):
    """One line per forecast. No seed, first sign, opening or later copies."""
    counts = Counter()
    for receipt in receipts:
        counts.update({tuple(row[:-1]): row[-1] for row in receipt["counts"]})
    for arm in (0, 1):
        total = signed = 0
        target = Q()
        for ask in (0, 1):
            for q in (1, 11):
                cell = [((s*t), n) for (a, x, y, s, t), n in counts.items()
                        if (arm, ask, q) == (a, x, y)]
                size = sum(n for _, n in cell)
                value = sum(prod*n for prod, n in cell)
                forecast = moments(4, q)[2+ask]
                if arm:
                    forecast *= Q(3+ask)/5
                yield arm, ask, q, size, value/size, wait_reader.real(forecast), radius(size)
                sign = -1 if ask and q == 11 else 1
                total += size
                signed += sign*value
                target += sign*forecast
        yield arm, None, None, total, 4*signed/total, wait_reader.real(target), 4*radius(total)


def radius(n):
    return sqrt(2*log(400)/n)


if __name__ == "__main__":
    print(json.dumps([collect(level) for level in (0, 1)], indent=2))
