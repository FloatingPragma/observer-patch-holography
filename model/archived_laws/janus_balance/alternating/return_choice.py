"""Reverse the turn, then challenge the original opening on every launch."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from math import log, sqrt
from random import Random

from ...janus import network
from ...janus_exchange.audit import check, digest
from .. import audit, four_replay
from ..exact import Q, ROOT
from . import fork, fork_trial as first, trial, wait_reader, wait_replay

M = (ROOT-2)/5
B = (5+ROOT)/10
D = (15-2*ROOT)/25
P = (D-M*M)/2


@cache
def forecast(a, b, y, r):
    # The joint probability of the fresh sign and mismatch follows from
    # the signed masses on the first report. No continuing vector is needed.
    weight = 1+a*M+b*B
    axial = (M+a*D+b*B*M)/weight
    bias = (3*axial-4*y*B)/5
    mismatch = P*(1+r*(3*a+4*y*b)/5)/(weight*(1+r*bias))
    return bias, 1-2*mismatch


def replay(level, seed, near, end):
    rows = first.replay(level, seed, near, end, prefix=True)
    later = {(h, r): [None]*3 for h in range(len(near)) for r in range(4, end+1)}
    for h, row in enumerate(near):
        for k, j in enumerate(row):
            x, joint, c, _ = rows[h, 1][k]
            requested = rows[j, 2][near[j].index(h)][0]
            label = rows[h, 3][k][3]
            if joint:
                a, b = Q(3*x)/5, Q(4*c)/5
            else:
                a, b = (Q(label), Q()) if requested > 0 else (Q(), Q(label))
            rng = Random(f"Janus fork/{level}/{seed}/{h}/{j}/4")
            q = rng.getrandbits(1)
            y = 2*q-1
            r = trial.product(first.rule(forecast(a, b, y, 1)[0]), rng)
            mask = 2*rng.getrandbits(1)-1
            later[h, 4][k] = mask, q, mask*r, r
            rng = Random(f"Janus fork/{level}/{seed}/{h}/{j}/5")
            z = trial.product(first.rule(forecast(a, b, y, r)[1]), rng)
            mask = 2*rng.getrandbits(1)-1
            later[h, 5][k] = mask, 4, mask*z, z
            for n in range(6, end+1):
                rng = Random(f"Janus fork/{level}/{seed}/{h}/{j}/{n}")
                later[h, n][k] = wait_replay.ordinary(rng, 4 if z > 0 else network.opp[4], 4)
    rows.update({key: tuple(value) for key, value in later.items()})
    return rows


def parts(arm, choice, label, turn, final):
    check(arm.q in (0, 1) and choice.q == label.q == 0)
    check(turn.q in (0, 1) and final.q == 4)
    if arm.q:
        check(label.w == (arm.x if choice.x > 0 else arm.y))
    return arm.q, choice.x, label.w, 2*turn.q-1, turn.w, final.w, arm.w


def inspect(level, seed, books, counts):
    near, distances, end = audit.shells(level)
    four_replay.verify(books, near, distances, end, replay(level, seed, near, end),
                       lambda *_: check(False))
    for h, row in enumerate(near):
        for k, j in enumerate(row):
            i = near[j].index(h)
            a, b = books[h], books[j]
            sent = parts(a[1].reply[k], dict(a[3].received)[j][i],
                         *(a[n].reply[k] for n in (3, 4, 5)))
            got = parts(dict(b[2].received)[h][k], b[2].reply[i],
                        *(dict(b[n].received)[h][k] for n in (4, 5, 6)))
            check(sent == got)
            counts[sent] += 1


def collect(level, counts):
    start, size = ((39900000, 512), (40000000, 64))[level]
    sha = sha256()
    for seed in range(start, start+size):
        books = fork.settle(level, seed, seed % 3, reverse=True)
        if seed == start:
            for order in range(3):
                check(books == fork.settle(level, seed, order, reverse=True))
        inspect(level, seed, books, counts)
        sha.update(bytes.fromhex(digest(books)))
    return dict(level=level, first=start, size=size, sha256=sha.hexdigest(),
                atlas=network.levels()[level][1].mesh[0]["native_sha256"])


def results():
    counts = Counter()
    charts = [collect(level, counts) for level in (0, 1)]
    check(counts.total() == 46080)
    arms = [Counter(), Counter()]
    for (arm, choice, label, y, r, z, parity), n in counts.items():
        stats = arms[arm]
        stats["n"] += n
        if arm:
            s = label if choice == 1 else label*parity
            if y == parity and r == -s:
                stats["inverse"] += n
                check(z == 1)
        if z < 0:
            stats["mismatch"] += n
            stats["excess"] += (2*(1 if choice == 1 else y)*label*r-1)*n
            if arm:
                stats["parity"] += y*parity*n
    return dict(charts=charts, arms=arms)


def scores(receipt):
    p = wait_reader.real(P)
    for joint, arm in enumerate(receipt["arms"]):
        size = arm["n"]
        radius = sqrt(2*log(200)/size)
        yield arm["mismatch"]/size, p, radius/2
        yield arm["excess"]/size, 0 if joint else .4*p, 2*radius
        if joint:
            yield arm["parity"]/size, 0, radius


if __name__ == "__main__":
    print(json.dumps(results(), indent=2, sort_keys=True))
